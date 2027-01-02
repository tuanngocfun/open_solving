import csv, json, math, itertools, pathlib, decimal, sys
from collections import Counter
D=decimal.Decimal
decimal.getcontext().prec=50
src=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else '/tmp/w103audit/input')
report=json.loads((src/'w103_ge1200_pool_analysis.json').read_text())
maxq=5_000_000
s=bytearray(b'\x01')*(maxq+1);s[:2]=b'\x00\x00'
for p in range(2,math.isqrt(maxq)+1):
    if s[p]: s[p*p::p]=b'\x00'*((maxq-p*p)//p+1)
primes=[i for i in range(5,maxq+1) if s[i]]
small=[i for i in range(2,math.isqrt(maxq)+1) if s[i]]
def order(a,p):
    n=p-1; f=n
    for q in small:
        if q*q>f: break
        if f%q==0:
            while f%q==0: f//=q
            while n%q==0 and pow(a,n//q,p)==1:n//=q
    if f>1:
        while n%f==0 and pow(a,n//f,p)==1:n//=f
    if pow(a,n,p)!=1: raise RuntimeError('invalid order')
    return n
def scan(L):
    arr=[]
    for p in primes:
        g=math.gcd(p-1,L)
        if pow(2,g,p)!=1 or pow(3,g,p)!=1:continue
        a,b=order(2,p),order(3,p)
        arr.append((p,a,b,math.lcm(a,b)))
    return arr
def compare_growth(arr,key):
    comparisons=[]
    for row in report[key]:
        cut=[x for x in arr if x[0]<=row['Q']]
        expected=[len(cut),cut[-1][0],str(sum(D(1)/D(x[0]-1) for x in cut)),str(sum(D(1)/D(x[3]) for x in cut))]
        if expected[:2]!=[row['count'],row['max_p']] or abs(D(expected[2])-D(str(row['sum_inv_p_minus_1'])))>D('1e-13') or abs(D(expected[3])-D(str(row['sum_inv_joint_ord'])))>D('1e-13'): raise RuntimeError((key,row,expected))
        comparisons.append([row['Q'],*expected])
    return comparisons
a=scan(int(report['meta']['L_ultra_hp19']));b=scan(int(report['meta']['L_lcm_1_to_31']))
file=[tuple(map(int,r)) for r in list(csv.reader(open(src/'w103_ultra_hp19_pool_5m.tsv'),delimiter='\t'))[1:]]
if file!=a:raise RuntimeError('TSV mismatch')
print('TSV MATCH',len(a), 'primes',len(primes),flush=True)
out={'prime_count':len(primes),'tsv_rows_match':len(a),'growth_ultra':compare_growth(a,'growth_ultra_hp19'),'growth_lcm31':compare_growth(b,'growth_lcm31')}
cut=[x for x in a if x[0]<=1_000_000]
out['new_gt100k_order']=sum(x[3]>100000 for x in a if x[0]>1000000)
def fan(pool,n,centers):
    side=math.isqrt(n)+1
    masks={}
    for p,*_ in pool:
        aa=[pow(2,j,p) for j in range(side+1)]
        bb=[pow(3,j,p) for j in range(side+1)]
        d={}
        for i in range(n):
            key=aa[i//side]*bb[i%side]%p
            d[key]=d.get(key,0)|(1<<i)
        masks[p]=list(d.values())
    center_choices=[[0]+masks[p] for p in centers]
    leaves=[x for p,x in masks.items() if p not in centers]
    singleton=sum(len(x)==n for x in leaves)
    multi=[sorted([(v.bit_count(),v) for v in x if v.bit_count()>1],reverse=True) for x in leaves if len(x)<n]
    H=sum(max(v.bit_count() for v in parts) for parts in masks.values())
    best=-1; ties=0; visits=0
    for choice in itertools.product(*center_choices):
        U=0
        for c in choice: U|=c
        uc=U.bit_count(); visits+=1
        if uc==n: val=n
        else:
            val=uc+singleton
            for fs in multi:
                m=1
                for size,v in fs:
                    if size<=m: break
                    m=max(m,(v&~U).bit_count())
                    if m==size:break
                val+=m
        if val>best:best=val;ties=1
        elif val==best:ties+=1
    return {'n':n,'pool_size':len(pool),'centers':centers,'B_direct':best,'H':H,'center_states':visits,'maximizing_states':ties,'singleton_only_primes':singleton}
for label,pool in [('1m',cut),('5m',a),('order100',[x for x in a if x[3]<=100])]:
    value=fan(pool,2000,[5,7,11,13]); out[label]=value;print(label,value,flush=True)
print(json.dumps(out,indent=2))
(pathlib.Path(__file__).parent/'results.json').write_text(json.dumps(out,indent=2)+'\n')
