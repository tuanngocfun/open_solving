import json, math, hashlib, sys, itertools, functools
from pathlib import Path
from fractions import Fraction as F

def require(condition, msg):
    if not condition: raise ValueError(msg)

@functools.lru_cache(None)
def factor(n):
    a=n; f={};p=2
    while p*p<=a:
        while a%p==0: f[p]=f.get(p,0)+1;a//=p
        p=3 if p==2 else p+2
    if a>1:f[a]=f.get(a,0)+1
    return f

def order(p,L):
    require(factor(p)=={p:1},f'not prime {p}')
    e=math.gcd(L,p-1)
    require(pow(2,e,p)==pow(3,e,p)==1,f'not in gcd {p}')
    for q in factor(e):
        while e%q==0 and pow(2,e//q,p)==pow(3,e//q,p)==1:e//=q
    return e

def normal(p,e,d):
    if d==1:return 0,0
    u,v=pow(2,e//d,p),pow(3,e//d,p)
    for base in (u,v):
        vals={pow(base,j,p):j for j in range(d)}
        if len(vals)==d and u in vals and v in vals:return vals[u],vals[v]
    raise ValueError('normal absent')

@functools.lru_cache(None)
def local_check(q,n,k,g,m):
    # Every stripe offset set of size k, every actual event coset mod g.
    worst=F(0)
    n0,n1=n;m0,m1=m
    for excluded_tuple in itertools.combinations(range(q),k):
        excluded=set(excluded_tuple)
        counts=[0]*g;size=0
        for x,y in itertools.product(range(q),repeat=2):
            if (n0*x+n1*y)%q in excluded: continue
            size+=1;counts[(m0*x+m1*y)%g]+=1
        require(size==q*(q-k),'unexpected support size')
        worst=max(worst,F(max(counts)*g,size))
    bound=min(F(math.gcd(g,n0*m1-n1*m0)),F(q,q-k))
    require(worst<=bound, ('local law',q,n,k,g,m,worst,bound))
    return bound

def inthex(s):return int(s,16)

def certify(r,gd):
    L=r['L'];G=inthex(r['gcd_hex']);R=inthex(r['residual_hex'])
    require(gd[0]==G==gd[1], 'fresh G mismatch')
    require(inthex(r['direct_gcd_hex'])==G==inthex(r['modular_gcd_hex']), 'source G mismatch')
    require(G.bit_length()==r['gcd_bits'],'G bits')
    require(hashlib.sha256(format(G,'x').encode()).hexdigest()==r['gcd_sha256'],'G sha')
    require(G>0 and R>0, 'G/R not positive')
    known = r['known']; known_dict={}
    prod=1
    for p,e,v in known:
        require(p not in known_dict,'duplicate known')
        known_dict[p]=(e,v)
        require(order(p,L)==e, 'order')
        require(v>0 and pow(2,L,p**v)==pow(3,L,p**v)==1 and not(pow(2,L,p**(v+1))==pow(3,L,p**(v+1))==1),'valuation')
        require(p<=22_000_000,'known above cutoff')
        prod*=p**v
    require(prod*R==G and len(known)==r['known_count'],'known/conservation')
    residual_factors=[]; pr=1; tail_bins=[]
    for b in r['bins']:
        d,c,first,step,bval=b['d'],b['c'],b['first'],b['step'],inthex(b['bin_hex'])
        require(d>0 and L%d==0 and step==math.lcm(d,2),'bin d/step')
        require(first>22_000_000 and first%step==1 and first-step<=22_000_000,'first above cutoff')
        require(c>=0 and math.prod(first+i*step for i in range(c))<=bval<math.prod(first+i*step for i in range(c+1)), 'bin capacity')
        fs=factor(bval)
        require(len(fs)<=c,'factor count cap')
        for p,v in sorted(fs.items()):
            require(p>22_000_000 and p not in known_dict and p not in [x[0] for x in residual_factors], 'residue cutoff/duplicate')
            require(order(p,L)==d,'bin order')
            require(pow(2,L,p**v)==pow(3,L,p**v)==1 and not(pow(2,L,p**(v+1))==pow(3,L,p**(v+1))==1),'residual valuation')
            residual_factors.append((p,d,v))
        tail_bins.append((d,c))
        pr*=bval
    require(pr==R,'bins product')
    mods=r['moduli'];ks=r['ks'];dirs=list(map(tuple,r['dirs']));sels=list(map(set,r['selected']))
    require(len(mods)==len(ks)==len(dirs)==len(sels)>0,'stripe lengths')
    require(all(L%q==0 and math.gcd(*n,q)==1 and 0<k<q and len(s)==k for q,k,n,s in zip(mods,ks,dirs,sels)),'valid stripes')
    require(all(math.gcd(a,b)==1 for a,b in itertools.combinations(mods,2)),'coprime mods')
    for q,n,s in zip(mods,dirs,sels):
        for p in s:
            require(p in known_dict and known_dict[p][0]%q==0,'selected divisibility')
            m=normal(p,known_dict[p][0],q)
            require(any(math.gcd(t,q)==1 and tuple(t*i%q for i in n)==m for t in range(q)), 'selected orientation')
    selected=set.union(*sels)
    known_bound=F(0)
    for p,(e,v) in known_dict.items():
        if p in selected:continue
        mult=F(1)
        for q,k,n in zip(mods,ks,dirs):
            g=math.gcd(e,q);m=normal(p,e,g)
            mult*=local_check(q,n,k,g,m)
        known_bound+=mult/e
    tail=F(0)
    for d,c in tail_bins:
        mult=math.prod(min(math.gcd(d,q),F(q,q-k)) for q,k in zip(mods,ks))
        tail+=F(c,d)*mult
    strict=known_bound+tail
    require(known_bound==F(r['known_bound']) and tail==F(r['tail']) and strict==F(r['bound']) and 1-strict==F(r['margin']) and strict<1,'bound')
    return dict(L=L,status='PASS',direct_modular=True,gcd_sha256=r['gcd_sha256'],known_count=len(known),residual_factors=residual_factors,known_bound=str(known_bound),tail=str(tail),bound=str(strict),margin=str(1-strict),moduli=mods,ks=ks,dirs=dirs,selected=r['selected'])

def main():
    base=Path(sys.argv[1])
    rows=sorted(json.load(open(base/'w90_new45_certificates.json'))['rows'],key=lambda x:x['L'])[15:30]
    gd={int(l):(inthex(d),inthex(m)) for l,d,m in (row.split() for row in open(sys.argv[2]))}
    require(set(gd)<={r['L'] for r in rows},'G results unexpected')
    results=[]
    for r in rows:
        try: res=certify(r,gd[r['L']]) if r['L'] in gd else dict(L=r['L'],status='PENDING',reason='fresh dual GCD not yet completed')
        except Exception as e:res=dict(L=r['L'],status='FAIL',reason=str(e))
        results.append(res);print(res,flush=True)
    out=dict(status='PASS' if all(r['status']=='PASS' for r in results) else ('FAIL' if any(r['status']=='FAIL' for r in results) else 'PARTIAL'),count=len(results),local_laws=local_check.cache_info()._asdict(),rows=results)
    Path(sys.argv[3]).write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
