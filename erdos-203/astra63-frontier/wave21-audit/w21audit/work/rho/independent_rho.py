"""Independent row enumeration and 1D Euler arithmetic audit; no producer imports."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from pathlib import Path
from math import gcd,isqrt
from itertools import product
import hashlib,json
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
W=ROOT/'w21audit'
S=10**24; M=385; D=F(20,17)
def require(x,msg):
    if not x: raise RuntimeError(msg)
def read_one(glob):
    p=next(W.glob(glob)); return json.loads(p.read_text()),p
rh=json.load(open(ROOT/'w17audit/deliver/rho_table.json'))
rho={(v['A'],v['B']):F(v['rho_exact']) for v in rh['buckets'].values()}
a2,p2=read_one('w20/W20A-02*/*.json')
a3,p3=read_one('w20/W20A-03*/*.json')
report,pr=read_one('w21/W21T-04*/*.json')
w18,p18=read_one('w18/*/02*/w18a08_rho_and_ball_results.json')
for key,p in [('rho_table_sha256',ROOT/'w17audit/deliver/rho_table.json'),('w18a08_results_sha256',p18),('w20a02_results_sha256',p2),('w20a03_results_sha256',p3)]:
    require(hashlib.sha256(p.read_bytes()).hexdigest()==report['references'][key],f'SHA mismatch {key}')
print('PASS all 4 W21T04 dependency SHA pins',flush=True)
def c(f):return -((-f.numerator*S)//f.denominator)
def floor(f):return f.numerator*S//f.denominator
def conv(a,b):
    d=defaultdict(int)
    for i,w in a.items():
       for j,z in b.items(): d[i*j%M]+=w*z
    return {i:(z+S-1)//S for i,z in d.items()}
def geos(r,start,pre=3):
    # direct periodic decomposition after pre; residue sequence eventually periodic
    stop=max(start,pre)
    yield from ((n,F(1,r**n)) for n in range(start,stop))
    rs=pow(r,stop,M); v=rs*r%M; per=1
    while v!=rs:
        v=v*r%M; per+=1
    for n in range(stop,stop+per):yield n,F(r**per,r**n*(r**per-1))
def oddvec(r,prior):
    d=defaultdict(F)
    if prior:d[1]=F(1)
    for n,w in geos(r,1):
        d[pow(r,n,M)]+=w*(D if prior else 1)
    return {k:c(v) for k,v in d.items()}
def branches(a,b):
    if a>0 and (a<3 or b==0):yield 1
    if (a>=2 and b>=1) or a==b==0:yield 2
def base_group(i,mode):
    # mode=combined for W20A02, stratified rounding per group for W20A03
    ds=defaultdict(lambda:defaultdict(F))
    for a,u in geos(2,0):
       for b,v in geos(3,0):
         A=min(a,4); B=min(b,2)
         if i not in branches(A,B):continue
         key=pow(2,a,M)*pow(3,b,M)%M
         group=(A,B) if mode=='stratified' else (-1,-1)
         ds[group][key]+=u*v*(rho[A,B] if mode=='combined' else 1)
    return {g:{k:c(v) for k,v in d.items()} for g,d in ds.items()}
def sieve(n):
    b=bytearray(b'\x01')*(n+1);b[0:2]=b'\x00\x00'
    for p in range(2,isqrt(n)+1):
      if b[p]:b[p*p:n+1:p]=b'\x00'*((n-p*p)//p+1)
    return b
prime=sieve(20_000_001)
ps=[p for p in range(2,251) if prime[p]]
def shapes(q,limit):
    # different recursion from producer: include exponent of q then descend smaller prime index.
    pp=[p for p in ps if p<q]
    def rec(j,e,a,b,fac,w):
        if j==len(pp):
            yield e,a,b,fac,w
            return
        r=pp[j]
        n=0
        while e<=limit:
            yield from rec(j+1,e,n if r==2 else a,n if r==3 else b,fac+((r,) if n else ()),w*(D if n and r>=5 else 1))
            n+=1;e*=r
    e=q
    while e<=limit:
       yield from rec(0,e,0,0,(q,),F(1))
       e*=q
def bad_sum(q,limit):
    # DFS recursion above potentially heavy for large q, but number of smooth orders low.
    bad=F(0);survivors=[];counts=Counter()
    for e,a,b,fac,w in shapes(q,limit):
       w=w/F(e)
       for i in branches(a,b):
          p=i*e+1
          if gcd(p,M)!=1:continue
          if not prime[p] or pow(2,e,p)!=1 or pow(3,e,p)!=1 or any(pow(2,e//r,p)==1 and pow(3,e//r,p)==1 for r in fac):
              bad+=w*rho[min(a,4),min(b,2)]; counts['bad']+=1
          else: survivors.append((p,e,a,b));counts['survivor']+=1
    return bad,survivors,counts
def affine_primitive(p,e,r,k):
    m=gcd(e,r**k);a=pow(2,e//m,p);b=pow(3,e//m,p)
    if m==1:return 1,0,0
    if pow(a,m//r,p)!=1:return m,1,next(j for j in range(m) if pow(a,j,p)==b)
    require(pow(b,m//r,p)!=1,'not primitive')
    return m,next(j for j in range(m) if pow(b,j,p)==a),1
def geom_q29(surv):
    anchors=(5,7,13,17,19,37,73,97)
    grid={p:[pow(2,k,p)*pow(3,l,p)%p for k in range(144) for l in range(144)] for p in anchors}
    offsets={tuple(v['targets']) for v in w18['task1_rho_table_replay']['buckets'].values() if 'targets' in v}
    offsets.add((1,)*8)
    sets=[]
    for t in sorted(offsets):
        ss=[divmod(i,144) for i in range(144**2) if all(grid[p][i]!=a for p,a in zip(anchors,t))]
        sets.append(ss)
    cache={}
    bad_any=bad_zero=wrong_any=wrong_zero=0
    for p,e,a,b in surv:
        g,h=affine_primitive(p,e,2,4),affine_primitive(p,e,3,2)
        mod2,u,v=g;mod3,x,y=h;k=g,h;cap=rho[min(a,4),min(b,2)]
        if k not in cache:
            max_any=max_zero=wrong_max=wrong_max_zero=F(0)
            for ss in sets:
                hist=Counter(((u*i+v*j)%mod2,(x*i+y*j)%mod3) for i,j in ss)
                max_any=max(max_any,F(max(hist.values())*mod2*mod3,len(ss)))
                max_zero=max(max_zero,F(hist[0,0]*mod2*mod3,len(ss)))
                wrong_max=max(wrong_max,F(max(hist.values())*mod2*mod3,9028))
                wrong_max_zero=max(wrong_max_zero,F(hist[0,0]*mod2*mod3,9028))
            cache[k]=max_any,max_zero,wrong_max,wrong_max_zero
        A,Z,WA,WZ=cache[k]
        bad_any+=A>cap;bad_zero+=Z>cap;wrong_any+=WA>cap;wrong_zero+=WZ>cap
    expected=report['q29_survivor_audit']
    print('q29 independent geometry:',len(surv),len(cache),len(sets),bad_any,bad_zero,wrong_any,wrong_zero,flush=True)
    require((len(surv),len(cache),len(sets),bad_any,bad_zero,wrong_any,wrong_zero)==tuple(expected[k] for k in ('n_survivors','n_unique_grad_pairs','n_orbits_checked_directly','n_exceed_cond_anyc_vs_rho_table','n_exceed_cond_c0_vs_rho_table','n_exceed_d0_anyc_vs_rho_table','n_exceed_d0_c0_vs_rho_table')),'q29 witness discrepancy')
def main():
    for b in range(3):require(rho[3,b]==rho[4,b],'2adic progression crosses bucket')
    print('PASS bucket 3 to 4 merging safe')
    rs=[(r,'combined') for r in a2['rows']]+[(r,'stratified') for r in a3['rows']]
    base={(mode,i):base_group(i,mode) for mode in ('combined','stratified') for i in (1,2)}
    old={1:S}; last=0; total=0
    for row,mode in rs:
        q=row['q']
        for r in ps:
           if r>=5 and last<=r<q:old=conv(old,oddvec(r,True))
        last=q; current=conv(old,oddvec(q,False));full=0
        for i in (1,2):
            for g,d in base[mode,i].items():
                v=sum(w for k,w in conv(d,current).items() if gcd(i*k+1,M)==1)
                full+=v if mode=='combined' else -((-v*rho[g].numerator)//rho[g].denominator)
        field='m1_rho_w385_ceil_S' if mode=='combined' else 'm1_rho_wheel_hi_S'
        require(full==int(row[field]),f'generic first moment mismatch q={q}: {full} vs {row[field]}')
        limit=5_000_000 if mode=='combined' else 10_000_000
        bad,surv,counts=bad_sum(q,limit)
        bf='ded_1d_rho_floor_S' if mode=='combined' else 'head_bad_1d_rho_lo_S'
        require(floor(bad)==int(row[bf]),f'bad row deduction mismatch q={q}')
        if q==29:geom_q29(surv)
        print(f'PASS q={q} generic={full} deduction={floor(bad)} survivor_count={len(surv)}',flush=True)
        total+=1
    print('PASS first moment + bad-row ded all',total,flush=True)
if __name__=='__main__':main()
