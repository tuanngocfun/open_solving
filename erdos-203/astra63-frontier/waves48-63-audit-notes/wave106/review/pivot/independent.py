import math,json,itertools
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from sympy import factorint
def isprime(p):
    return p>=2 and all(p%d for d in range(2,math.isqrt(p)+1))
root=Path(__file__).resolve().parent
support=dict(json.loads((root.parent.parent/'input/data/census_35000.json').read_text())['support'])
# Generate first appearance in complete gcd support, exact product checked.
seen={}
for k in range(1,1441):
    g=math.gcd(2**k-1,3**k-1)
    fac=factorint(g)
    if math.prod(int(p)**v for p,v in fac.items())!=g or not all(isprime(p) for p in fac): raise ValueError(k)
    for p in fac: seen.setdefault(int(p),k)
if seen!={p:e for p,e in support.items() if e<=1440}: raise ValueError('support mismatch')
def peel(cap):
    rem={p:e for p,e in seen.items() if e<=cap}; steps=[]
    while True:
        opts=[]
        for q in sorted({int(q) for e in rem.values() for q in factorint(e)}):
            ps=[p for p,e in rem.items() if e%q==0]
            mass=sum(F(1,q**factorint(rem[p])[q]) for p in ps)
            if mass<1: opts.append((len(ps),q,ps,mass))
        if not opts: return rem,steps
        _,q,ps,mass=max(opts)
        steps.append([q,len(ps),str(mass)])
        for p in ps: del rem[p]
def partitions(p,e):
    d=math.gcd(e,60)
    # distinct cells by direct modular exponent on the residue grid.
    cells=defaultdict(int)
    a,b=pow(2,e//d,p),pow(3,e//d,p)
    for x,y in itertools.product(range(60),repeat=2):
        cells[pow(a,x,p)*pow(b,y,p)%p]|=1<<(60*x+y)
    if len(cells)!=d or any(v.bit_count()!=3600//d for v in cells.values()): raise ValueError('partition')
    return tuple(cells.values())
def kernel_mod11(p,e):
    return { (x,y) for x,y in itertools.product(range(11),repeat=2) if pow(2,x*(e//11),p)*pow(3,y*(e//11),p)%p==1 }
def calc(cap):
    rem,steps=peel(cap)
    P=math.lcm(*rem.values()); pivot=kernel_mod11(23,11)
    if len(pivot)!=11: raise ValueError('pivot')
    centers=[]; tails=[]; counts=defaultdict(int)
    for p,e in rem.items():
        if p==23: continue
        ff=partitions(p,e); d=math.gcd(e,60)
        if p in (5,7,11,13): centers.append(ff+(0,)); continue
        if e%11: cls='coprime'
        elif kernel_mod11(p,e)!=pivot:
            if len(kernel_mod11(p,e)&pivot)!=1: raise ValueError('not transverse')
            cls='transverse'
        else: cls='parallel'
        counts[cls]+=1
        tails.append((ff,(P//e)*d*(11 if cls=='parallel' else 10)))
    full=(1<<3600)-1; best=0; n=0
    for fs in itertools.product(*centers):
        union=0
        for f in fs: union|=f
        r=full^union
        val=union.bit_count()*P*11+r.bit_count()*P+sum(max((r&f).bit_count() for f in ff)*w for ff,w in tails)
        best=max(val,best); n+=1
    return dict(cap=cap,steps=steps,census=len([e for e in seen.values() if e<=cap]),residual=len(rem),states=n,classes=dict(counts),bound=str(F(best,3600*P*11)))
print(json.dumps([calc(cap) for cap in (1350,1420,1440)],indent=2))
