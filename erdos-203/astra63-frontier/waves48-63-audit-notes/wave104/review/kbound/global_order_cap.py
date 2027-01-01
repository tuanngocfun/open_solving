from math import gcd,isqrt,prod
from itertools import product
from collections import defaultdict
from pathlib import Path
import json,sys
import sympy
sets={100:set(),200:set()}
for e in range(1,201):
    g=gcd(2**e-1,3**e-1)
    factors=sympy.factorint(g)
    if prod(p**v for p,v in factors.items())!=g: raise ValueError((e,'bad product'))
    for p in factors:
        if p<2 or any(p%d==0 for d in range(2,isqrt(p)+1)): raise ValueError((e,p,'not prime'))
        sets[200].add(int(p))
        if e<=100: sets[100].add(int(p))
N=2000
FULL=(1<<N)-1
centers={5,7,11,13}
def fibers(p):
    masks=defaultdict(int)
    for i in range(N):
        a,b=divmod(i,45)
        masks[pow(2,a,p)*pow(3,b,p)%p]|=1<<i
    return tuple(sorted(masks.values(),key=int.bit_count,reverse=True))
cache={p:fibers(p) for p in sets[200]}
def max_residual(f,T):
    w=1
    for z in f:
        if z.bit_count()<=w: break
        w=max(w,(z&T).bit_count())
    return w
results={}
for k in sorted(sets):
    pool=sets[k]
    upper=0
    nstates=0
    for fs in product(*(cache[p]+(0,) for p in sorted(centers))):
        U=0
        for f in fs: U|=f
        T=FULL^U
        B=N if not T else U.bit_count()+sum(max_residual(cache[p],T) for p in pool-centers)
        upper=max(upper,B);nstates+=1
    result={'pool':sorted(pool),'B':upper,'H':sum(cache[p][0].bit_count() for p in pool),'states':nstates,'strict_excluded':upper<N}
    results[k]=result
print(json.dumps(results,indent=2))
Path(sys.argv[1]).write_text(json.dumps(results,indent=2)+'\n')
