"""Council independent verification of fan bounds, no incoming/source imports."""
from itertools import product
from collections import Counter
import json,math,pathlib
HERE=pathlib.Path(__file__).resolve().parent
J=json.loads((HERE/'fan_python.json').read_text())
K=json.loads((HERE/'fan_cpp.json').read_text())
def factors(L):
    g=math.gcd((1<<L)-1,pow(3,L)-1)
    rem=g
    fac=[]
    p=2
    while p*p<=rem:
        if rem%p==0:
            e=0
            while rem%p==0:
                rem//=p;e+=1
            fac.append((p,e))
        p=3 if p==2 else p+2
        if p>1000001:raise RuntimeError('incomplete')
    if rem>1:fac.append((rem,1))
    def prime(p):return p>1 and all(p%d for d in range(2,math.isqrt(p)+1))
    if not all(prime(p) and pow(2,L,p)==pow(3,L,p)==1 for p,e in fac):
        raise RuntimeError('factor')
    if math.prod(p**e for p,e in fac)!=g:raise RuntimeError('product')
    return g,fac
def calc(L,n,C,fac):
    s=math.isqrt(n)+1
    # nonzero product labels (not multiplier labels); every missing label compressed to empty.
    bins={}
    for p,e in fac:
        labels=[]
        for i in range(n):
            a,b=divmod(i,s)
            labels.append((pow(2,a,p)*pow(3,b,p))%p)
        groups={0:0}
        for i,r in enumerate(labels):groups[r]=groups.get(r,0)|(1<<i)
        bins[p]=tuple(groups.values())
    H=sum(max(x.bit_count() for x in V) for V in bins.values())
    max_upper=-1
    visits=0
    for opts in product(*(bins[p] for p in C)):
        u=0
        for b in opts:u|=b
        upper=u.bit_count()
        for p,V in bins.items():
            if p not in C:upper+=max((b&~u).bit_count() for b in V)
        max_upper=max(max_upper,upper);visits+=1
    return {'period':L,'n':n,'centers':C,'H':H,'upper':max_upper,'min_cost':H-max_upper,'gap':n-max_upper,'visits':visits}
# Compare entire independently produced numerical tables and complete pools.
def table_key(v):
    return (v["period"],v["n"],tuple(v["centers"]))
jtable={table_key(c):(c["H"],c["fan_upper"],c["min_cost"],c["gap"],c["assignments"]) for c in J["cases"]}
ktable={}
for pool in K["pools"]:
    p=pool["period"]
    if pool["factors"]!=J["factors"][str(p)]["factors"]:raise RuntimeError("Python/C++ pool mismatch")
    for c in pool["cases"]:
        ktable[(p,c["n"],tuple(c["centers"]))]=(c["H"],c["max_upper"],c["min_cost"],c["gap"],c["assignments"])
if jtable!=ktable or len(jtable)!=6:raise RuntimeError("Python/C++ six-case mismatch")
R=[]
for L,n in [(55440,1600),(65520,1200)]:
    g,fac=factors(L)
    if [list(x) for x in fac]!=J['factors'][str(L)]['factors']:raise RuntimeError('factor mismatch')
    v=calc(L,n,[5,7],fac)
    orig=next(c for c in J['cases'] if c['period']==L and c['n']==n)
    if (v['H'],v['upper'],v['min_cost'])!=(orig['H'],orig['fan_upper'],orig['min_cost']):raise RuntimeError('bound mismatch')
    R.append(v)
print(json.dumps(R,sort_keys=True,indent=2))
