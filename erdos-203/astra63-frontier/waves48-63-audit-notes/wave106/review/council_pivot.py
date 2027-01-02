import json, math
from collections import Counter
from itertools import product
from fractions import Fraction
from pathlib import Path
def fibers(a,b,n):
    out=Counter()
    for x,y in product(range(n),repeat=2):
        out[(a*x+b*y)%n]+=1
    return out
# Direct order-11 intersection counts for all primitive leaf directions,
# all target pairs (including the pivot target).
q=11
pivot=(1,7)
transverse=parallel=0
for a,b in product(range(q),repeat=2):
    if (a,b)==(0,0):continue
    counts=Counter(((pivot[0]*x+pivot[1]*y)%q,(a*x+b*y)%q) for x,y in product(range(q),repeat=2))
    for t,s in product(range(q),repeat=2):
        h=counts[(t,s)]
        if (pivot[0]*b-pivot[1]*a)%q:
            if h!=1:raise ValueError((a,b,t,s,h))
            transverse+=1
        else:
            if h not in (0,q):raise ValueError((a,b,t,s,h))
            parallel+=1
# Nontrivial q^2 lifts: transverse primitive leaf restricts full q-adic value.
lift=0
for a,b in [(0,1),(1,0),(1,8),(11,1)]:
    n=q*q
    counts=Counter(((x+7*y)%q,(a*x+b*y)%n) for x,y in product(range(n),repeat=2))
    for t,s in product(range(q),range(n)):
        if counts[t,s]!=q:raise ValueError((a,b,t,s,counts[t,s]))
        lift+=1
# Genuine pivots: verify component distribution directly by modular powers.
def dist(p,e):
    vals=Counter(pow(2,x,p)*pow(3,y,p)%p for x,y in product(range(e),repeat=2))
    if len(vals)!=e or set(vals.values())!={e}:raise ValueError(p)
    return vals
d1=dist(23,11); d2=dist(239,119)
# Explicit tensor product count of avoided target pair by CRT.
tot=sum(x*y for x,y in product(d1.values(),d2.values()))
avoided=sum(x*y for a,x in d1.items() for b,y in d2.items() if a!=1 and b!=1)
if Fraction(avoided,tot)!=Fraction(10,11)*Fraction(118,119):raise ValueError("dual")
# Actual invalid pivot 31 e=30; lifts of quotient (0,0) are always target1.
v={pow(2,60*x,31)*pow(3,60*y,31)%31 for x,y in product(range(5),repeat=2)}
if v!={1}:raise ValueError(v)
print(json.dumps(dict(transverse_pairs=transverse,parallel_pairs=parallel,q2_lift_pairs=lift,pivot23_fibers=len(d1),pivot239_fibers=len(d2),dual_survival=str(Fraction(avoided,tot)),invalid_p31_quotient_mass="1",invalid_assumed_mass="1/30"),sort_keys=True,indent=2))
