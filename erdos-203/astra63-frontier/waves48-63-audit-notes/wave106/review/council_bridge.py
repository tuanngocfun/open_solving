from fractions import Fraction
from collections import Counter
from itertools import combinations_with_replacement
import math,json
def require(ok,msg):
    if not ok: raise RuntimeError(msg)
p=11
# Count ordered pairs in each power signature bucket via multiplicities.
pairs=list(combinations_with_replacement(range(1,p),2))
mult=lambda ab: 1 if ab[0]==ab[1] else 2
def counts(rs):
    buckets=Counter()
    for ab in pairs:
        buckets[tuple(sum(pow(z,r,p) for z in ab)%p for r in rs)] += mult(ab)
    return sum(n*n for n in buckets.values())
triv=sum(mult(ab)**2 for ab in pairs)
a1=counts([1]); indiv=[counts([1,r])-triv for r in range(2,6)]
joint=[counts(list(range(1,r+1)))-triv for r in range(2,6)]
require((a1,a1-triv,indiv,joint)==(910,720,[0,80,40,200],[0]*4),"counts")
harm=[sum(pow(z,-r,p) for z in range(1,p))%p for r in range(1,11)]
require(harm==[0]*9+[10],"harmonics")
q=23
squares={z*z%q for z in range(1,q)}
S=sorted(pow(z,-1,q) for z in squares); T=sorted(set(range(1,q))-set(S))
diff=[(sum(pow(z,-r,q) for z in S)-sum(pow(z,-r,q) for z in T))%q for r in range(1,12)]
rat=sum(Fraction(1,z) for z in S)-sum(Fraction(1,z) for z in T)
require(diff==[0]*10+[22] and rat==Fraction(9508453,5173168),"cosets")
# Direct modular-to-Q bridge via a priori height bound: each exact d_r denominator divides L^r.
# Toy equal-cardinality sets, not equal mod p; two primes enough given tight integer bound.
A=[2,3]; B=[4,5]; L=math.lcm(*(A+B))
r=1
N=sum((L//x)**r for x in A)-sum((L//x)**r for x in B)
require(N==23 and N==L*(sum(Fraction(1,x) for x in A)-sum(Fraction(1,x) for x in B)),"numerator")
# Same integer value modulo a single p cannot certify equality if Q denominators not injected.
require(pow(1,-1,p)==pow(12,-1,p) and Fraction(1)!=Fraction(1,12),"injectivity")
print(json.dumps({"a1":a1,"nontrivial":a1-triv,"individual":indiv,"joint":joint,"harmonics":harm,"S":S,"T":T,"diff_mod_23":diff,"diff_rational":str(rat),"height_example":{"LCM":L,"integer_numerator":N},"integer_alias":[1,12]},sort_keys=True,indent=2))
