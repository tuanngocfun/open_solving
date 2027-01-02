"""Independent small exact-cover model sanity check; scope L=12 only.
No dependency on incoming W95 code; no new period or certificate promotion.
"""
from fractions import Fraction
from itertools import product
from math import gcd, isqrt

def check(cond, msg):
    if not cond:
        raise RuntimeError(msg)

L = 12
G = gcd(2**L-1, 3**L-1)
primes = [p for p in range(5,G+1) if G%p==0 and all(p%q for q in range(2,isqrt(p)+1))]
check(G==455 and primes==[5,7,13], "exact factor pool")
points = list(product(range(L), repeat=2))
fibers = []
for p in primes:
    D = {}
    for i,(a,b) in enumerate(points):
        t = pow(2,a,p)*pow(3,b,p)%p
        D[t] = D.get(t,0)|(1<<i)
    fibers.append(list(D.values()))
    check(all(mask.bit_count()*len(D)==len(points) for mask in D.values()),"equal fibers")
mass = sum((Fraction(1,len(C)) for C in fibers),Fraction())
assignments = [a|b|c for a,b,c in product(*fibers)]
maxcover = max(mask.bit_count() for mask in assignments)
subset = [(0,0),(0,1),(0,2),(1,8)]
subset_mask = sum(1<<points.index(pt) for pt in subset)
check(len(assignments)==288 and mass==Fraction(1,2) and maxcover==62,"exact oracle")
check(not any(mask&subset_mask==subset_mask for mask in assignments),"restricted instance UNSAT")
# Every selected point is necessary for this particular minimal obstruction.
for pt in subset:
    reduced = subset_mask^(1<<points.index(pt))
    check(any(mask&reduced==reduced for mask in assignments),"subset minimal")
print("L",L,"G",G,"primes",primes,"fibers",[len(C) for C in fibers])
print("uniform fractional mass",mass,"assignments",len(assignments),"maximum covered",maxcover,"/",len(points))
print("minimal restricted-point UNSAT",subset)
# Exact comparison with previously established full-mass values:
for L,m in [(55440,Fraction(21493,18480)), (65520,Fraction(4519,4095))]:
    check(m>1,"expected uniform feasible")
    print("INHERITED complete-factor mass",L,m,"surplus",m-1,"uniform fractional model feasible")
print("SCOPE: toy model check and inherited arithmetic diagnostic, not general or new-period certificate")
