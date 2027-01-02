from math import comb, isqrt
from fractions import Fraction
from itertools import combinations
import json

def prime(n):
    return n>=2 and all(n%d for d in range(2,isqrt(n)+1))
def U(c,n,e,p):
    return sum(comb(c,n-j)*comb(c,j)*e**j for j in range(max(0,n-c),min(n,c)+1))%p
def demand(v):
    if not v: raise RuntimeError("independent check failed")
counts={"fixed_hole_discriminants":0,"recurrences":0,"r1_r2_nonzero_pairs":0,"r2_boundary":0,"q17_collision_checks":0}
for p in range(5,200):
    if not prime(p): continue
    for e in range(2,p):
        demand(((3*e*e+2*e+3)%p==0 and e in {3*pow(2,-1,p)%p,2*pow(3,-1,p)%p})==(p==17 and e in {3*pow(2,-1,p)%p,2*pow(3,-1,p)%p}))
        counts["q17_collision_checks"]+=1
    for c in range(1,(p+1)//2+1):
        for e in range(2,p):
            vals=[U(c,n,e,p) for n in range(5)]
            for n in range(1,4):
                demand(((n+1)*vals[n+1]-(c-n)*(1+e)*vals[n]-e*(2*c-n+1)*vals[n-1])%p==0)
                counts["recurrences"]+=1
            for r in [1,2]:
                b=2*c-r
                if not 2<=b<p:continue
                demand((vals[r+1],vals[r+2])!=(0,0));counts["r1_r2_nonzero_pairs"]+=1
                if r==2 and b==p-1:
                    demand(vals[2]==(-(e-1)**2*pow(8,-1,p))%p);counts["r2_boundary"]+=1
    for h in range(2,p,2):
        c=(p-h+1)//2
        for e in range(2,p):
            poly=(h+1)*(e*e+1)+2*(h-1)*e
            demand((U(c,2,e,p)==0)==(poly%p==0))
            if pow((-h)%p,(p-1)//2,p)==p-1:demand(poly%p!=0)
            counts["fixed_hole_discriminants"]+=1
print(json.dumps(counts,indent=2,sort_keys=True))
