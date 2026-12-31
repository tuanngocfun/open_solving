#!/usr/bin/env python3
"""Independent bounded finite grid and complete prime-pool oracle, no frontier changes."""
from fractions import Fraction
from math import gcd, prod

def prime_factors(n):
    result=[]
    p=2
    while p*p<=n:
        if n%p==0:
            result.append(p)
            while n%p==0:n//=p
        p+=1
    if n>1:result.append(n)
    return result

def require(condition):
    if not condition: raise RuntimeError("mathematical check failed")

def full_grid(L):
    G=gcd(2**L-1,3**L-1)
    primes=prime_factors(G)
    modulus=prod(primes)
    points=[(a,b) for a in range(L) for b in range(L)]
    order_sizes=[]
    masks=[]
    for p in primes:
        req=[(-pow(pow(2,a,p)*pow(3,b,p)%p,-1,p))%p for a,b in points]
        order_sizes.append(len(set(req)))
        by_res=[0]*p
        for i,r in enumerate(req): by_res[r]|=1<<i
        masks.append(by_res)
    bound=sum((Fraction(1,e) for e in order_sizes), Fraction())
    max_covered=0
    for m in range(modulus):
        covered=0
        for p,by_res in zip(primes,masks):covered|=by_res[m%p]
        max_covered=max(max_covered,covered.bit_count())
    require(max_covered<=bound*L*L)
    return L,G,primes,order_sizes,str(bound),modulus,max_covered,L*L

for L in range(1,31):
    row=full_grid(L)
    require(Fraction(row[4])<1 and row[6]<row[7])
    print(row)
points=((0,0),(0,1),(0,2),(1,8))
pools=(5,7,13)
required={p:[(-pow(pow(2,a,p)*pow(3,b,p)%p,-1,p))%p for a,b in points] for p in pools}
require(all(len(set(row))==4 for row in required.values()))
pred=[[any((m*pow(2,a,p)*pow(3,b,p)+1)%p==0 for p in pools) for a,b in points] for m in range(prod(pools))]
require(max(map(sum,pred))==3)
print("L12 four points",required)
print("L12 coverage histogram",[sum(sum(x)==k for x in pred) for k in range(5)])
print("L12 deletion witnesses", [next(m for m,row in enumerate(pred) if row==[i!=j for i in range(4)]) for j in range(4)])
print("PASS")
