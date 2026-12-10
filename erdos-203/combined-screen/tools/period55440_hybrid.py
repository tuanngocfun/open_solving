#!/usr/bin/env python3
"""Exact offset-uniform escape-density benchmark for N=55440."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt, prod
from functools import lru_cache

N = 55440
Q = (16, 9, 5, 7, 11)
ANCHORS = (5,7,11,29,23)
POWERS = (4,3,5,7,11)
P = (5,7,11,13,17,19,23,29,31,37,41,43,61,67,71,73,89,97,113,127,181,199,211,241,281,331,337,397,421,463,577,617,631,661,673,881,991,1009,1321,2017,2311,2521,2971,3169,3361,3697,4621,5281,7393,9241,13441,18481,55441,110881,332641)

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

def factor(n):
    out = {}
    t = 2
    while t*t <= n:
        while n%t == 0:
            out[t] = out.get(t,0)+1
            n //= t
        t += 1
    if n>1: out[n] = 1
    return out

def row(p):
    g = next(g for g in range(2,p) if all(pow(g,(p-1)//r,p)!=1 for r in factor(p-1)))
    logs = {}
    h = 1
    for i in range(p-1):
        if h in (2,3): logs[h]=i
        if len(logs)==2: break
        h = h*g%p
    a,b = logs[2],logs[3]
    d = gcd(a,b,p-1)
    e = (p-1)//d
    require(N%e == 0,'order mismatch')
    return a//d,b//d,d,e

def check_pool(primes):
    left = gcd((1<<N)-1,3**N-1)
    for p in primes:
        require(p>3 and not any(p%i==0 for i in range(2,isqrt(p)+1)) and left%p==0,'bad row')
        while left%p==0:
            left//=p
    return left

def is_algebraic_cut(j,x,y):
    if j==0:
        return x%4==2 and y%4==0
    return x%POWERS[j]==0 and y%POWERS[j]==0

@lru_cache(None)
def hist(j,e,a,b,active,anchor):
    q=Q[j]
    good = [(x,y) for x in range(q) for y in range(q)
            if not (active and is_algebraic_cut(j,x,y))]
    bounds = [Fraction(0)]*e
    if anchor is None:
        anchor=(0,0,1,(1,))
    aa,bb,af,offsets=anchor
    for t in offsets:
        h=Counter((a*x+b*y)%e for x,y in good if (aa*x+bb*y)%af != t)
        den=sum(h.values())
        require(den>0,'anchor leaves no mass')
        bounds=[max(v,Fraction(h[i],den)) for i,v in enumerate(bounds)]
    return tuple(bounds)

def run():
    require(prod(Q)==N,'wrong CRT period')
    require(check_pool(P)==1,'incomplete pool')
    require(check_pool(p for p in P if p!=332641)==332641,'omission control failed')
    rows={p:row(p) for p in P}
    out=[]
    density=[]
    for length in range(6):
        for indices in combinations(range(5),length):
            R=prod(POWERS[j] for j in indices)
            anchors=[]
            for j,p in enumerate(ANCHORS):
                a,b,d,e=rows[p]
                f=gcd(Q[j],e)
                ar=tuple(sorted({t%f for t in range(e) if ((p-1)//2-d*t)%gcd(R,p-1)==0}))
                anchors.append((a%f,b%f,f,ar or (0,)))
            weights=[]
            for p,(a,b,d,e) in rows.items():
                if p in ANCHORS: continue
                g = gcd(R,p-1)
                hs = [hist(j,f,a%f,b%f,j in indices,anchors[j]) for j,q in enumerate(Q) if (f:=gcd(q,e))>1]
                best=0
                for t in range(e):
                    if ((p-1)//2-d*t)%g == 0:
                        best=max(best,prod(h[t%len(h)] for h in hs))
                weights.append(best)
            total=sum(weights)
            out.append((total,R))
            # Uniform measure on the Cartesian product of local supports.
            # Bound the support size uniformly over each permitted deletion.
            support = Fraction(1)
            for j,(a,b,f,offsets) in enumerate(anchors):
                q=Q[j]
                support *= Fraction(min(
                    sum(not (j in indices and is_algebraic_cut(j,x,y))
                        and (a*x+b*y)%f!=t
                        for x in range(q) for y in range(q))
                    for t in offsets),q*q)
            # Out-of-period odd primes are >=13 and independent of mod N.
            # Finite union bound followed by integral comparison:
            # sum_{n>=13} n^(-2) < integral_12^infinity t^(-2) dt=1/12.
            floor = support * (1-total) * Fraction(11,12)
            density.append((floor,R))
            print(f'R={R:4d} upper={total} (~{float(total):.9f}) '
                  f'support={support} density_lower={floor}')
    require(len(P)==55 and len(out)==32,'unexpected pool/signature size')
    require(max(out)==(Fraction(181207,302400),1),'unexpected maximum')
    require(all(w<1 for w,_ in out),'not an exclusion')
    print('max covered fraction on support:',max(out))
    require(min(density)==(Fraction(121193,1058400),1),'unexpected density floor')
    print('uniform ambient density lower bound:',min(density))
    return max(out),min(density)
if __name__=='__main__': run()
