"""Exact min/max for a 48-orbit mixed single/pair mod-144 LP pilot."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt
M=144
G=list(product(range(M),repeat=2))
anchors=[(1,3,4),(2,1,6),(1,4,12),(14,1,16),(1,13,18)]

def projection(k,l,f):
    a,b,g=f
    return (a*k+b*l)%g

def form(p,e,a,b,base):
    assert p>1 and all(p%d for d in range(2,isqrt(p)+1))
    assert (p-1)%(e)==0 and pow(base,e,p)==1
    for r in (2,3,5,7,37):
        if e%r==0:assert pow(base,e//r,p)!=1
    assert all(q in (2,3,5,7,37) for q in range(2,isqrt(e)+1)
               if e%q==0 and all(q%d for d in range(2,isqrt(q)+1)))
    assert (pow(base,a,p),pow(base,b,p))==(2,3)
    return a,b,gcd(M,e)

assert form(149,148,1,87,2)==(1,87,4)
assert form(449,448,254,1,3)==(254,1,16)
a,b,g=form(8641,4320,3251,1294,17**2)
c,d,h=form(23041,11520,9192,2797,11**2)
assert g==h==144 and gcd(a*d-b*c,144)==1
K=[z for z in G if all(projection(*z,f)==0 for f in anchors)]
assert set(K)=={(12*j%144,24*j%144) for j in range(12)}
assert len({tuple(projection(*z,f) for f in anchors) for z in G})==1728
assert len({(projection(*z,anchors[0]),projection(*z,anchors[1])%3,
             projection(*z,anchors[3]),projection(*z,anchors[4])%9) for z in G})==1728

def caps(c):
    # Hall/min-cut for transport with every cell capped by u.
    # With a fixed number j of omitted columns, omit the j largest bin sums.
    best=F(0)
    for mask in range(1,8):
        cols=sorted(sum(c[t,s] for t in range(1,4) if mask>>(t-1)&1) for s in range(1,16))
        for j in range(15):
            demand=F(mask.bit_count(),3)-F(j,15)
            if demand>0:
                capacity=sum(cols[:15-j])
                assert capacity>0
                best=max(best,demand/capacity)
    return best

counts=Counter(); costs=Counter()
worst=F(0)
for b,c,d in product((0,3),range(12),(0,9)):
    off=(0,b,c,0,d)
    safe=[z for z in G if all(projection(*z,f)!=s for f,s in zip(anchors,off))]
    bins=Counter((projection(*z,anchors[0]),projection(*z,anchors[3])) for z in safe)
    counts[len(safe)]+=1
    cost=M*M*caps(bins)
    costs[cost]+=1
    if cost>worst:worst=cost; witness=off
assert min(counts)==10056 and max(counts)==11064 and sum(counts.values())==48
assert worst==F(144,55)
print("orbits",sum(counts.values()),"safe extrema",min(counts),max(counts))
print("sharp pair-only worst factor",F(M*M,min(counts)))
print("sharp pair factor with both singleton caps",sorted(costs.items()),"worst witness",witness)
