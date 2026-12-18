#!/usr/bin/env python3
"""Independent finite audit, not an exclusion certificate for the full family."""
from fractions import Fraction as F
from itertools import product
from math import isqrt

P = (5, 7, 13, 17, 19, 37, 73, 97)
GRID = [(x,y) for x,y in product(range(144),repeat=2) if x%3 or y%3]
def masks(p):
    g = {pow(t,6 if p in (73,97) else 3,p):bytearray(2304) for t in range(1,p)}
    a,b = [[pow(z,k,p) for k in range(144)] for z in (2,3)]
    for i,(x,y) in enumerate(GRID):
        target = a[x]*b[y]%p
        if target in g:
            g[target][i//8] |= 1 << (i%8)
    return [(t,int.from_bytes(v,"little")) for t,v in g.items()]

def max_union(rows):
    # Translate by (3u,3v), which preserves the puncture. The image onto
    # the 5- and 7-cube target groups is the full product (4 times 2).
    fixed = [dict(row)[1] for row in rows[:2]]
    left = [(a|b|c|fixed[0]|fixed[1], (s,t,u))
            for (s,a),(t,b),(u,c) in product(*rows[2:5])]
    if len(rows)==6:
        right = [(a,(s,)) for s,a in rows[5]]
    else:
        right = [(a|b|c,(s,t,u))
                 for (s,a),(t,b),(u,c) in product(*rows[5:])]
    score, offsets = max(((x|y).bit_count(),(1,1)+a+b) for x,a in left for y,b in right)
    ps=P[:len(rows)]
    direct=sum(any(pow(2,x,p)*pow(3,y,p)%p==t for p,t in zip(ps,offsets)) for x,y in GRID)
    assert direct==score
    return score,offsets,len(left)*len(right)

def prime(p):
    return p>1 and all(p%d for d in range(2,isqrt(p)+1))
def power_list(q, lo, cap):
    k=q**lo
    while k<=cap:
        yield k
        k*=q

def base_extra():
    cap=4_000_000
    raw=[a*b for a in power_list(2,2,cap) for b in power_list(3,1,cap) if a*b<=cap]
    assert len(set(raw))==len(raw)
    tail=F(1,4)-sum(F(1,e) for e in raw)
    # If the joint order divides e, checking e/2 and e/3 proves exactness.
    known=[]
    for e in raw:
        p=2*e+1
        if prime(p) and all(pow(z,e,p)==1 for z in (2,3)) and all(
            any(pow(z,e//r,p)!=1 for z in (2,3)) for r in (2,3)):
            known.append((p,e))
    assert {(73,36),(97,48)}<=set(known)
    remaining=F(3,4)*(tail+sum(F(15 if pow(2,e//2,p)==pow(3,e//2,p) else 12,16*e)
                    for p,e in known if p not in (73,97)))
    assert remaining==F(3,4)*F(9210578477,557256278016)
    return remaining,tail,len(known),len(raw)

rows=list(map(masks,P))
assert len(GRID)==18432
assert [len(r) for r in rows]==[4,2,4,16,6,12,12,16]
assert len({(pow(2,3*u,5)*pow(3,3*v,5)%5,pow(2,3*u,7)*pow(3,3*v,7)%7)
            for u,v in product(range(4),repeat=2)})==8
M6,off6,n6=max_union(rows[:6])
M8,off8,n8=max_union(rows)
assert (M6,M8,n8)==(8760,9246,884736)
remaining,tail,known,raw=base_extra()
inc=F(M8-M6,len(GRID))
separate=F(3,4)*(F(3,4*36)+F(15,16*48))
assert separate-inc==F(1,256)
budget=F(439249602288969640313,4723920000000000000000)
for row in [("six",M6,off6,n6),("eight",M8,off8,n8),("base-census",known,raw),
            ("tail",tail),("anchor-net-saving",separate-inc),
            ("extra-base-charge",remaining+inc),("remaining-budget",budget-remaining-inc)]:
    print(*row)
