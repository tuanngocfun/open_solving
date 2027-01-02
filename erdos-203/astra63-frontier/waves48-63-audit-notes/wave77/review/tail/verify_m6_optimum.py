#!/usr/bin/env python3
"""Independent exact upper bound for the width-8 q13 cofactor relaxation.
No claim that these abstract slots are realizable primes. Other cofactor
constraints are relaxed in upper bounding, then tested on the sharp witness.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import gcd, lcm, isqrt

def need(c,msg):
    if not c: raise ValueError(msg)

def prime_factors(k):
    fs=[]
    for p in range(2,isqrt(k)+1):
        if k%p==0:
            fs.append(p)
            while k%p==0:k//=p
    if k>1:fs.append(k)
    return fs

def defects(ks):
    result={}
    for r in set(p for k in ks for p in prime_factors(k)):
        power=r
        while any(k%(power*r)==0 for k in ks):power*=r
        ct=sum(k%power==0 for k in ks)
        if ct<r:result[r]=(power,ct,r)
    return result

def parity_cap(e,g):
    step=lcm(e,2)
    n=0;v=1
    while v*(1+(n+1)*step)<=g:
        n+=1;v*=1+n*step
    need(v<=g<v*(1+(n+1)*step),"capacity")
    return n

def mass(ks):return sum((F(1,k) for k in ks),F(0))

K=769; cut=67; atoms=(7,11,47)
# Exact full powers independent of the original modular-GCD path.
capacities={k:parity_cap(169*k,gcd((1<<(169*k))-1,3**(169*k)-1)) for k in range(59,67)}
need(capacities=={59:0,60:8,61:0,62:0,63:0,64:2,65:0,66:3},capacities)
# For each subset of required atoms on one tail slot, the least feasible
# abstract integer k gives the least possible cost relative to the free tail.
opts=[]
for mask in range(1,8):
    bs=tuple(int(bool(mask&(1<<i))) for i in range(3))
    d=lcm(*(r for r,b in zip(atoms,bs) if b))
    k=((cut+d-1)//d)*d
    # Extra atom divisibility at this least multiple can be ignored: each
    # actual tail slot is represented by its full contributing mask anyway.
    opts.append((bs,F(1,cut)-F(1,k),k))

@lru_cache(None)
def min_penalty(state):
    if not any(state):return F(0),()
    choices=[]
    for bs,cost,k in opts:
        next_state=tuple(max(0,a-b) for a,b in zip(state,bs))
        if next_state==state:continue
        rest,path=min_penalty(next_state)
        choices.append((rest+cost,(k,)+path))
    return min(choices)

# Enumerate ALL 864 possible independent choices of low-order capacities;
# no forced [2], [60], [64] core. Every cofactor-feasible tuple has at least
# r entries divisible by r whenever any k is divisible by r. We impose only
# these necessary conditions for r=7,11,47 activated by chosen low slots.
# The ignored max-valuation conditions can only increase the optimum penalty.
best=None; all_forced=None
counts=0
for n2,n42,n47,n60,n64,n66 in product(range(2),range(2),range(2),range(9),range(3),range(4)):
    low=[2]*n2+[42]*n42+[47]*n47+[60]*n60+[64]*n64+[66]*n66
    req=tuple(max(0,r-n) if n else 0 for r,n in zip(atoms,(n42,n66,n47)))
    penalty,upgrades=min_penalty(req)
    need(len(low)+len(upgrades)<=K,"relaxation exceeds slots")
    ks=low+list(upgrades)+[cut]*(K-len(low)-len(upgrades))
    upper=mass(low)+F(K-len(low),cut)-penalty
    need(upper==mass(ks),"mass identity")
    rec=(upper,(n2,n42,n47,n60,n64,n66),Counter(ks),defects(ks))
    if best is None or upper>best[0]:best=rec
    if (n2,n42,n47,n60,n64,n66)==(1,1,1,8,2,3):all_forced=rec
    counts+=1

need(counts==864,"slot enumeration") # 2*2*2*9*3*4
for label,rec,expected in (("all cap slots",all_forced,F(457060349,38795680)),("unrestricted low choices",best,F(899209,75040))):
    m,low,ks,ds=rec
    need(m==expected,(label,m,expected))
    need(not ds,(label,ds))
    need(sum(ks.values())==K and all(ks[k]<=cap for k,cap in capacities.items()),"witness capacities")
    print(label,"upper==feasible exact mass",m,"margin",12-m,"low counts",low,"witness",dict(sorted(ks.items())),"maximal cofactor defects",ds)
print("PASS 864 low subsets, exact cofactor optimum for this abstract width-8 relaxation; no real-prime or global existence claim")
