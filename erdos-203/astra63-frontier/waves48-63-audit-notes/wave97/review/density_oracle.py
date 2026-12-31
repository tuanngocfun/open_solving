#!/usr/bin/env python3
"""Independent exact pigeonhole, overlap and encoding-size oracle."""
import collections
import fractions
import itertools
import json
import math
import random

F=fractions.Fraction
def require(ok):
    if not ok: raise RuntimeError('density oracle mismatch')
def factor(n):
    p=2
    while p*p<=n:
        if n%p==0:
            e=0
            while n%p==0:
                n//=p;e+=1
            yield p,e
        p=3 if p==2 else p+2
    if n>1: yield n,1
def order(base,p):
    v=base%p;d=1
    while v!=1:
        v=(v*base)%p;d+=1
    return d

def pool(l):
    G=math.gcd(pow(2,l)-1,pow(3,l)-1)
    fact=list(factor(G))
    require(math.prod(p**e for p,e in fact)==G)
    return [(p,math.lcm(order(2,p),order(3,p))) for p,e in fact]
def bins(p,S):
    out=collections.defaultdict(int)
    for i,(a,b) in enumerate(S):
        # encode inverse via inverse residue theorem using Fermat.
        val=pow(2,a,p)*pow(3,b,p)%p
        r=(-pow(val,p-2,p))%p
        out[r]|=1<<i
    return out
def commander_size(r,B=4):
    # Pairwise AMO among children; non-root groups of >=2 imply one parent flag.
    aux=clauses=0
    while r>B:
        sizes=[min(B,r-i) for i in range(0,r,B)]
        aux+=sum(k>=2 for k in sizes)
        clauses+=sum(k*(k-1)//2+k for k in sizes if k>=2)
        r=len(sizes)
    return aux,clauses+r*(r-1)//2

def audit(l,S,P):
    n=len(S); require(n==len(set(S)) and all(0<=a<l and 0<=b<l for a,b in S))
    masks=[bins(p,S) for p,d in P]
    distinct=[len(x) for x in masks]
    caps=[max((z.bit_count() for z in x.values()),default=0) for x in masks]
    lower=sum((n+d-1)//d for p,d in P)
    require(sum(caps)>=lower and all(v<=d for v,(p,d) in zip(distinct,P)))
    v=sum(distinct); pair=n+sum(r*(r-1)//2 for r in distinct)
    seq=n+sum(3*r-4 for r in distinct if r>=2)
    aux=sum(r-1 for r in distinct if r>=2)
    # hybrid chooses sequential only if it saves clauses.
    hybrid=n+sum(min(r*(r-1)//2,3*r-4) for r in distinct if r>=2)
    hybrid_v=v+sum(r-1 for r in distinct if r>=6)
    commander_sizes=[commander_size(r) for r in distinct]
    return dict(commander_vars=v+sum(a for a,c in commander_sizes),commander_clauses=n+sum(c for a,c in commander_sizes),n=n,sum_hp=sum(caps),ceil_lb=lower,vars=v,pair_clauses=pair,seq_vars=v+aux,seq_clauses=seq,hybrid_vars=hybrid_v,hybrid_clauses=hybrid)
def seed(l,n):
    r=random.Random(2026097)
    S={(0,0)}
    while len(S)<n: S.add((r.randrange(l),r.randrange(l)))
    return sorted(S)

for l in (55440,65520):
    P=pool(l)
    mass=sum((F(1,d) for p,d in P),F(0,1))
    require(mass>1)
    print("period",l,"pool",len(P),"density",str(mass),"margin",str(mass-1))
    caps=[]
    for n in [30,80,100,110,115,120,125,130,140,160,200,300,358,400,450,500]:
        report=audit(l,seed(l,n),P)
        require(report['sum_hp']>=report['ceil_lb']>n)
        caps.append(report)
        print(json.dumps(report))
    # monotonic nesting means binary-search exact deterministic first crossing.
    lo,hi=1,400
    while lo<hi:
        mid=(lo+hi)//2
        if audit(l,seed(l,mid),P)['pair_clauses']>200000: hi=mid
        else: lo=mid+1
    print("first_pair_clause_cap_crossing",lo,audit(l,seed(l,lo-1),P)['pair_clauses'],audit(l,seed(l,lo),P)['pair_clauses'])
S=[(6,12),(11,23),(11,27),(12,10),(18,5),(22,3),(24,15),(25,6),(32,27)]
P=pool(36); B=[bins(p,S) for p,d in P]
caps=[max(i.bit_count() for i in b.values()) for b in B]
require(sum(caps)==len(S))
R={0}
for b in B: R={m|v for m in R for v in [0,*b.values()]}
full=(1<<len(S))-1
require(full not in R)
print("L36",{"caps":caps,"primes":[p for p,d in P],"max_covered":max(m.bit_count() for m in R),"reachable":len(R)})
for i in range(len(S)):
    target=full^(1<<i)
    require(any((m&target)==target for m in R))
print("L36 all 9 single-point deletions feasible")
# Exhaustive projection test for Sinz AMO on n=2..8
tests=0
for n in range(2,9):
    clauses=[(-1,n+1),(-n,-(2*n-1))]
    for i in range(2,n):
        clauses.extend([(-i,n+i),(-(n+i-1),n+i),(-i,-(n+i-1))])
    require(len(clauses)==3*n-4)
    for x in itertools.product((False,True),repeat=n):
        sat=False
        for s in itertools.product((False,True),repeat=n-1):
            vals=x+s
            if all(any(vals[abs(z)-1] if z>0 else not vals[abs(z)-1] for z in c) for c in clauses):
                sat=True;break
        require(sat==(sum(x)<=1))
        tests+=1
print("AMO projection exact",tests)
# Independently construct projected candidate commander clauses and quantify
# auxiliary assignments for small instances, in addition to counting sizes.
def commander_cnf(n,b=4):
    leaves=list(range(1,n+1)); clauses=[]; nextid=n+1
    while len(leaves)>b:
        parents=[]
        for i in range(0,len(leaves),b):
            children=leaves[i:i+b]
            if len(children)==1:
                parents.extend(children);continue
            clauses.extend((-x,-y) for x,y in itertools.combinations(children,2))
            c=nextid;nextid+=1
            clauses.extend((-x,c) for x in children)
            parents.append(c)
        leaves=parents
    clauses.extend((-x,-y) for x,y in itertools.combinations(leaves,2))
    return nextid-1,clauses
tests=0
for n in range(1,13):
    nv,clauses=commander_cnf(n)
    aux,clcount=commander_size(n)
    require(nv==n+aux and len(clauses)==clcount)
    for x in itertools.product((False,True),repeat=n):
        sat=False
        for s in itertools.product((False,True),repeat=nv-n):
            vals=x+s
            if all(any(vals[abs(z)-1] if z>0 else not vals[abs(z)-1] for z in c) for c in clauses):
                sat=True;break
        require(sat==(sum(x)<=1))
        tests+=1
print("commander projection exact",tests)
