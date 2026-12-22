#!/usr/bin/env python3
"""Exact independent checks of the B0b base cap and index-1/2 second moment constant."""
from collections import Counter
from fractions import Fraction as F
from math import prod

P=(5,7,13,17,19,37,73,97)
T=(1,6,11,2,15,28,65,79)
EDGES=((7,5),(13,5),(17,5),(19,7),(37,5),(73,5),(97,7))
M=144

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

def closure(p):
    vals={1}
    while True:
        new=vals | {2*x%p for x in vals} | {3*x%p for x in vals}
        if new==vals:
            return vals
        vals=new

def grid(p):
    require(pow(2,M,p)==pow(3,M,p)==1, f"nonperiodic {p}")
    a=[pow(2,k,p) for k in range(M)]
    b=[pow(3,l,p) for l in range(M)]
    return tuple(x*y%p for x in a for y in b)

def geometry():
    groups={p:closure(p) for p in P}
    orders={p:len(g) for p,g in groups.items()}
    rows={p:grid(p) for p in P}
    for p,row in rows.items():
        freq=Counter(row)
        require(set(freq)==groups[p] and set(freq.values())=={M*M//orders[p]},f"bad row {p}")
    require(all(t in groups[p] for p,t in zip(P,T)),"invalid target")
    union=sum(any(rows[p][i]==t for p,t in zip(P,T)) for i in range(M*M))
    live=M*M-union
    require(live==9031,"counterexample mismatch")
    density=F(M*M,live)
    require(density>F(2023,1000),"not a counterexample")
    # The full grid CRT fibre distribution is independent on each chosen edge.
    # Consequently every pair intersection size is fixed for all targets.
    cuts=[]
    for p,q in EDGES:
        c=Counter(zip(rows[p], rows[q]))
        size=M*M//(orders[p]*orders[q])
        require(len(c)==orders[p]*orders[q] and set(c.values())=={size},f"dependent edge {(p,q)}")
        cuts.append(size)
    # Connected acyclic spanning tree; each added node intersection with its parent
    # is already covered, therefore universal union upper is singles minus edges.
    visited={5}
    for p,q in EDGES:
        require(p not in visited and q in visited,"not a rooted spanning tree")
        visited.add(p)
    require(visited==set(P),"incomplete tree")
    singles=sum(M*M//orders[p] for p in P)
    guaranteed=M*M-(singles-sum(cuts))
    cap=F(M*M,guaranteed)
    require(cap==F(1728,709),"Hunter cap mismatch")
    print("groups:",orders)
    print("counterexample targets:",T,"union:",union,"survivors:",live,"D0:",density,float(density))
    print("tree intersections:",cuts,"single sum:",singles,"guaranteed:",guaranteed,"cap:",cap,float(cap))

# Subgroups of index 1 or 2 in F_p^* are respectively all or precisely squares.
# Euler criterion via quadratic reciprocity: 2 and 3 both squares iff p=1,23 mod24.
# Thus i=1 excludes those two classes; i=2 requires them.
# a=v2(e), b=v3(e): i=1 forces a>=1 and excludes a>=3,b>=1.
# i=2: e≡0 or11 mod12, so either a>=2,b>=1 or a=b=0.
# We use an overcount that discards additional restrictions on unit parts.

def exponent_bucket_kernel(q, x, y):
    """Bucket x,y=(minimum,maximum) with max=None an infinite tail."""
    lo,hi=x; l2,h2=y
    if hi is not None and h2 is not None:
        return sum((F(1,q**max(a,b)) for a in range(lo,hi+1) for b in range(l2,h2+1)),F(0))
    if hi is None and h2 is None:
        require(lo==l2,"unequal infinite lower limits not supported")
        t=F(1,q)
        return t**lo*(1+t)/(1-t)**2
    if hi is None:
        return exponent_bucket_kernel(q,y,x)
    require(hi<l2,"overlapping finite and tail buckets")
    return (hi-lo+1)*F(1,q**l2)/(1-F(1,q))

def moment():
    a_buckets=((0,0),(1,1),(2,2),(3,None))
    b_buckets=((0,0),(1,None))
    a_min=[x[0] for x in a_buckets]
    b_min=[x[0] for x in b_buckets]
    # Extra independent check of permitted mod24 residues via direct numerical
    # Legendre tests on representatives that are prime.
    reps=(73,5,7,11,13,17,19,23)
    simultaneous={p%24 for p in reps if pow(2,(p-1)//2,p)==pow(3,(p-1)//2,p)==1}
    require(simultaneous=={1,23},"square union mismatch")
    B=[[int(a>=1 and not(a>=3 and b>=1))+int((a>=2 and b>=1) or (a==b==0))
        for b in b_min] for a in a_min]
    A=[[exponent_bucket_kernel(2,x,y) for y in a_buckets] for x in a_buckets]
    Z=[[exponent_bucket_kernel(3,x,y) for y in b_buckets] for x in b_buckets]
    constant=sum((B[a][b]*B[c][d]*A[a][c]*Z[b][d]
                  for a in range(4) for c in range(4) for b in range(2) for d in range(2)),F(0))
    require(constant==F(63,4),"moment constant mismatch")
    print("multiplicity matrix:",B)
    print("2-adic kernel ×4:",[[4*x for x in row] for row in A])
    print("3-adic kernel ×2:",[[2*x for x in row] for row in Z])
    print("mod24 moment constant:",constant)

if __name__=="__main__":
    geometry()
    moment()

def exact_base():
    """Exhaustive union maximization using translation symmetry and safe marginal pruning."""
    from itertools import product
    rows={p:grid(p) for p in P}
    masks={}
    for p,row in rows.items():
        masks[p]={t:0 for t in closure(p)}
        for i,v in enumerate(row):
            masks[p][v] |= 1<<i
    # Full (5,7) projection implies every pair of offsets can be translated to (1,1).
    require(len(set(zip(rows[5],rows[7])))==4*6,"normalization unsupported")
    # The stabilizing subgroup acts on the next three offsets by multiplication,
    # and translates arbitrary remaining offsets bijectively; maximal union invariant.
    ker={tuple(rows[p][i] for p in P[2:5]) for i in range(M*M)
         if rows[5][i]==rows[7][i]==1}
    phases=set(product(*(tuple(masks[p]) for p in P[2:5])))
    reps=[]
    while phases:
        ph=min(phases)
        orbit={tuple(x*y%p for x,y,p in zip(ph,k,P[2:5])) for k in ker}
        require(orbit<=phases,"phase overlap")
        phases-=orbit
        reps.append(ph)
    require(len(reps)*len(ker)==12*16*18,"incomplete orbit count")
    # Feasible witness establishes lower bound; each pruning test is the
    # union currently covered plus sum of maximal remaining marginal sizes.
    witness=(1,1,1,3,2,2,25,4)
    initial=0
    for p,t in zip(P,witness):
        initial |= masks[p][t]
    best=initial.bit_count()
    visits=Counter()
    def descend(u, idx):
        nonlocal best
        visits[idx]+=1
        cap=u.bit_count()+sum(max((v&~u).bit_count() for v in masks[p].values())
                              for p in P[idx:])
        if cap<=best:
            return
        if idx==len(P)-1:
            best=max(best,cap)
            return
        for v in masks[P[idx]].values():
            descend(u|v,idx+1)
    base=masks[5][1]|masks[7][1]
    for ph in reps:
        u=base
        for p,t in zip(P[2:5],ph):
            u |= masks[p][t]
        descend(u,5)
    require(best==initial.bit_count()==11708,"exact maximum mismatch")
    cap=F(M*M,M*M-best)
    require(cap==F(5184,2257),"optimized cap mismatch")
    print("exact maximum:",best,"survivors:",M*M-best,"D0:",cap,float(cap),
          "core orbit count:",len(reps),"visits:",dict(visits))

if __name__=="__main__":
    exact_base()
