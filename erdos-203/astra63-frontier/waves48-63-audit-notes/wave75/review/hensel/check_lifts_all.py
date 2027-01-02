#!/usr/bin/env python3
"""Independent all-552 check. No affine gauge and no orbit-based pruning of lifts."""
import itertools
import pathlib
import sys
from collections import defaultdict, Counter

source = pathlib.Path(sys.argv[1])
cases = defaultdict(set)
raw = 0
for line in source.read_text().splitlines():
    if not line.startswith("cover "):
        continue
    q,m,a,b,c,d,*masks=map(int,line.split()[1:])
    if len(masks)!=4 or any(mask<0 or mask>=1<<q for mask in masks):
        raise ValueError("bad masks")
    key=(q,m,a,b,c,d)
    S=tuple(tuple(i for i in range(q) if mask & (1<<i)) for mask in masks)
    if tuple(map(len,S))!=(a,b,c,d) or any(sum(s)%q for s in S):
        raise ValueError("bad cover sizes/centering")
    if S in cases[key]:
        raise ValueError("duplicate cover")
    cases[key].add(S)
    raw+=1
if raw!=552:
    raise ValueError(f"expected 552 got {raw}")

def linear_basis(rows,q,n):
    """Sparse incremental Gaussian elimination; retain all non-pivot columns."""
    basis={}
    for row,rhs in rows:
        r={j:x%q for j,x in row.items() if x%q}
        rhs%=q
        while r:
            p=min(r)
            if p not in basis:
                k=pow(r[p],-1,q)
                basis[p]=({j:x*k%q for j,x in r.items()},rhs*k%q)
                break
            s,v=basis[p]
            k=r[p]
            rhs=(rhs-k*v)%q
            for j,x in s.items():
                r[j]=(r.get(j,0)-k*x)%q
                if not r[j]:
                    del r[j]
        else:
            if rhs:
                return False,len(basis)
    return True,len(basis)

def rows_for(q,m,S):
    A,B,C,D=S
    index={}
    for family,s in enumerate(S):
        for x in s:
            index[family,x]=len(index)
    dm=len(index)
    strict=[]
    both=[]
    for x,y in itertools.product(A,B):
        u=x+y
        v=x+m*y
        c=u%q
        d=v%q
        opts=[]
        if c in C:
            opts.append(({index[0,x]:1,index[1,y]:1,index[2,c]:-1},-(u//q)))
        if d in D:
            opts.append(({index[0,x]:1,index[1,y]:m,index[3,d]:-1,dm:y},-(v//q)))
        if not opts:
            raise ValueError("Not a cover!")
        if len(opts)==1:
            strict.extend(opts)
        else:
            both.append(opts)
    return strict,both,dm+1

def norm_dilate(S,lam,q):
    return tuple(tuple(sorted(lam*x%q for x in s)) for s in S)
tot_orbits=0
tot_branch_trials=0
for key,items in sorted(cases.items()):
    q,m,a,b,c,d=key
    hist=Counter()
    orbit_reps=set()
    for S in items:
        orbit={norm_dilate(S,lam,q) for lam in range(1,q)}
        if not orbit<=items:
            raise ValueError("orbit incomplete")
        orbit_reps.add(min(orbit))
        strict,both,n=rows_for(q,m,S)
        ok,rank=linear_basis(strict,q,n)
        if not ok:
            hist["strict_inconsistent"]+=1
            continue
        # For each doubly covered pair, independently try one of its two equations.
        # A full lift iff at least one choice yields a consistent augmented system.
        if len(both)>6:
            raise ValueError("Unbudgeted branch count")
        viable=0
        for choice in itertools.product(*both):
            tot_branch_trials+=1
            if linear_basis(itertools.chain(strict,choice),q,n)[0]:
                viable+=1
        if viable:
            raise ValueError(f"unexpected actual lift {key} {S}")
        hist["all_double_choices_inconsistent"]+=1
    tot_orbits+=len(orbit_reps)
    print(key,"covers",len(items),"orbits",len(orbit_reps),dict(hist))
    if 2*m%q==1:
        dest=(q,m,q-c,b,q-a,d)
        def comp(s):
            return tuple(x for x in range(q) if x not in s)
        image={(comp(S[2]),tuple(sorted(-x%q for x in S[1])),comp(S[0]),S[3]) for S in items}
        if image!=cases[dest]:
            raise ValueError("complement mapping non-bijective")
print("Total covers =",raw,"Total dilation orbits =",tot_orbits,"Double branch trials =",tot_branch_trials)
if (tot_orbits,tot_branch_trials)!=(43,384):
    raise ValueError("unexpected counts")
print("PASS all 552 no bijective singleton-section lift mod q^2; 546 strict inconsistent, 6 all 64 choices inconsistent.")
# Scope-control counterexample: every cover over F_q pulls back to a cover
# without preserving cardinalities. This demonstrates why local nonlifting
# is insufficient in a model allowing multiple representatives per residue.
q,m,a,b,c,d=(13,2,4,11,7,6)
S=min(cases[q,m,a,b,c,d])
Q=q*q
lifted=tuple(set(x+q*k for x in s for k in range(q)) for s in S)
A,B,C,D=lifted
if any((x+y)%Q not in C and (x+m*y)%Q not in D for x,y in itertools.product(A,B)):
    raise ValueError("inverse-image model must lift")
print("Scope control: unrestricted inverse-image lift EXISTS, sizes",tuple(len(s) for s in lifted),"mod",Q)
