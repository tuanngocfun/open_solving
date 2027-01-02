"""Search exact symbolic AP rigidity certificates for proper (q,k) excluded by q>=19."""
from itertools import product
from math import gcd,lcm
from fractions import Fraction
import json

def find(q,k):
    A=B=list(range(-5,6));C=list(range(k-9,10-k));D=list(range(-k,k+1))
    sets=[A,B,C,D]; idx={(j,x):i for i,(j,x) in enumerate((j,x) for j,S in enumerate(sets) for x in S)}
    N=len(idx); lookup=[{x%q:x for x in S} for S in sets]
    rows=[]; labels=[]
    for a,b in product(A,B):
        c=lookup[2].get((a+b)%q);d=lookup[3].get((a-b)%q)
        if (c is None)==(d is None):continue
        r=[0]*N;r[idx[0,a]]=1
        if c is not None:
            r[idx[1,b]]=1; r[idx[2,c]]=-1; f='C';z=c
        else:
            r[idx[1,b]]=-1;r[idx[3,d]]=-1;f='D';z=d
        rows.append(r);labels.append((a,b,f,z))
    # Gaussian elimination with provenance over field (all entries are
    # later interpreted as integers; exact check for each lifted identity).
    # Instead use Q to preserve literal cancellation, seek coefficients with
    # unit residual using integer clearing of denominators.
    nr=len(rows)
    M=[[Fraction(x) for x in r]+[Fraction(int(i==j)) for j in range(nr)] for i,r in enumerate(rows)]
    rank=0
    for col in range(N):
        j=next((j for j in range(rank,nr) if M[j][col]),None)
        if j is None:continue
        M[j],M[rank]=M[rank],M[j];R=M[rank]; x=R[col];R[:]=[v/x for v in R]
        for j in range(rank+1,nr):
            s=M[j][col]
            if s:M[j]=[u-s*v for u,v in zip(M[j],R)]
        rank+=1
    candidates=[]
    for row in M[rank:]:
        L=lcm(*(x.denominator for x in row[N:])); co=[int(x*L) for x in row[N:]]
        div=gcd(*co);co=[x//div for x in co]
        if any(sum(a*b for a,b in zip(col,co)) for col in zip(*rows)):raise ValueError("bad null relation")
        residual=sum(b*cc for (a,b,f,z),cc in zip(labels,co) if f=="D")
        if residual%q:candidates.append((sum(bool(c) for c in co),max(abs(c) for c in co),co,residual))
    if not candidates:return {"q":q,"k":k,"strict_rank":rank,"strict_rows":nr,"certificate":None}
    _,_,co,res=min(candidates)
    terms=[list(label)+[cc] for label,cc in zip(labels,co) if cc]
    return {"q":q,"k":k,"strict_rank":rank,"strict_rows":nr,"certificate":terms,"unit_residue":res}

cases=[]
for q in (13,17):
    for k in range(1,5):
        if max(11,19-2*k,2*k+1)>=q: continue
        cases.append(find(q,k))
# Verify the projected slope itself, rather than assuming m=-1 mod q.
# For q>41 the strict pairs (5,5),(5,4) imply
# u=5(m+1) in [-k,k], v=4(m+1) in [-k-1,k-1].
# 5v-4u is divisible by q but has absolute value <=41. Thus u is a
# multiple of 5, and |u|<=4 forces u=0, then m=-1.
base=[]
for q in (13,17,19,23,29,31,37,41):
    for k in range(1,5):
        if max(11,19-2*k,2*k+1)>=q:continue
        A=B=list(range(-5,6))
        C={x%q for x in range(k-9,10-k)}; D={x%q for x in range(-k,k+1)}
        legal=[m for m in range(q) if all((a+b)%q in C or (a+m*b)%q in D for a,b in product(A,B))]
        if legal!=[q-1]:raise ValueError(("unexpected projected slopes",q,k,legal))
        base.append({"q":q,"k":k,"cover_slopes":legal})
print(json.dumps({"small_prime_extra_certificates":cases,"finite_base_slope_cases":base,"large_q_threshold":41},sort_keys=True))
