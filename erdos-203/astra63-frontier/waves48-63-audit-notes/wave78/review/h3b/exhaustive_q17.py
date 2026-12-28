#!/usr/bin/env python3
"""Independent direct finite-grid enumeration, no imports from Wave 78.
When q=17 and c=15, centering ensures omitted C residues are ±r with r nonzero.
Normalize them to ±1 by multiplication by r^{-1}, preserving all cover conditions.
For each centered A,D, compute allowed B bit mask, enumerate centered B of size 11.
"""
from itertools import combinations
import json

q=17
U=set(range(q))
C=U-{1,q-1}
def centered(n):
    return [s for s in combinations(range(q),n) if sum(s)%q==0]
def mask(S):
    return sum(1<<x for x in S)
def cover(A,B,D,m):
    return all((x+y)%q in C or (x+m*y)%q in D for x in A for y in B)
def second(S):
    return sum(x*x for x in S)%q
def run(a,d,m):
    As=centered(a); Bs=centered(11); Ds=centered(d)
    bmasks={mask(B): B for B in Bs}
    covers=[]
    sufficient=0
    for D in Ds:
        allowed=[mask(y for y in U if (x+y)%q in C or (x+m*y)%q in D) for x in U]
        for A in As:
            am=(1<<q)-1
            for x in A: am &= allowed[x]
            if am.bit_count()<11:
                continue
            sufficient+=1
            for bi in combinations([y for y in U if am&(1<<y)],11):
                bmask=mask(bi)
                if bmask in bmasks:
                    if not cover(A,bi,D,m):
                        raise RuntimeError("independent direct cover check failed")
                    covers.append([A,bi,sorted(C),D])
    return {"shape":[a,11,15,d],"q":q,"m":m,"A":len(As),"B":len(Bs),"D":len(Ds),"A_D_pairs":len(As)*len(Ds),"sufficient_B_mask_pairs":sufficient,"normalized_C_omitted":[1,16],"C_sum_squares_mod17":second(C),"covers":len(covers),"full_centered_cover_count":len(covers)*8,"sample":covers[:3]}
print(json.dumps([run(9,3,12),run(10,4,4)],sort_keys=True,indent=2))
