#!/usr/bin/env python3
"""Determine smallest uncovered point-set cardinality within a 4x4 coordinate window.
Uses full residue-bin union masks and downward closure, no SAT solver."""
import itertools
import json
import math
from minimal_independent import factor

def survey(L, size=4):
    S=list(itertools.product(range(size),repeat=2))
    n=len(S)
    G=math.gcd(2**L-1,3**L-1)
    states={0}
    for p in factor(G):
        masks={0}|{sum(1<<i for i,(a,c) in enumerate(S) if (r*2**a*3**c+1)%p==0) for r in range(p)}
        states={a|b for a in states for b in masks}
    coverable=bytearray(1<<n)
    for a in states: coverable[a]=1
    for j in range(n):
        bit=1<<j
        for a in range(1<<n):
            if a&bit and coverable[a]: coverable[a^bit]=1
    bad=[a for a in range(1<<n) if not coverable[a]]
    min_n=min(map(int.bit_count,bad)) if bad else None
    minimum=[a for a in bad if a.bit_count()==min_n]
    return {"L":L,"window":size,"prime_count":len(factor(G)),"union_masks":len(states),
            "all_subsets":1<<n,"coverable_subsets":sum(coverable),
            "min_UNSAT_cardinality":min_n,"minimum_count":len(minimum),
            "example":[S[i] for i in range(n) if minimum and minimum[0]>>i&1]}
if __name__=="__main__":
    print(json.dumps([survey(L) for L in (6,12,24,36,48)],indent=2))
