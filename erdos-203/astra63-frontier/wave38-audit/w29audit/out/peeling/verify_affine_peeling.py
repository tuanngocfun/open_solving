#!/usr/bin/env python3
"""Exact affine-plane enumeration for maximal q-depth peeling."""
from itertools import combinations
from collections import Counter
from random import Random
from math import comb
def check(cond, msg):
    if not cond:
        raise RuntimeError(msg)
def lines(q):
    # Line d<q is y=d*x+b; direction d=q is x=b.
    result=[]
    for d in range(q+1):
        for b in range(q):
            points=((b,y) for y in range(q)) if d==q else ((x,(d*x+b)%q) for x in range(q))
            mask=sum(1<<(x*q+y) for x,y in points)
            result.append((d,b,mask))
    check(len({m for _,_,m in result})==q*(q+1),"duplicate lines")
    return result
def audit(q, subsets, expected=None):
    seq=lines(q); full=(1<<(q*q))-1
    counts=Counter(); covers=Counter()
    for ids in subsets:
        n=len(ids); counts[n]+=1
        c=Counter(seq[i][0] for i in ids); m=max(c.values(), default=0)
        mask=0
        for i in ids: mask|=seq[i][2]
        covered=(mask==full)
        if covered:
            covers[n]+=1
            check(n>=q,"q bound")
            if m<q: check(n-m>=q,"missing-line obstruction")
            if n==q: check(m==q,"parallel classification")
            if n==q+1 and m<q:
                check(m==1,"pencil directions")
                intersection=full
                for i in ids: intersection&=seq[i][2]
                check(intersection.bit_count()==1,"pencil concurrency")
        if mask==full and n<q: raise RuntimeError("invalid prune")
    if expected is not None:
        check(sum(counts.values())==expected,"enumeration scope")
        check(covers[q]==q+1,"parallel count")
        # q+1 directions, q² pencils; q+1 directions each q² nonparallel
        # extra lines to a q-parallel block (for q>=2 no duplicate such blocks).
        check(covers[q+1]==q*q*(q+2),"pencil+parallel count")
    return dict(counts),dict(covers)
def main():
    for q in (2,3,5):
        n=q*(q+1); all_subsets=(c for k in range(q+2) for c in combinations(range(n),k))
        print("q",q,"exhaustive",audit(q,all_subsets,sum(comb(n,k) for k in range(q+2))))
    q=7; r=Random(20261223); n=q*(q+1)
    print("q",q,"random",audit(q,(tuple(r.sample(range(n),k)) for k in range(q-2,q+5) for _ in range(1000))))
    print("PEELING_AFFINE_CHECKS: PASS")
if __name__=="__main__":main()
