#!/usr/bin/env python3
"""Bounded cofactor peeling test for regenerated census hits (not global)."""
import argparse,collections,functools
@functools.lru_cache(maxsize=None)
def factors(n):
    out={}
    f=2
    while f*f<=n:
        v=0
        while n%f==0:
            n//=f
            v+=1
        if v: out[f]=v
        f=3 if f==2 else f+2
    if n>1:out[n]=1
    return out
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("hits")
    args=ap.parse_args()
    data=collections.defaultdict(dict)
    for line in open(args.hits):
        row=line.split()
        if row[0]!='H':continue
        q,p,e,b=map(int,row[1:])
        if p in data[q] or (p-1)%e or e%(q*q) or b%q not in (0,1):
            raise ValueError(row)
        data[q][p]=e
    for q,ps in sorted(data.items()):
        n0=len(ps); rounds=0
        while ps:
            maxv={}; indexes=collections.defaultdict(list)
            for p,e in ps.items():
                for r,v in factors(e).items():
                    if v>maxv.get(r,0):
                        maxv[r]=v; indexes[r]=[p]
                    elif v==maxv[r]:
                        indexes[r].append(p)
            # All deletions are justified for the same initial family.
            # Sequentially choosing a single witness guarantees validity.
            eligible=[r for r in maxv if len(indexes[r])<r]
            if not eligible:break
            # Simultaneous deletion valid: an inclusion-minimal cover within this
            # family cannot use any prime of an underfull maximal group.
            to_remove=set().union(*(set(indexes[r]) for r in eligible))
            for p in to_remove:del ps[p]
            rounds+=1
            print(q,rounds,"witness_groups",len(eligible),"removed",len(to_remove),"remaining",len(ps))
        print(q,"INITIAL",n0,"SURVIVING",len(ps),"ROUNDS",rounds)
        print(q,"DISTINCT_SURVIVOR_ORDERS",len(set(ps.values())))
if __name__=='__main__':main()
