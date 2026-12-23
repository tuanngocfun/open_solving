#!/usr/bin/env python3
"""Independent coefficient and actual-cover check. No bare assertions."""
from itertools import combinations
from collections import Counter
from pathlib import Path
import json

def independent(q,c):
    # Multiply (uX+vY) using a bivariate coefficient dictionary.
    P={(0,0):1}
    for m,n in c.items():
        u,v=(0,1) if m==q else (1,m)
        for _ in range(n):
            Q=Counter()
            for (i,j),s in P.items():
                Q[(i+1,j)]+=u*s
                Q[(i,j+1)]+=v*s
            P={k:s%q for k,s in Q.items() if s%q}
    return {k:s for k,s in P.items() if k[0]<q and k[1]<q}

def lines(q):
    out=[]
    for m in range(q+1):
        for t in range(q):
            mask=sum(1<<(q*x+y) for x in range(q) for y in range(q) if ((y if m==q else x+m*y)-t)%q==0)
            out.append((mask,m))
    return out

def verify_small(q):
    L=lines(q); full=(1<<(q*q))-1
    cache={};tested=actual_covers=0
    for N in range(q,2*q-1):
        for inds in combinations(range(len(L)),N):
            mask=0
            for k in inds:mask|=L[k][0]
            tested+=1
            if mask!=full:continue
            actual_covers+=1
            c=Counter(L[k][1] for k in inds)
            key=tuple(sorted(c.items()))
            if key not in cache:cache[key]=independent(q,c)
            if cache[key]:raise RuntimeError(("false no-cover",q,inds,cache[key]))
    return tested,actual_covers,len(cache)

def check_cases(path):
    j=json.loads(path.read_text())
    for row in j["polynomial"]["polynomial_logs"]:
        q=row["q"];N=row["N"];c={int(k):v for k,v in row["counts"].items()}
        i,s=row["witness"];coef=independent(q,c)
        if N!=sum(c.values()) or coef.get((i,N-i))!=s:raise ValueError(row)
        print("layer",q,N,"coefficient",i,N-i,s)
    print("pool witness check PASS")

if __name__=="__main__":
    for q in (2,3,5):print(q,verify_small(q))
    for filename in ("pilot_1m.json","pilot_200k.json"):
        p=Path(__file__).parent/filename
        if p.exists():check_cases(p)
