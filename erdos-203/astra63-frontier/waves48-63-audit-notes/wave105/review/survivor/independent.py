#!/usr/bin/env python3
"""Independent W105 r1 and actual local-cover verification. No imports from supplier."""
from itertools import combinations
from math import comb, isqrt
from collections import Counter
import json

def require(x, msg):
    if not x: raise ValueError(msg)

def primes(n):
    return [p for p in range(5,n+1) if all(p%d for d in range(2,isqrt(p)+1))]

def is_power(n,p):
    while n%p==0: n//=p
    return n==1

def elimination(table,N,p,a1):
    rows=[[table[N][s],table[N-2][s],(-a1*table[N][s+2])%p] for s in (0,1)]
    for c in (0,1):
        i=next(i for i in range(c,2) if rows[i][c])
        rows[i],rows[c]=rows[c],rows[i]
        k=pow(rows[c][c],-1,p)
        rows[c]=[v*k%p for v in rows[c]]
        k=rows[1-c][c]
        rows[1-c]=[(x-k*y)%p for x,y in zip(rows[1-c],rows[c])]
    b,S=rows[0][2],rows[1][2]
    return (b,S) if all((b*table[N][s]+S*table[N-2][s]+a1*table[N][s+2])%p==0 for s in range(N-1)) else None

def matching(A,B,m,q):
    adj=[set() for _ in range(q)]
    for x in A:
        for y in B: adj[(x+y)%q].add((x+m*y)%q)
    match={}
    def augment(z,seen):
        for w in adj[z]:
            if w in seen: continue
            seen.add(w)
            if w not in match or augment(match[w],seen):
                match[w]=z
                return True
        return False
    for z in range(q): augment(z,set())
    return len(match)

def run():
    totals=Counter(); survivors=[]
    # Independently solve the actual linear system rather than assume closed formula.
    for p in primes(250):
        table=[[1]]
        for n in range(1,501):
            prev=table[-1]; table.append([1]+[(a+b)%p for a,b in zip(prev,prev[1:])]+[1])
        for N in range(4,501):
            result=elimination(table,N,p,1)
            require((result is not None)==is_power(N+1,p),f"theorem mismatch {N,p}")
            totals["theorem"]+=1
            if result is not None: survivors.append([N,p])
            require(elimination(table,N,p,0)==(0,0),"degenerate mismatch")
            totals["degenerate"]+=1
    # independent certificate via maximum bipartite matching, all slopes not just m=2
    q=11; bins={}; example={}
    for m in range(2,q):
        cnt=Counter()
        for A in combinations(range(q),3):
            for missing in combinations(range(q),2):
                B=tuple(y for y in range(q) if y not in missing)
                k=matching(A,B,m,q)
                cnt[k]+=1
                if k<q and str(m) not in example: example[str(m)]={"A":A,"B":B,"matching":k}
        bins[str(m)]=dict(sorted(cnt.items()))
    # Valid reciprocal series with all higher coefficients zero: subset {0}.
    # More meaningful degree-3 reciprocal A with h1=h2=h3=0 impossible unless all zero,
    # but do not equate sample checks to universal theorem.
    return {"linear_system":dict(totals),"survivors":survivors,"matching_histograms_by_slope":bins,"nonperfect_examples":example}

if __name__=="__main__":
    print(json.dumps(run(),indent=2))
