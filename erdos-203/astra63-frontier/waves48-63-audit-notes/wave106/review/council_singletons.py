from itertools import combinations
from math import isqrt
from collections import deque
import json
def primes(cap): return [p for p in range(5,cap+1) if all(p%d for d in range(2,isqrt(p)+1))]
def edges(q,A,m):return {( (x+y)%q,(x+m*y)%q) for x in A for y in range(2,q)}
def ensure(ok, detail):
    if not ok: raise ValueError(detail)
def matching(q,E):
    adj=[[] for _ in range(q)]
    for u,v in sorted(E):adj[u].append(v)
    L={}; R={}
    for s in range(q):
        Q=deque([s]); seen={s}; parent={}
        while Q:
            u=Q.popleft()
            for v in adj[u]:
                if v in parent:continue
                parent[v]=u
                if v not in R:
                    while True:
                        u=parent[v]; old=L.get(u)
                        L[u]=v;R[v]=u
                        if old is None:break
                        v=old
                    Q.clear();break
                w=R[v]
                if w not in seen:seen.add(w);Q.append(w)
            else:continue
            break
    return L,R
def unique(q,E,L,R):
    # Any minimum cover of size matching is a transversal of matched edges.
    # Reachability from unmatched left in alternating graph fixes right-selected
    # vertices, and reachability from unmatched right fixes left-selected.
    left_zero=set(range(q))-L.keys(); right_zero=set(range(q))-R.keys()
    while True:
        old=len(left_zero)+len(right_zero)
        for u,v in E:
            if u in left_zero and v in R:left_zero.add(R[v])
            if v in right_zero and u in L:right_zero.add(L[u])
        if old==len(left_zero)+len(right_zero):break
    C=set(range(q))-left_zero; D=set(range(q))-right_zero
    ensure(len(C)+len(D)==len(L) and all(u in C or v in D for u,v in E),(q,C,D))
    return len(C),len(D)
sym=direct_count=0
for q in primes(13):
    for a,b in combinations(range(1,q),2):
        A=(0,a,b)
        for m in range(2,q):
            E=edges(q,A,m)
            for t in A:
                ensure(edges(q,{(x-t)%q for x in A},m)=={((u-t)%q,(v-t)%q) for u,v in E},'translation')
            ensure(edges(q,{(-x)%q for x in A},m)=={((1-u)%q,(m-v)%q) for u,v in E},'reflection')
            z=pow(m,-1,q)
            ensure(edges(q,{x*z%q for x in A},z)=={(v*z%q,u*z%q) for u,v in E},'inversion')
            sym+=1
            # Enumerate deletion subsets of left; all remaining right neighbors forced.
            adj=[0]*q
            for u,v in E:adj[u]|=1<<v
            for mask in range(1,(1<<q)-1):
                c=mask.bit_count(); d=0
                if c<2 or c>q-3:continue
                for u in range(q):
                    if not (mask>>u)&1:d|=adj[u]
                ensure(c+d.bit_count()>=q,('interior',q,A,m,mask))
            direct_count+=1
known=[]
for q in primes(199):
    for m in {3*pow(2,-1,q)%q,2*pow(3,-1,q)%q}:
        s=m if m==3*pow(2,-1,q)%q else 1
        for t in (0,s,2*s%q):
            A=tuple(sorted({(-t)%q,(s-t)%q,(2*s-t)%q}))
            E=edges(q,A,m);L,R=matching(q,E)
            ensure(len(L)==q-1,(q,A,m,len(L)))
            if q>=7:
                c,d=unique(q,E,L,R);ensure(min(c,d)==1,(q,A,m,c,d))
            known.append([q,m,A])
q=17; Q=[]
for a,b in combinations(range(1,q),2):
    A=(0,a,b)
    canon=min(tuple(sorted((sign*(x-t))%q for x in A)) for sign in (-1,1) for t in A)
    if tuple(A)!=canon:continue
    for m in range(2,q):
        if (3*m*m+2*m+3)%q:continue
        E=edges(q,A,m);L,R=matching(q,E)
        if len(L)<q:
            c,d=unique(q,E,L,R);ensure(min(c,d)==1,(q,m,A,c,d));Q.append([m,A,c,d])
ensure(len(Q)==2,Q)
print(json.dumps({'symmetry_cases':sym,'direct_interior_checks':direct_count,'known_deficits_checked':len(known),'balanced_q17_orbit_hits':Q},sort_keys=True))
