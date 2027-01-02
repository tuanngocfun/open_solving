"""Tiny exhaustive oracle for center-coupled uniform top-K residual theorem."""
import itertools as it
import json
from collections import defaultdict

def fibres(S,p):
    d=defaultdict(set)
    for a,b in S:
        d[pow(2,a,p)*pow(3,b,p)%p].add((a,b))
    return [frozenset(v) for v in d.values()] + [frozenset()]

def w(S,p):
    return max(map(len,fibres(S,p)))

def center_unions(S,C):
    return {frozenset().union(*x) for x in it.product(*(fibres(S,p) for p in C))}

def exact_fan(S,P,C,Q):
    return max(len(U)+sum(w(S-U,p) for p in (P-C)|Q) for U in center_unions(S,C))

def uniform(S,P,C,E,K):
    H={p for p in E if w(S,p)>1}
    return max(len(U)+sum(w(S-U,p) for p in P-C)
               +(K+sum(sorted((max(0,w(S-U,q)-1) for q in H),reverse=True)[:K])
                 if S-U else 0)
               for U in center_unions(S,C))
def trial_factors(n):
    out=set()
    p=2
    while p*p<=n:
        if n%p==0:
            out.add(p)
            while n%p==0:n//=p
        p+=1
    if n>1:out.add(n)
    return out
def heavy_exact(S):
    out=set()
    for (a,b),(c,d) in it.combinations(S,2):
        x=abs(2**(max(a-c,0))*3**(max(b-d,0))-2**(max(c-a,0))*3**(max(d-b,0)))
        out |= trial_factors(x)-{2,3}
    return out

def main():
    points=[(0,0),(1,0),(2,0),(0,1),(1,1),(0,2)]
    allp={5,7,11,13,17,19,23,29,31}
    checks=0
    for n in range(1,len(points)+1):
        for sub in it.combinations(points,n):
            S=set(sub)
            heavy=heavy_exact(S)
            if {p for p in allp if w(S,p)>1}!=heavy&allp:
                raise ValueError('heavy mismatch')
            P={5,7}
            E=allp-P
            for C in [set(),{5},{7},{5,7}]:
                for K in range(5):
                    oracle=max(exact_fan(S,P,C,set(Q)) for Q in it.combinations(E,K))
                    pred=uniform(S,P,C,E,K)
                    if oracle!=pred:raise ValueError((S,C,K,oracle,pred))
                    checks+=1
    print(json.dumps({'status':'PASS','uniform_exact_finite_topK_checks':checks,'nonempty_grids':63,'scope':'tiny explicit eligible prime lists; not a new Erdős exclusion'},indent=2))
if __name__=='__main__':main()
