from itertools import combinations
from math import isqrt
import json
from pathlib import Path

def primes(n):
    return [q for q in range(5,n+1) if all(q%d for d in range(2,isqrt(q)+1))]
def graph(q,a,b,m):
    adj=[set() for i in range(q)]
    for x in (0,a,b):
        for y in range(2,q):
            adj[(x+y)%q].add((x+m*y)%q)
    return adj

def matching(adj):
    n=len(adj); right=[-1]*n
    def aug(u,seen):
        for v in adj[u]:
            if v in seen:continue
            seen.add(v)
            if right[v]<0 or aug(right[v],seen):
                right[v]=u;return True
        return False
    k=sum(aug(u,set()) for u in range(n))
    return k,right
def closure(adj,right):
    # A vertex cover of q-1 must select exactly one vertex from each matching edge.
    n=len(adj); unmatched_left=set(range(n))-set(right)
    yes={u for u in range(n) if any(right[v]<0 for v in adj[u])}
    no=set(unmatched_left)
    impl=[set() for i in range(n)]; rev=[set() for i in range(n)]
    for u in range(n):
        for v in adj[u]:
            k=right[v]
            if k>=0:
                impl[k].add(u);rev[u].add(k)
    def expand(s,g):
        stack=list(s)
        while stack:
            for v in g[stack.pop()]-s:s.add(v);stack.append(v)
    expand(yes,impl);expand(no,rev)
    if yes&no:raise ValueError("inconsistent")
    return (len(yes),len(no),n-len(yes|no))
def subset_oracle(adj):
    n=len(adj); actual=[]
    for c in range(1,n-1):
        for C in combinations(range(n),c):
            D=set().union(*(adj[u] for u in range(n) if u not in C))
            if c+len(D)<=n-1:actual.append((c,len(D)))
    return sorted(set(actual))

small=[]; checks=direct=0; deficits=[]
for q in primes(31):
    for a,b in combinations(range(1,q),2):
        for m in range(2,q):
            g=graph(q,a,b,m);k,r=matching(g);checks+=1
            if q<=11:
                found=subset_oracle(g);direct+=1
                if bool(found)!=(k<q):raise ValueError((q,a,b,m,k,found))
                if any(min(c,d)>1 for c,d in found):raise ValueError(("interior",q,a,b,m,found))
            if k<q:
                cl=closure(g,r)
                if k!=q-1 or (q>=7 and (cl[2] or min(cl[0],q-1-cl[0])!=1)):raise ValueError((q,a,b,m,k,cl))
                deficits.append((q,a,b,m,k,cl))
# Every singleton A has the normalized translates of AP step m or the inverse-slope mapped AP.
# Enumerate directly at q<=199 to check closure; no inference for unmatched non-extremal graphs.
ext=[]
for q in primes(199):
    for m in {3*pow(2,-1,q)%q,2*pow(3,-1,q)%q}:
        if m<=1:continue
        step=m if m==3*pow(2,-1,q)%q else 1
        # slope inversion maps A -> A/m, normalized B remains {2,...,q-1}.
        for x in (0,step,2*step%q):
            a,b=sorted({(-x)%q,(step-x)%q,(2*step-x)%q}-{0})
            g=graph(q,a,b,m); k,r=matching(g)
            if k!=q-1:raise ValueError((q,m,a,b,k))
            cl=closure(g,r)
            if q>=7 and (cl[2] or min(cl[0],q-1-cl[0])!=1):raise ValueError((q,m,a,b,cl))
            ext.append((q,a,b,m,k,cl))
out={'kuhn_all_normalized_q_le31':checks,'mincover_subsets_q_le11':direct,'deficits_small':deficits,'singleton_closure_q_le199':ext}
Path(__file__).with_name('oracle.json').write_text(json.dumps(out,indent=2)+'\n')
print(checks,direct,len(deficits),len(ext))
