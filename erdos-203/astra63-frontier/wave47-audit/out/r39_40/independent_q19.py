from itertools import combinations,product
from collections import defaultdict
import json
from pathlib import Path
q=19
def esym(S):
    e=[1]+[0]*len(S)
    for x in S:
        for j in range(len(S),0,-1): e[j]=(e[j]+x*e[j-1])%q
    return e
def matrix(m,k):
    forms=[(1,0,14),(0,1,14),(1,1,4),(1,m,4)]
    N=36-k
    xs=range(max(0,N-q+1),min(N,q-1)+1)
    out=[]
    for ix in range(4):
        poly=[1]
        for j,(a,b,n) in enumerate(forms):
            for i in range(n-(k if j==ix else 0)):
                tmp=[0]*(len(poly)+1)
                for t,v in enumerate(poly):
                    tmp[t]=(tmp[t]+b*v)%q
                    tmp[t+1]=(tmp[t+1]+a*v)%q
                poly=tmp
        out.append([poly[x] for x in xs])
    return list(zip(*out))
def nulls(M,n):
    return [v for v in product(range(q),repeat=n) if all(sum(x*y for x,y in zip(r,v))%q==0 for r in M)]
A=defaultdict(list)
for S in combinations(range(q),5):
    if sum(S)%q:continue
    e=esym(set(range(q))-set(S));A[e[2],e[3]].append(S)
C=defaultdict(list)
for S in combinations(range(q),4):
    e=esym(S)
    if e[1]:continue
    C[e[2],e[3]].append(S)
rows=[]
for m in (7,11):
    m1=[row[2:] for row in matrix(m,1)]
    ks1=nulls(m1,2);ks2=nulls(matrix(m,2),4);ks3=nulls(matrix(m,3),4)
    if ks1!=[(0,0)]:raise RuntimeError('M1 not full rank')
    n=0
    for a,b,c,d in ks2:
      for t,u,v,w in ks3:
       for aa,bb,cc,dd in product(A[a,t],A[b,u],C[c,v],C[d,w]):
        n+=1
        if all((x+y)%q in cc or (x+m*y)%q in dd for x in aa for y in bb):raise RuntimeError('cover found')
    rows.append(dict(m=m,kernel_sizes=[len(ks1),len(ks2),len(ks3)],all_candidates=n))
print(rows)
Path('q19_results.json').write_text(json.dumps(rows,indent=2)+'\n')
