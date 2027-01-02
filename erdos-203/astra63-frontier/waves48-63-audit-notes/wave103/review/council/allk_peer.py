from math import comb,isqrt
import json
from pathlib import Path
P=[p for p in range(5,10001) if all(p%d for d in range(2,isqrt(p)+1))]
def rank(M,p):
    M=[[x%p for x in row] for row in M]
    j=0
    for i in range(len(M[0])):
        pivot=next((k for k in range(j,len(M)) if M[k][i]),None)
        if pivot is None: continue
        M[j],M[pivot]=M[pivot],M[j]
        a=pow(M[j][i],-1,p)
        M[j]=[(a*x)%p for x in M[j]]
        for k,row in enumerate(M):
            if k!=j:
                M[k]=[(x-row[i]*y)%p for x,y in zip(row,M[j])]
        j+=1
        if j==len(M):break
    return j
# odd subgroup membership independently via 2-adic decomposition of p-1
safe=[]
for p in P:
    odd=p-1
    while odd%2==0:odd//=2
    if pow(2,odd,p)==pow(3,odd,p)==1:safe.append(p)
hits=[];consistent=[]
for k in range(2,21):
    for t in (0,1):
        N=4*k+2*t
        for p in P:
            if (-8*pow(3,4*k-1+2*t,p))%p!=1:continue
            hits.append([k,t,p])
            # literal augmented system at eps=1, columns from binomial expansion 
            M=[[comb(N,i),comb(N-2,i),comb(N-2,i)] for i in (0,1,2)]
            rhs=[-comb(N,i) for i in (2,3,4)]
            if rank(M,p)!=2:raise ValueError((k,t,p,M))
            if rank([r+[v] for r,v in zip(M,rhs)],p)==2:consistent.append([k,t,p])
prior=json.loads(Path('/tmp/w103audit/review/allk/independent_BO.json').read_text())
if len(safe)!=155 or len(hits)!=83 or consistent!=prior['consistent_cases']:raise ValueError('mismatch')
print(json.dumps({'primes':len(P),'slope_safe':len(safe),'slope_hits':len(hits),'distinct_primes':len(set(h[-1] for h in hits)),'consistent':len(consistent),'inconsistent':len(hits)-len(consistent),'all_25_match':True,'p23_slope_safe':23 in safe},indent=2))
