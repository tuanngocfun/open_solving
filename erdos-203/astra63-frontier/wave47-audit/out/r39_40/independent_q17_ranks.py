from itertools import product
import json
from pathlib import Path
q=17
def matrix(forms,k):
    N=sum(n for _,_,n in forms)-k
    xs=range(max(0,N-q+1),min(N,q-1)+1)
    out=[]
    for ix in range(4):
        if forms[ix][2]<k:
            out.append([0]*len(xs)); continue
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
def rank(M):
    M=[list(r) for r in M]; n=len(M[0]);rank=0
    for j in range(n):
        piv=next((i for i in range(rank,len(M)) if M[i][j]),None)
        if piv is None:continue
        M[rank],M[piv]=M[piv],M[rank]
        p=pow(M[rank][j],-1,q);M[rank]=[p*v%q for v in M[rank]]
        for i in range(rank+1,len(M)):
            a=M[i][j]
            M[i]=[(x-a*y)%q for x,y in zip(M[i],M[rank])]
        rank+=1
    return rank
rows=[]
for a,b,c,d,m in [(12,11,5,4,11),(11,9,7,5,6)]:
    forms=[(1,0,a),(0,1,b),(1,1,c),(1,m,d)]
    M1=[row[2:] for row in matrix(forms,1)]
    M3=matrix(forms,3); act=[i for i,(_,_,n) in enumerate(forms) if n>=5]
    M5=[[row[i] for i in act] for row in matrix(forms,5)]
    ranks=[rank(M1),rank(M3),rank(M5)]
    expected=[2,4,len(act)]
    if ranks!=expected:raise RuntimeError((ranks,expected))
    rows.append(dict(m=m,ranks=ranks,active5=act))
print(rows); Path('q17_rank_results.json').write_text(json.dumps(rows,indent=2)+'\n')
