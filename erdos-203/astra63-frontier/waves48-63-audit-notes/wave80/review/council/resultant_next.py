"""Exact generic W4 ranks on K0 factors; finite prime census is a follow-up."""
from math import comb
from itertools import combinations
from sympy import Poly, Symbol, QQ, factor_list
from functools import lru_cache
import json
m=Symbol('m')
@lru_cache(None)
def K(u,v,c,d):
    if min(u,v,c,d)<0 or u+v!=c+d:return Poly(0,m,domain=QQ)
    return Poly(sum(comb(c,v-j)*comb(d,j)*m**j for j in range(d+1) if 0<=v-j<=c),m,domain=QQ)
def coeff(sh,w,t,ds):
    a,b,c,d=sh
    return K(a-1-w+t+ds[0],b-1-t+ds[1],c-ds[2],d-ds[3])
def mat(sh,w):
    return [[coeff(sh,w,t,[w*(i==j) for i in range(4)]) for j in range(4)]for t in range(w+1)]
def rank(A,f):
    A=[[a.rem(f) for a in row] for row in A]; r=0
    for j in range(len(A[0])):
        i=next((i for i in range(r,len(A)) if not A[i][j].is_zero),None)
        if i is None:continue
        A[r],A[i]=A[i],A[r]
        inv=A[r][j].invert(f)
        A[r]=[(x*inv).rem(f) for x in A[r]]
        for i in range(r+1,len(A)):
            z=A[i][j]
            A[i]=[(x-z*y).rem(f) for x,y in zip(A[i],A[r])]
        r+=1
        if r==len(A):break
    return r
out=[]
for a in range(3,12):
    for d in range(2,(a+9)//2+1):
        sh=(a,11,a+9-d,d);a,b,c,d=sh
        h=[Poly(x,m,domain=QQ) for x in [-m*a*(a+1),b*(b+1),(m-1)*c*(c-1),-m*(m-1)*d*(d-1)]]
        M2=mat(sh,2);M4=mat(sh,4);act=[j for j,n in enumerate(sh) if n>=4]
        A=[[row[j] for j in act] for row in M4]
        rhs=[]
        for t in range(5):
            z=sum((h[j]*h[l]*coeff(sh,4,t,[2*(i==j or i==l) for i in range(4)]) for j,l in combinations(range(4),2)),Poly(0,m,domain=QQ))
            if a<4:z+=h[0]**2*M4[t][0]
            rhs.append(-z)
        for f,e in factor_list(K(a-1,b-1,c,d))[1]:
            if f.degree()==1 and (f.eval(0)==0 or f.eval(1)==0):continue
            r2=rank(M2,f)
            if r2==3:
                r=rank(A,f);s=rank([row+[y] for row,y in zip(A,rhs)],f)
                out.append({'shape':sh,'f':str(f.as_expr()),'r2':r2,'r':r,'s':s})
            else:out.append({'shape':sh,'f':str(f.as_expr()),'r2':r2})
print(json.dumps(out,indent=2))
