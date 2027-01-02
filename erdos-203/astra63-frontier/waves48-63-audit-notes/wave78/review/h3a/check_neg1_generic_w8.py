#!/usr/bin/env python3
import runpy,contextlib,io,json
from pathlib import Path
from math import comb,gcd,lcm
from itertools import combinations
from sympy import Matrix, factorint
with contextlib.redirect_stdout(io.StringIO()):h=runpy.run_path(str(Path(__file__).with_name('check_unreduced.py')))
matrix=h['matrix'];strip=h['strip']
def ev(f):
    v=0
    for x in f:v=x-v
    return v
def get_matrix(t,w):
    ma,act=matrix(t,w)
    return Matrix([[ev(f) for f in row] for row in ma]),act
def rem(n,p):
    d=len(p)-1;v=[0]*(max(n,d-1)+1);v[n]=1
    for k in range(n,d-1,-1):
        x=v[k]
        for j in range(1,d+1):v[k-j]-=x*p[j]
        v[k]=0
    return v[:d]
def calc_exact(t,m,w,E):
    a,b,c,d=t
    A,B,C,D=[[int(x) for x in e]+[0]*(n+1-len(e)) for e,n in zip(E,t)]
    R=[rem(i,A) for i in range(c+d+1)];S=[rem(i,B) for i in range(c+d+1)]
    T=c+d-w;pair=[(i,T-i) for i in range(a) if 0<=T-i<b];out=[0]*len(pair)
    for j,u in enumerate(C):
        if not u:continue
        for k,v in enumerate(D):
            if not v or j+k>w:continue
            h=c-j;l=d-k
            for i in range(h+1):
                for n in range(l+1):
                    z=u*v*comb(h,i)*comb(l,n)*m**n;X=h-i+l-n;Y=i+n
                    for p,(xx,yy) in enumerate(pair):out[p]+=z*R[X][xx]*S[Y][yy]
    return out
def minor_gcd(M,n):
    g=0
    for i in combinations(range(M.rows),n):
        for j in combinations(range(M.cols),n):
            g=gcd(g,abs(int(M.extract(i,j).det())))
            if strip(g)==1:return g
    return g

out=[]
for t in [(11,11,15,5),(11,11,13,7),(11,11,11,9)]:
    M4,act=get_matrix(t,4); ns=M4.nullspace()
    r=M4.rank(); g4=minor_gcd(M4,r)
    if len(ns)!=1:raise ValueError('nullity not one')
    v=ns[0];den=lcm(*(int(x.q) for x in v)); vv=[int(x*den) for x in v];cnt=gcd(*map(abs,vv));vv=[x//cnt for x in vv]
    E=[[1,0,0,0,x] for x in vv]
    M8,act8=get_matrix(t,8)
    rhs=calc_exact(t,-1,8,E)
    aug=M8.row_join(Matrix(rhs))
    g8=minor_gcd(aug,M8.cols+1)
    out.append({'shape':t,'rank4':r,'generic_lead':vv,'rank4_guard':strip(g4),'aug8_gcd_stripped':strip(g8),'factors':{str(k):int(v) for k,v in factorint(strip(g8)).items()}})
print(json.dumps(out))
