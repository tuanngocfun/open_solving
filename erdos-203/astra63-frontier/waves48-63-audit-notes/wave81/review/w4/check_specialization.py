"""Independent exact checks of specialization prerequisites, + smaller Bezout gcd census."""
import importlib.util,os,sys,json,math
from itertools import combinations
from collections import Counter
from pathlib import Path
import sympy as sp
from sympy import Poly,ZZ,QQ
src=Path(sys.argv[1])
spec=importlib.util.spec_from_file_location('t01',src)
t=importlib.util.module_from_spec(spec);spec.loader.exec_module(t)
m=t.m
def det(mat):
    return Poly(sp.Matrix([[e.as_expr() for e in row] for row in mat]).det(method='domain-ge'),m,domain=ZZ)
def minors(mat,k):
    return [det([[mat[i][j] for j in cs] for i in rs]) for rs in combinations(range(len(mat)),k) for cs in combinations(range(len(mat[0])),k)]
def coeff(sh,w,t_,ds):
    a,b,c,d=sh;u=a-1-w+t_+ds[0];v=b-1-t_+ds[1];c-=ds[2];d-=ds[3]
    if min(u,v,c,d)<0 or u+v!=c+d:return Poly(0,m,domain=ZZ)
    # independent convolution polynomial in X, using sparse terms indexed by Y degree
    z=[Poly(1,m,domain=ZZ)]
    for j in range(c+d):
        slope=Poly(1 if j<c else m,m,domain=ZZ)
        zz=[Poly(0,m,domain=ZZ)]*(len(z)+1)
        for i,p in enumerate(z):
            zz[i]+=p;zz[i+1]+=slope*p
        z=zz
    return z[v]
def mat(sh,w):
    return [[coeff(sh,w,r,[w*(j==k) for j in range(4)]) for k in range(4)] for r in range(w+1)]
rows=[]; cnt=Counter()
for a in range(3,12):
  for d in range(2,(a+9)//2+1):
    sh=(a,11,a+9-d,d);a,b,c,d=sh
    h=[Poly(e,m,domain=ZZ) for e in [-m*a*(a+1),b*(b+1),(m-1)*c*(c-1),-m*(m-1)*d*(d-1)]]
    K=coeff(sh,0,0,[0]*4);C,fs=sp.factor_list(K)
    product=Poly(C,m,domain=ZZ)
    for f,e in fs:product*=f**e
    if product!=K or any(p>max(sh) for p in sp.factorint(C)):raise Exception('K0 content/product')
    M2=mat(sh,2);M4=mat(sh,4);act=[j for j,n in enumerate(sh) if n>=4];A=[[row[j] for j in act] for row in M4];Ab=[]
    for r,row in enumerate(A):
      z=sum((h[j]*h[k]*coeff(sh,4,r,[2*(i in [j,k]) for i in range(4)]) for j,k in combinations(range(4),2)),Poly(0,m,domain=ZZ))
      if a==3:z+=h[0]**2*M4[r][0]
      Ab.append(row+[-z])
    for f,e in fs:
      if f.degree()==1 and (not f.eval(0) or not f.eval(1)):continue
      ff=f.set_domain(QQ)
      for row in M2:
        if not sum((x*y for x,y in zip(row,h)),Poly(0,m,domain=ZZ)).set_domain(QQ).rem(ff).is_zero:raise Exception(('kernel',sh,f))
      r2=t.rank_qf([[p.set_domain(QQ) for p in row] for row in M2],ff)
      if r2!=3:cnt['rank2']+=1;continue
      r=t.rank_qf([[p.set_domain(QQ) for p in row] for row in A],ff)
      s=t.rank_qf([[p.set_domain(QQ) for p in row] for row in Ab],ff)
      if s<=r:cnt['generic_consistent']+=1;continue
      am=minors(A,r+1)
      if any(not G.rem(f).is_zero for G in am):raise Exception(('rank_upper',sh,f))
      cnt['rank_upper_minors']+=len(am)
      constants=[]
      for G in minors(Ab,r+1):
        if G.rem(f).is_zero:continue
        Q,R,C=t.bezout_zz(f,G)
        if f*Q+G*R!=Poly(C,m,domain=ZZ):raise Exception('Bezout')
        constants.append(C)
      g=math.gcd(*constants);cnt['bezout']+=len(constants);cnt['inconsistent']+=1
      rows.append({'shape':sh,'f':str(f.as_expr()),'r':r,'s':s,'cgcd':str(g),'bits':g.bit_length()})
print(json.dumps({'counts':cnt,'max_cgcd_bits':max(r['bits'] for r in rows),'rows':rows},indent=2))
