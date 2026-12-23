#!/usr/bin/env python3
"""Independent finite two-CRT-fibre exclusion. No bare asserts."""
from math import gcd,isqrt
from collections import Counter
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path
M=1500000
s=bytearray([1])*(M+1)
s[:2]=b'\0\0'
for p in range(2,isqrt(M)+1):
 if s[p]:s[p*p::p]=b'\0'*len(s[p*p::p])
pp=list(i for i,v in enumerate(s) if v)
def get(L,q1,q2):
 if L%(q1*q2)!=0 or L%(q1*q1)==0 or L%(q2*q2)==0:raise ValueError('squarefree CRT required')
 g=gcd((1<<L)-1,3**L-1)
 p0=[]
 for p in pp:
  if g%p==0:
   while g%p==0:g//=p
   p0.append(p)
   if g==1:break
 if g!=1:raise ValueError(L,g)
 div=[];h=L
 for q in pp:
  if q*q>h:break
  if h%q==0:
   div.append(q)
   while h%q==0:h//=q
 if h>1:div.append(h)
 def order(p):
  e=L
  for q in div:
   while e%q==0 and pow(2,e//q,p)==pow(3,e//q,p)==1:e//=q
  if pow(2,e,p)!=1 or pow(3,e,p)!=1 or any(e%q==0 and pow(2,e//q,p)==pow(3,e//q,p)==1 for q in div):
   raise ValueError('order')
  return e
 def dr(p,e,q):
  a,b=pow(2,e//q,p),pow(3,e//q,p)
  if a==b==1:raise ValueError('zero direction')
  if a==1:return q
  for m in range(q):
   if pow(a,m,p)==b:return m
  raise ValueError(p,e,q)
 p0=[(p,order(p)) for p in p0 if p>3]
 c={(i,j):[] for i in range(2) for j in range(2)}
 for p,e in p0:c[int(e%q1==0),int(e%q2==0)].append((p,e))
 d10=[dr(p,e,q1) for p,e in c[1,0]]
 d01=[dr(p,e,q2) for p,e in c[0,1]]
 d11=[(dr(p,e,q1),dr(p,e,q2),p) for p,e in c[1,1]]
 return c,d10,d01,d11
def poly(q,c):
 N=sum(c.values())
 if N>=2*q-1:return None
 coeff=[1]
 for d,k in c.items():
  for _ in range(k):
   nxt=[0]*(len(coeff)+1)
   for i,x in enumerate(coeff):
    if d==q:nxt[i]=(nxt[i]+x)%q # index x exponent, normal y
    else:nxt[i]=(nxt[i]+d*x)%q;nxt[i+1]=(nxt[i+1]+x)%q
   coeff=nxt
 for i in range(max(0,N-q+1),min(q-1,N)+1):
  if coeff[i]:return (i,N-i,coeff[i])
def obs(q,c):
 N=sum(c.values());D=len(c);m=max(c.values(),default=0)
 if N<q:return ['count',N]
 if m<q and N-m<q:return ['parallel',N,m]
 if D<=q and N<q-1+D:return ['jamison',N,D]
 p=poly(q,c)
 if m<q and p:return ['poly',*p]
 return None
def run(L,q1,q2,lp=False):
 c,a,b,d=get(L,q1,q2)
 base=sum((Fraction(1,e) for p,e in c[0,0]),Fraction())
 result=dict(L=L,q1=q1,q2=q2,partition=[len(c[0,0]),len(c[1,0]),len(c[0,1]),len(c[1,1])],base=str(base),hist_q1=Counter(a),hist_q2=Counter(b),mixed=d)
 if base>=1:return result|dict(excluded=False,reason='base density')
 edges=[(i,j) for i in range(len(d)) for j in range(i+1,len(d)) if d[i][0]!=d[j][0]]
 fmin=None;rmin=None;eligible=[];minimal=[]
 for r in range(len(d)+1):
  for subset in combinations(range(len(d)),r):
   h=Counter(b+[d[i][1] for i in subset])
   if not obs(q2,h):
    z=Counter(d[i][0] for i in subset);f=(r*r-sum(x*x for x in z.values()))//2
    if rmin is None:rmin=r
    if fmin is None or f<fmin:fmin=f
    S=sum(1<<i for i in subset)
    eligible.append(S)
    if lp and not any(S&m==m for m in minimal):minimal.append(S)
 result|=dict(rmin=rmin,fmin=fmin,eligible=len(eligible),T=len(edges))
 if not eligible:return result|dict(excluded=bool(obs(q1,Counter(a))),reason='q2 catalogue impossible and c10 impossible' if obs(q1,Counter(a)) else 'q2 impossible but c10 unresolved',q1_obs=obs(q1,Counter(a)))
 if not fmin:return result|dict(excluded=False,reason='no positive pair bound')
 u=len(edges)//fmin
 if lp:
  import numpy as np
  from scipy.optimize import linprog
  A=np.array([[int(S&(1<<i) and S&(1<<j))>0 for i,j in edges] for S in minimal],dtype=float)
  # use exact upward rounding
  sol=linprog(np.ones(len(edges)),A_ub=-A,b_ub=-np.ones(len(A)),bounds=(0,None),method='highs')
  if sol.success:
   Q=10**8
   numerators=[max(0,int(np.ceil(w*Q))) for w in sol.x]
   # rounding may undershoot constraint a handful units; add uniform tiny positive slack to each resource
   minsum=min(sum(w for w,(i,j) in zip(numerators,edges) if S&(1<<i) and S&(1<<j)) for S in minimal)
   if minsum<Q:numerators=[w+Q-minsum for w in numerators]
   if not all(sum(w for w,(i,j) in zip(numerators,edges) if S&(1<<i) and S&(1<<j))>=Q for S in minimal):raise ValueError('dual')
   bound=Fraction(sum(numerators),Q)
   u=min(u,int(bound))
   result|=dict(minimal=len(minimal),dual=dict(den=Q,edges=edges,weights=numerators,certificate_total=str(bound)))
 obs1=[(k,obs(q1,Counter(a+[k]*u))) for k in range(q1+1)]
 return result|dict(u_max=u,augment=obs1,excluded=any(t for k,t in obs1))
if __name__=='__main__':
 import sys
 periods=[120120,180180,240240,288288,432432,576576] if len(sys.argv)==1 else [int(x) for x in sys.argv[1:]]
 for L in periods:
  row=run(L,11,13,lp=True)
  print(json.dumps(row),flush=True)
