#!/usr/bin/env python3
"""Portable outward-rounded residue convolution. Same kernel as analytic_single_partner.py.
T=10^36, each distribution is a nonnegative interval of integer multiples of 1/T.
Every local geometric mass is exact rational, rounded only after residue aggregation.
"""
from fractions import Fraction as F
from collections import defaultdict
from math import gcd,isqrt,prod
from pathlib import Path
from functools import lru_cache
import json,sys,os,ctypes
S=10**24; T=10**36; D=F(20,17)
RHO={(x['A'],x['B']):F(x['rho_exact']) for x in json.load(open(Path(__file__).with_name('rho_table.json')))['buckets'].values()}
def need(c,msg='invariant'):
 if not c:raise ValueError(msg)
def prime(n):return n>=2 and all(n%d for d in range(2,isqrt(n)+1))
def val(n,r):
 v=0
 while n%r==0:n//=r;v+=1
 return v
def branches(a,b):
 if a>=1 and not(a>=3 and b>=1):yield 1
 if (a>=2 and b>=1) or (a==0 and b==0):yield 2
def fl(x):return x.numerator//x.denominator
def ce(x):return -fl(-x)
def native_conv(a,b,M):
 lib=ctypes.CDLL(str(Path(__file__).with_name('accel.so')))
 u=ctypes.c_uint64; arr=ctypes.POINTER(u)
 fn=lib.residue_conv;fn.argtypes=[u,arr,u,arr,u,arr];fn.restype=ctypes.c_int
 mask=(1<<64)-1
 def pack(a):
  data=[]
  for r,(l,h) in a.items():
   need(0<=l<=h<2**128)
   data.extend((r,l&mask,l>>64,h&mask,h>>64))
  return (u*len(data))(*data)
 A,B=pack(a),pack(b); C=(u*(8*M))()
 need(fn(M,A,len(a),B,len(b),C)==0,'native convolution failed')
 out={}
 for r in range(M):
  i=8*r
  lo=sum(C[i+k]<<(64*k) for k in range(4)); hi=sum(C[i+k+4]<<(64*k) for k in range(4))
  if hi:out[r]=(lo//T,(hi+T-1)//T)
 return out
def solve(q,p,f,ell,ell2=1,wheel=385,U=400_000_000,cap=None):
 need(prime(q) and prime(p) and prime(ell) and ell not in (2,3,5,7,11,q))
 need(ell2==1 or prime(ell2) and ell2 not in (2,3,5,7,11,q,ell))
 need(wheel in (5,385) and U>=max(p,ell,ell2))
 need((p-1)%f==0 and (p-1)//f in (1,2) and pow(2,f,p)==pow(3,f,p)==1 and gcd(p,385)==1)
 pr=[r for r in range(2,q+1) if prime(r)]; prior=pr[:-1]
 V={r:val(f,r) for r in pr}; need(V[q]>=1 and f==prod(r**v for r,v in V.items()))
 need(all(pow(2,f//r,p)!=1 or pow(3,f//r,p)!=1 for r in pr if V[r]))
 need((p-1)//f in branches(V[2],V[3]))
 if cap is not None: U=prod(pr)**cap
 t=ell*ell2; M=wheel*t
 def weight(r,k):
  v=V[r]
  if r==q:return F(1,r**(v+k))
  return (D if 11<=r<q and max(v,k)>0 else F(1))/r**max(v,k)
 def conv(a,b):
  if os.environ.get('SIEVE_NATIVE')=='1':return native_conv(a,b,M)
  A=defaultdict(lambda:[0,0])
  for x,(lo,hi) in a.items():
   for y,(ll,hh) in b.items():
    z=A[x*y%M]; z[0]+=lo*ll;z[1]+=hi*hh
  return {r:(a//T,(b+T-1)//T) for r,(a,b) in A.items()}
 def add(*arr):
  A=defaultdict(lambda:[0,0])
  for a in arr:
   for r,(lo,hi) in a.items(): A[r][0]+=lo;A[r][1]+=hi
  return dict(A)
 def scale(a,d):
  return {r:(fl(lo*d),ce(hi*d)) for r,(lo,hi) in a.items()}
 @lru_cache(None)
 def local(r,lo,hi=None):
  if cap is not None:hi=cap if hi is None else min(hi,cap)
  if hi is not None and hi<lo:return {}
  z=defaultdict(F); k0=max(lo,V[r],1)
  if hi is not None:k0=min(k0,hi+1)
  for k in range(lo,k0): z[pow(r,k,M)]+=weight(r,k)
  if hi is not None:
   for k in range(k0,hi+1):z[pow(r,k,M)]+=weight(r,k)
  else:
   x=pow(r,k0,M); y=x*r%M; period=1
   while y!=x:
    y=y*r%M;period+=1;need(period<=M)
   den=1-F(1,r**period)
   for k in range(k0,k0+period):z[pow(r,k,M)]+=weight(r,k)/den
  return {r:(fl(T*w),ce(T*w)) for r,w in z.items()}
 odd={1:(T,T)}
 for r in pr:
  if r>=11:odd=conv(odd,local(r,1 if r==q else 0))
 # Each of the 3 support cases is disjoint. No signed interval subtraction.
 if V[5] or V[7]:o57=scale(conv(local(5,0),local(7,0)),D)
 else:o57=add(conv(local(5,0,0),local(7,0,0)),scale(conv(local(5,1),local(7,0)),D),scale(conv(local(5,0,0),local(7,1)),D))
 allodd=conv(odd,o57)
 even={1:{},2:{}}
 for a,hi in ((0,0),(1,1),(2,2),(3,3),(4,None)):
  for b,bhi in ((0,0),(1,1),(2,None)):
   z=scale(conv(local(2,a,hi),local(3,b,bhi)),RHO[min(max(a,V[2]),4),min(max(b,V[3]),2)])
   for i in branches(a,b):even[i]=add(even[i],z)
 byres=defaultdict(list)
 for y,(lo,hi) in allodd.items():byres[y%t].append((y,lo,hi))
 sumlo=sumhi=0
 for i,E in even.items():
  for x,(lo,hi) in E.items():
   if gcd(i*x,t)!=1:continue
   yy=(-pow(i*x,-1,t))%t
   ll=hh=0
   for y,l,h in byres[yy]:
    if gcd(i*x*y+1,wheel)==1:ll+=l;hh+=h
   sumlo+=lo*ll;sumhi+=hi*hh
 totlo=F(sumlo,T*T);tothi=F(sumhi,T*T)
 def shapes(j,e,ks):
  if j==len(prior):
   v=1
   while e<=U and (cap is None or v<=cap):yield e,ks+(v,);e*=q;v+=1
   return
  r=prior[j];v=0
  while e<=U and (cap is None or v<=cap):yield from shapes(j+1,e,ks+(v,));e*=r;v+=1
 finite=F(0);count=0
 for e,ks in shapes(0,q,()):
  for i in branches(*ks[:2]):
   if (i*e+1)%t or gcd(i*e+1,wheel)!=1:continue
   z=RHO[min(max(ks[0],V[2]),4),min(max(ks[1],V[3]),2)]
   for r,k in zip(pr,ks):z*=weight(r,k)
   if V[5] or V[7] or ks[2] or ks[3]:z*=D
   finite+=z;count+=1
 low=max(F(0),totlo-finite);high=tothi-finite
 need(0<=low<=high,'invalid tail interval')
 if cap is not None:need(low==0,'finite cap equality violated')
 A=F(3*q,20);n=max(fl(A)+1,fl(2*A)); C=(n-A)/(q*F(17,20)*(n*(n-1)//2))
 gainlo=S*C*q*q*low;gainhi=S*C*q*q*high
 return dict(q=q,p=p,f=f,ell=ell,ell2=ell2,wheel=wheel,U=U,count=count,tail_low=str(low),tail_high=str(high),charge_floor=fl(gainlo),charge_ceil=ce(gainhi),interval_scaled_width=str(gainhi-gainlo))
if __name__=='__main__':
 q,p,f,ell=map(int,sys.argv[1:5]);ell2=int(sys.argv[5]) if len(sys.argv)>5 else 1;wheel=int(sys.argv[6]) if len(sys.argv)>6 else 385;cap=int(sys.argv[7]) if len(sys.argv)>7 else None
 print(json.dumps(solve(q,p,f,ell,ell2,wheel,cap=cap),indent=2))
