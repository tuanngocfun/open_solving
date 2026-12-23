#!/usr/bin/env python3
"""Exact cutoff-free single-trial-prime bad-tail cross deduction.
Only pairs touching a specified genuine head partner are included.
Reuses inherited rho table but otherwise independent residue convolution.
"""
from fractions import Fraction as F
from collections import defaultdict
from pathlib import Path
from math import gcd,lcm,isqrt
import sys,json
D=F(20,17); S=10**24
q=int(sys.argv[1]) if len(sys.argv)>1 else 29
p_head=int(sys.argv[2]) if len(sys.argv)>2 else 59
f=int(sys.argv[3]) if len(sys.argv)>3 else 58
ell=int(sys.argv[4]) if len(sys.argv)>4 else 13
U=int(sys.argv[5]) if len(sys.argv)>5 else 400_000_000
CAP=int(sys.argv[6]) if len(sys.argv)>6 and sys.argv[6]!="none" else None
W=int(sys.argv[7]) if len(sys.argv)>7 else 385
ell2=int(sys.argv[8]) if len(sys.argv)>8 else 1
M=W*ell*ell2
rho_path=Path(__file__).resolve().with_name('rho_table.json')
RHO={(x['A'],x['B']):F(x['rho_exact']) for x in json.load(open(rho_path))['buckets'].values()}
def need(c,msg='invariant'):
 if not c: raise RuntimeError(msg)
def prime(n):return n>=2 and all(n%d for d in range(2,isqrt(n)+1)) # only tiny p_head, ell, q
pr=[x for x in range(2,q+1) if prime(x)]
need(prime(q) and prime(ell) and prime(p_head) and ell not in (2,3,5,7,11,q) and U>=max(p_head,ell) and W in (5,385) and (ell2==1 or prime(ell2) and ell2 not in (2,3,5,7,11,q,ell)) and gcd(ell*ell2,W)==1)
need((p_head-1)%f==0 and (p_head-1)//f in (1,2) and pow(2,f,p_head)==pow(3,f,p_head)==1)
def val(n,r):
 v=0
 while n%r==0:n//=r;v+=1
 return v
if CAP is not None:
 need(CAP>=1);U=__import__('math').prod(pr)**CAP
V={r:val(f,r) for r in pr}; need(all(pow(2,f//r,p_head)!=1 or pow(3,f//r,p_head)!=1 for r in pr if V[r]))
need(V[q]>=1 and f==__import__('math').prod(r**v for r,v in V.items()))
def branches(a,b):
 if a>=1 and not(a>=3 and b>=1):yield 1
 if (a>=2 and b>=1) or (a==0 and b==0):yield 2
need((p_head-1)//f in tuple(branches(V[2],V[3])) and gcd(p_head,385)==1)
def weight(r,k):
 v=V[r]
 if r==q:return F(1,r**(k+v))
 return (D if 11<=r<q and max(k,v)>0 else F(1))/r**max(k,v)
def to_scaled(a):
 den=lcm(*(x.denominator for x in a.values()))
 return {k:x.numerator*(den//x.denominator) for k,x in a.items() if x},den
def local(r,lo,hi=None):
 if CAP is not None:hi=CAP if hi is None else min(hi,CAP)
 if hi is not None and lo>hi:return {},1
 z=defaultdict(F)
 # Beyond threshold the scalar mass is exactly geometric and residue periodic.
 t=max(lo,V[r],1)
 if hi is not None:t=min(t,hi+1)
 for k in range(lo,t):z[pow(r,k,M)]+=weight(r,k)
 if hi is not None:
  for k in range(t,hi+1):z[pow(r,k,M)]+=weight(r,k)
 else:
  k=t; res=pow(r,k,M); seen=res; period=1; res=res*r%M
  while res!=seen:
   period+=1; need(period<=M,'period absent'); res=res*r%M
  G=1-F(1,r**period)
  for k in range(t,t+period):z[pow(r,k,M)]+=weight(r,k)/G
 return to_scaled(z)
def conv(a,b):
 A,da=a; B,db=b; out=defaultdict(int)
 for x,v in A.items():
  for y,w in B.items():out[x*y%M]+=v*w
 return dict(out),da*db
def add(a,b,c=F(1)):
 A,da=a; B,db=b; c=c if isinstance(c,F) else F(c); bd=db*c.denominator; den=lcm(da,bd); out=defaultdict(int)
 for x,w in A.items():out[x]+=w*(den//da)
 for x,w in B.items():out[x]+=w*c.numerator*(den//bd)
 need(all(v>=0 for v in out.values()),'nonpositive intermediate')
 return {k:v for k,v in out.items() if v},den
def scale(a,c):
 A,da=a;c=F(c);return {k:v*c.numerator for k,v in A.items()},da*c.denominator
odd=({1:1},1)
for r in pr:
 if r>=11:odd=conv(odd,local(r,1 if r==q else 0))
o57=conv(local(5,0),local(7,0)); allodd=conv(odd,o57)
if V[5] or V[7]:allodd=scale(allodd,D)
else:allodd=add(scale(allodd,D),odd,1-D) # weights at 5=7=0 equal 1
# Branch and rho masks are constant within these exponent bins.
even={1:({},1),2:({},1)}
for a,amax in ((0,0),(1,1),(2,2),(3,3),(4,None)):
 for b,bmax in ((0,0),(1,1),(2,None)):
  z=scale(conv(local(2,a,amax),local(3,b,bmax)),RHO[min(max(a,V[2]),4),min(max(b,V[3]),2)])
  for i in branches(a,b):even[i]=add(even[i],z)
total=F(0)
for i,(E,de) in even.items():
 A,da=allodd
 t=ell*ell2
 byres=defaultdict(list)
 for y,w in A.items():byres[y%t].append((y,w))
 n=0
 for x,v in E.items():
  if gcd(i*x,t)!=1:continue
  yy=(-pow(i*x,-1,t))%t
  n+=v*sum(w for y,w in byres[yy] if gcd(i*x*y+1,W)==1)
 total+=F(n,de*da)
# Exact finite debit for all generic bad rows at e <= U (incl ell itself).
# Every remaining selected tail row has p>U>=ell and is therefore composite.
prior=pr[:-1]
def shapes(i,e,vs):
 if i==len(prior):
  v=1
  while e<=U and (CAP is None or v<=CAP):yield e,vs+(v,);e*=q;v+=1
  return
 r=prior[i];k=0
 while e<=U and (CAP is None or k<=CAP):yield from shapes(i+1,e,vs+(k,));e*=r;k+=1
fin=F(0);cnt=0
for e,ks in shapes(0,q,()):
 for i in branches(*ks[:2]):
  if (i*e+1)%(ell*ell2) or gcd(i*e+1,W)!=1: continue
  a,b=ks[:2]; z=RHO[min(max(a,V[2]),4),min(max(b,V[3]),2)]
  for r,k in zip(pr,ks):z*=weight(r,k)
  if V[5] or V[7] or ks[2] or ks[3]:z*=D
  fin+=z;cnt+=1
need(total>=fin,'negative tail after finite debit')
tail=total-fin
if CAP is not None:need(tail==0,'finite direct parity failure')
A=F(3*q,20); n=max(A.numerator//A.denominator+1,2*A.numerator//A.denominator)
C=(n-A)/(q*F(17,20)*(n*(n-1)//2))
gain=2*tail; charge=C*F(q*q,2)*gain
print(json.dumps({'q':q,'partner_prime':p_head,'partner_order':f,'ell':ell,'ell2':ell2,'wheel':W,'M':M,'U':U,'cap_test':CAP,'n_finite_selected':cnt,'mass_total':str(total),'finite_debit':str(fin),'tail_mass':str(tail),'ordered_mass_floor_S':gain.numerator*S//gain.denominator,'charge_floor_S':charge.numerator*S//charge.denominator},indent=2))
