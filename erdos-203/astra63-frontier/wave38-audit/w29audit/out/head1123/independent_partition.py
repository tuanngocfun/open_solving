#!/usr/bin/env python3
"""Independent finite exact q=13 verification of pooled 5/7 support correction; deliberately small census."""
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
import json
from math import gcd,isqrt,prod
import sys
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path.cwd()
rfile=root/'w28audit/deliver/prior_w21/w17audit/deliver/rho_table.json'
rho={(x['A'],x['B']):F(x['rho_exact']) for x in json.loads(rfile.read_text())['buckets'].values()}
D=F(20,17); S=10**24; q=13; wheel=385; cutoff=10000; Am=10; Bm=7
P=(2,3,5,7,11,13)
def valuations(e):
 v=[]
 for p in P:
  k=0
  while e%p==0:
   k+=1;e//=p
  v.append(k)
 return tuple(v) if e==1 else None
def allowed(a,b):
 return ([1] if a>=1 and not(a>=3 and b>=1) else [])+([2] if (a>=2 and b>=1) or a==b==0 else [])
def prime(p):
 return p>=2 and all(p%d for d in range(2,isqrt(p)+1))
def genuine(p,e,v):
 return prime(p) and pow(2,e,p)==pow(3,e,p)==1 and all(not(pow(2,e//r,p)==pow(3,e//r,p)==1) for r,k in zip(P,v) if k)
def isC2(v): return v[2]+v[3]>0
oddset=set();bad=defaultdict(int);head=defaultdict(int)
# Brute loop instead of production smooth iterator.
for e in range(q,cutoff+1,q):
 v=valuations(e)
 if v is None:continue
 a,b,*odd=v; oddset.add(tuple(odd))
 for i in allowed(a,b):
  p=i*e+1
  if gcd(p,wheel)!=1:continue
  head[v]+=1
  if not genuine(p,e,v):bad[v]+=1
U=defaultdict(int)
for odd in oddset:
 for a in range(Am+1):
  for b in range(Bm+1):
   v=(a,b)+odd;e=prod(r**k for r,k in zip(P,v))
   U[v]=sum(gcd(i*e+1,wheel)==1 for i in allowed(a,b))
U={v:n for v,n in U.items() if n}
if any(U.get(v,0)<n for v,n in bad.items()):raise RuntimeError('not subset')
# Direct kernel sum by two row types. All e and f counted as ordered rows,
# including multiple branches with same e.  q is not gcd-weighted.
def K(v,w):
 a,b,c,d,k,j=map(max,v,w)
 return F(rho[min(a,4),min(b,2)],2**a*3**b*5**c*7**d*11**k*13**(v[5]+w[5]))*D**(int(c+d>0)+int(k>0))
# Direct union over known bad row counts.
direct=sum(d*(2*n-bad.get(w,0))*K(v,w) for v,d in bad.items() for w,n in U.items())
# Independently decompose into case categories and coefficient-prefix method.
H=[{},{}]; B=[defaultdict(lambda:defaultdict(F)) for _ in range(3)]; G=[defaultdict(lambda:defaultdict(F)) for _ in range(2)]
def divcoef(v,case):
 vals=[(1,F(1))]
 for r,k in zip(P[2:5],v[2:5]):
  if case==0 and r in (5,7):continue
  cap=D if r==11 else F(1)
  local=[(1,F(1))]+[(r**j,F(r,cap)-1 if j==1 else F(r**j-r**(j-1),cap)) for j in range(1,k+1)]
  vals=[(d*a,h*b) for d,h in vals for a,b in local]
 return vals
def W(v):return D**int(v[4]>0)/prod(r**k for r,k in zip(P[2:],v[2:]))
for v,n in U.items():
 x=v[:2]; w=W(v); c=isC2(v)
 for d,h in divcoef(v,0):H[0][d]=h;G[0][d][x]+=n*w*(D if c else 1)
 for d,h in divcoef(v,1):H[1][d]=h;G[1][d][x]+=n*w
for v,n in bad.items():
 x=v[:2]; w=W(v); c=isC2(v)
 if c:
  for d,h in divcoef(v,1):B[1][d][x]+=n*w
  for d,h in divcoef(v,0):B[2][d][x]+=n*w*D
 else:
  for d,h in divcoef(v,0):B[0][d][x]+=n*w
# Independent direct finite base sum, not finite prefix telescoping.
base=lambda x,y:rho[min(max(x[0],y[0]),4),min(max(x[1],y[1]),2)]/2**max(x[0],y[0])/3**max(x[1],y[1])
def conv(X,Y):return sum(v*w*base(x,y) for x,v in X.items() for y,w in Y.items())
C=[]
for case in (0,1):
 C.append(sum(H[case][d]*(2*conv(x,G[case][d])-conv(x,x)) for d,x in B[case].items())*(D if case else 1))
Cross=2*sum(H[0][d]*conv(x,B[2].get(d,{})) for d,x in B[0].items())
if direct!=C[0]+C[1]-Cross:raise RuntimeError('partition mismatch')
print(json.dumps({'q':q,'E':cutoff,'Amax':Am,'Bmax':Bm,'head_orders':len(head),'head_rows':sum(head.values()),'bad_rows':sum(bad.values()),'expanded_orders':len(U),'expanded_rows':sum(U.values()),'direct':str(direct),'pooled_case_sum':str(C[0]+C[1]-Cross),'cross':str(Cross),'PASS':True}))
