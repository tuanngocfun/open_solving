#!/usr/bin/env python3
"""Independent finite generic q11 moment: direct residue-pair convolution, no producer imports."""
from fractions import Fraction as F
from pathlib import Path
from collections import defaultdict
from math import gcd
import json
here=Path(__file__).resolve().parents[1]
rho={(x['A'],x['B']):F(x['rho_exact']) for x in json.loads((here/'prior_w21/w17audit/deliver/rho_table.json').read_text())['buckets'].values()}
M=35; q=11;D=F(20,17);S=10**24
# finite rectangles for each odd exponent and stage exponent; no prime determination
Amax=16;Bmax=12;Cmax=7;Kmax=6;Vmax=6
def branches(a,b):
 return ([1] if a>=1 and not(a>=3 and b>=1) else [])+([2] if ((a>=2 and b>=1)or a==b==0) else [])
base=defaultdict(F)
for a in range(Amax+1):
 for b in range(Bmax+1):
  ib=branches(a,b)
  if not ib:continue
  e=pow(2,a,M)*pow(3,b,M)%M
  for c in range(Amax+1):
   for k in range(Bmax+1):
    jb=branches(c,k)
    if not jb:continue
    j=pow(2,c,M)*pow(3,k,M)%M
    A,B=max(a,c),max(b,k)
    w=rho[min(A,4),min(B,2)]/F(2**A*3**B)
    for i in ib:
     for k0 in jb:base[i*e%M,k0*j%M]+=w
o57=defaultdict(F)
for a in range(Cmax+1):
 for b in range(Kmax+1):
  e=pow(5,a,M)*pow(7,b,M)%M
  for c in range(Cmax+1):
   for k in range(Kmax+1):
    j=pow(5,c,M)*pow(7,k,M)%M
    w=(D if a or b or c or k else F(1))/F(5**max(a,c)*7**max(b,k))
    o57[e,j]+=w
oq=defaultdict(F)
for a in range(1,Vmax+1):
 for b in range(1,Vmax+1):
  oq[pow(q,a,M),pow(q,b,M)]+=F(1,q**(a+b))
oo=defaultdict(F)
for (i,j),x in o57.items():
 for (u,v),y in oq.items():oo[i*u%M,j*v%M]+=x*y
ans=F(0)
for (i,j),x in base.items():
 for (u,v),y in oo.items():
  if gcd(i*u+1,M)==gcd(j*v+1,M)==1:ans+=x*y
print('independent finite rectangular generic M2 floor_S',int(ans*S))
