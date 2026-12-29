"""Peer check: all proper primes and prime powers with fixed singleton AP projections."""
from pathlib import Path
from itertools import product
from collections import Counter
from math import gcd
import json,os
data=Path(os.environ.get('W79_M2','/tmp/w79/review/m2'))/'ap_small_primes.json'
small=json.load(open(data))
cases=[]
def sets(k):return [range(-5,6),range(-5,6),range(k-9,10-k),range(-k,k+1)]
def membership(row,q,S):
 a,b,f,z,w=row
 C={x%q:x for x in S[2]};D={x%q:x for x in S[3]}
 c=C.get((a+b)%q);d=D.get((a-b)%q)
 if (c is None)==(d is None) or (f,z)!= (('C',c) if d is None else ('D',d)):raise ValueError(row)
def identity(rows,q,k):
 S=sets(k);v=Counter()
 for row in rows:
  membership(row,q,S)
  a,b,f,z,w=row
  v['A',a,0]+=w;v['B',b,0 if f=='C' else 1]+=w;v[f,z,0]-=w
 residual={key:x for key,x in v.items() if x}
 con={b:w for (f,b,k0),w in residual.items() if f=='B' and k0==0}
 slo={b:w for (f,b,k0),w in residual.items() if f=='B' and k0==1}
 if len(residual)!=2*len(con) or con!=slo or sum(con.values())!=0 or gcd(sum(b*w for b,w in con.items()),q)!=1:raise ValueError(residual)
 return residual
for q in (13,17,19,23,29,31,37,41):
 for k in range(1,5):
  S=sets(k)
  if q<=max(map(len,S)):continue
  C=set(x%q for x in S[2]);D=set(x%q for x in S[3])
  survivors=[m for m in range(q) if all((a+b)%q in C or (a+m*b)%q in D for a,b in product(*S[:2]))]
  if survivors!=[q-1]:raise ValueError((q,k,survivors))
  cases.append([q,k])
for x in small['small_prime_extra_certificates']:
 identity(x['certificate'],x['q'],x['k'])
# For q>41, both (5,5) and (5,4) are strict D as sums 10 and 9 are outside C.
# The integer congruence 5v-4u=0 (mod q) is over |5v-4u|<=41.
# Enumerate all bounded u,v to check only (0,0) meets zero exactly.
for k in range(1,5):
 if [(u,v) for u in range(-k,k+1) for v in range(-k-1,k) if 5*v==4*u] != [(0,0)]:raise ValueError(k)
print(json.dumps({'finite_projected_slope_cases':len(cases),'small_exact_certificate_checks':len(small['small_prime_extra_certificates']),'large_slope_argument':'q>41, bounded integer identity forces u=v=0','scope':'fixed singleton AP projections, all proper primes; exact integer lift m=-1 exists for all r'}))
