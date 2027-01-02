#!/usr/bin/env python3
"""Independent resultants for K0 non-common factors and all maximal M3 minors.
This is a necessary filter for characteristic-only finite roots, not a proof
that every prime factor gives a root or that a local cover exists.
"""
from itertools import combinations, permutations
from math import gcd,comb
import sympy as s
import json
m=s.Symbol('m')
def K(u,v,c,d):
    if min(u,v,c,d)<0 or u+v!=c+d: return 0
    return sum(comb(c,v-j)*comb(d,j)*m**j for j in range(d+1) if 0<=v-j<=c)
def strip(n, small):
    n=abs(int(n))
    for p in small:
        while n and n%p==0:n//=p
    return n
records=[]
for a in range(3,12):
  b=11
  for d in range(2,(a+9)//2+1):
    c=a+9-d
    shape=(a,b,c,d)
    k0=s.Poly(K(a-1,b-1,c,d),m)
    M=s.Matrix([[K(a-1-i+3,b-1-(3-i),c,d),K(a-1-i,b-1-(3-i)+3,c,d),K(a-1-i,b-1-(3-i),c-3,d),K(a-1-i,b-1-(3-i),c,d-3)] for i in range(4)])
    act=[j for j,n in enumerate(shape) if n>=3]
    minors=[]
    for rr in combinations(range(4),len(act)):
      determinant=s.Poly(0,m)
      for perm in permutations(range(len(act))):
        term=s.Poly(1,m)
        for i,j in enumerate(perm): term*=s.Poly(M[rr[i],act[j]],m)
        inv=sum(perm[i]>perm[j] for i in range(len(act)) for j in range(i+1,len(act)))
        determinant+=(-1)**inv*term
      minors.append(determinant)
    small=list(s.primerange(2,max(shape)+1))
    for f,e in s.factor_list(k0)[1]:
      if f.degree()==1 and any(f.eval(x)==0 for x in (0,1,-1)):continue
      rs=[int(s.resultant(f,z,m)) for z in minors]
      g=0
      for r in rs:g=gcd(g,r)
      residual=strip(g,small)
      if residual!=1:
        records.append({'shape':shape,'factor':str(f.as_expr()),'resultants':rs,'gcd':str(g),'proper_residual':str(residual),'gcd_bits':g.bit_length()})
print(json.dumps(records,indent=2))
