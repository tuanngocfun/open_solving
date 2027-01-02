"""Extract exact integer contradiction to a nonzero slope digit in singleton AP lifts.

For q>=19 none of integer x+y or x-y can wrap into a different admissible
set membership, since 10+max(radius)<q. A strict C/D equation is mandatory.
Rows: alpha_a+beta_b-gamma_(a+b)=0; alpha_a-beta_b-delta_(a-b)=-t*b.
Find an integer linear combination with zero LHS and RHS equal +/-t.
"""
from itertools import product
from fractions import Fraction
from math import lcm,gcd
from functools import reduce
import json
def get(k):
 A=B=tuple(range(-5,6));C=tuple(range(-(9-k),10-k));D=tuple(range(-k,k+1))
 cols={(j,z):i for i,(j,z) in enumerate((j,z) for j,S in enumerate((A,B,C,D)) for z in S)}
 n=len(cols); rows=[];labels=[]
 for a,b in product(A,B):
  c=a+b;d=a-b
  if c in C and d in D:continue
  row=[0]*(n+1);row[cols[(0,a)]]=1
  if c in C:
   row[cols[(1,b)]]=1;row[cols[(2,c)]]=-1;family='C'
  elif d in D:
   row[cols[(1,b)]]=-1;row[cols[(3,d)]]=-1;row[-1]=-b;family='D'
  else:raise ValueError('invalid cover')
  rows.append(row);labels.append((a,b,family))
 N=len(rows)
 mat=[[Fraction(x) for x in row]+[Fraction(int(i==j)) for j in range(N)] for i,row in enumerate(rows)]
 r=0
 for j in range(n):
  p=next((i for i in range(r,N) if mat[i][j]),None)
  if p is None:continue
  mat[p],mat[r]=mat[r],mat[p];v=mat[r][j];mat[r]=[x*(v**-1) for x in mat[r]]
  for i in range(r+1,N):
   a=mat[i][j]
   if a:mat[i]=[x-a*y for x,y in zip(mat[i],mat[r])]
  r+=1
 candidates=[]
 for row in mat:
  if any(row[:n]) or not row[n]:continue
  L=lcm(*(x.denominator for x in row[n+1:]))
  v=[int(x*L) for x in row[n+1:]]
  g=reduce(gcd,v);v=[x//g for x in v]
  ans=[sum(x*y[i] for x,y in zip(v,rows)) for i in range(n+1)]
  if any(ans[:n]) or not ans[-1]:raise ValueError('invalid certificate')
  candidates.append((abs(ans[-1]),sum(x!=0 for x in v),ans[-1],[(a,b,f,x) for (a,b,f),x in zip(labels,v) if x]))
 candidates.sort()
 if not candidates:raise ValueError('no contradiction')
 _,_,rhs,cert=candidates[0]
 return {'k':k,'rhs_multiplier':rhs,'certificate':cert,'rank':r}
out=[get(k) for k in range(1,5)]
print(json.dumps(out,sort_keys=True))
