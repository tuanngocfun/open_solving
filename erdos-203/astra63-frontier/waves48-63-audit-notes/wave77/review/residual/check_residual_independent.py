#!/usr/bin/env python3
"""Independent binomial/poly quotient determinant path, preserving numerator content."""
import importlib.util,sys,json
from pathlib import Path
from math import comb,gcd,lcm,prod
from itertools import combinations
from functools import lru_cache
from sympy import QQ, ZZ
from sympy.polys.densearith import dup_add,dup_neg,dup_mul,dup_rem
from sympy.polys.euclidtools import dup_resultant
base=Path(sys.argv[1]); p=base/'wave65/review/derived-h3/certify_beta11_h3_all_minors.py'
spec=importlib.util.spec_from_file_location("w65",p); w=importlib.util.module_from_spec(spec);spec.loader.exec_module(w)
rows=[]
def need(c,m):
 if not c:raise ArithmeticError(m)
for idx,(shape,f,exp) in enumerate(w.enumerate_h3_outside_k0(),1):
 a,b,c,d=shape; fz=list(map(int,f.all_coeffs())); fp=list(map(QQ,fz))
 def reduce(p): return tuple(dup_rem(list(p),fp,QQ))
 def add(p,q): return tuple(dup_add(list(p),list(q),QQ))
 def neg(p):return tuple(dup_neg(list(p),QQ))
 def mul(p,q):return reduce(dup_mul(list(p),list(q),QQ))
 @lru_cache(None)
 def k(u,v,s,t):
  if min(u,v,s,t)<0 or u+v!=s+t:return ()
  cs=[QQ(comb(s,v-i)*comb(t,i)) if 0<=v-i<=s else QQ.zero for i in range(t,-1,-1)]
  while cs and not cs[0]:cs.pop(0)
  return reduce(cs)
 def matrix(ww):
  out=[]
  for t in range(ww+1):
   x=a-1-ww+t;y=b-1-t
   out.append((k(x+ww,y,c,d),k(x,y+ww,c,d),k(x,y,c-ww,d),k(x,y,c,d-ww)))
  return tuple(out)
 def det_factory(mat):
  @lru_cache(None)
  def det(rr,cc):
   if len(rr)==0:return (QQ.one,)
   out=()
   for j,i in enumerate(cc):
    p=mat[rr[0]][i]
    if p:
     y=mul(p,det(rr[1:],cc[:j]+cc[j+1:]))
     out=add(out,y if j%2==0 else neg(y))
   return out
  return det
 M3=matrix(3);det3=det_factory(M3);v=None
 for rr in combinations(range(4),3):
  cand=tuple(neg(det3(rr,tuple(i for i in range(4) if i!=j))) if j%2 else det3(rr,tuple(i for i in range(4) if i!=j)) for j in range(4))
  if any(cand):v=cand;break
 need(v is not None,(idx,'rank3'))
 for row in M3:
  acc=()
  for x,y in zip(row,v):acc=add(acc,mul(x,y))
  need(not acc,(idx,'kernel'))
 M6=matrix(6);rhs=[]
 for t in range(7):
  x=a-7+t;y=b-1-t;z=()
  for j,l in combinations(range(4),2):
   ds=[0]*4;ds[j]=ds[l]=3
   z=add(z,mul(mul(v[j],v[l]),k(x+ds[0],y+ds[1],c-ds[2],d-ds[3])))
  for j,n in enumerate((a,b)):
   if n<6:z=add(z,mul(mul(v[j],v[j]),M6[t][j]))
  rhs.append(neg(z))
 active=[i for i,n in enumerate(shape) if n>=6];N=len(active)+1
 aug=tuple(tuple(row[j] for j in active)+(r,) for row,r in zip(M6,rhs));det6=det_factory(aug)
 g=0
 for rr in combinations(range(7),N):
  dd=det6(rr,tuple(range(N)))
  if not dd:continue
  den=lcm(*(int(z.denominator) for z in dd))
  zz=[int(z.numerator)*(den//int(z.denominator)) for z in dd]
  g=gcd(g,abs(int(dup_resultant(zz,fz,ZZ))))
  if g==1:break
 need(g>0,(idx,'zero all minors'))
 res=g
 for q in (2,3,5,7,11,13,17,19):
  while res%q==0:res//=q
 # Cross-intersect with genuine K0/f resultant to avoid factoring irrelevant primes.
 # Construct ordinary integer K0 coefficient poly independent of quotient k().
 v0=b-1
 kz=[comb(c,v0-j)*comb(d,j) if 0<=v0-j<=c else 0 for j in range(d,-1,-1)]
 while kz and not kz[0]:kz.pop(0)
 k0f=abs(int(dup_resultant(kz,fz,ZZ)));need(k0f>0,(idx,'K0/f QQ common root'))
 r=gcd(res,k0f)
 row={'row':idx,'shape':list(shape),'lc':abs(fz[0]),'residual':str(res),'residual_bits':res.bit_length(),'k0f_resultant':str(k0f),'intersection':str(r),'intersection_bits':r.bit_length()}
 rows.append(row);print(json.dumps(row),flush=True)
 need(len(rows)==idx,'row monotone')
need(len(rows)==48 and sum(int(z['residual'])>1 for z in rows)==45,'count')
print('PASS 48 independent quotient rows and 45 residuals',flush=True)
