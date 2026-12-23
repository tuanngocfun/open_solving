"""Candidate census, exact joint-rank independence and maximum-weight forest lower overlap."""
import math,json,importlib.util,time
from fractions import Fraction as F
from pathlib import Path
import sympy as sp
W=Path(__file__).resolve().parents[2]/'Erdos203_Wave37_MegaSwarm_and_Councils/verify_w37_mandatory_overlap_and_jamison_counterexample.py'
s=importlib.util.spec_from_file_location('w37',W); w=importlib.util.module_from_spec(s);s.loader.exec_module(w)
def need(b,m):
 if not b: raise ValueError(m)
def grad(p,e):
 g=int(pow(int(sp.primitive_root(p)),(p-1)//e,p))
 m=math.isqrt(e)+1;baby={};v=1
 for k in range(m):
  baby.setdefault(v,k);v=v*g%p
 gm=pow(g,-m,p)
 def log(x):
  for i in range(m):
   if x in baby:
    k=(i*m+baby[x])%e
    return k
   x=x*gm%p
  raise ValueError('log')
 a,b=log(2),log(3)
 need(math.gcd(math.gcd(a,b),e)==1 and pow(g,a,p)==2 and pow(g,b,p)==3,'gradient')
 return a,b
def isind(r,s):
 e,p,a,b=r;f,q,c,d=s
 return math.gcd(a*d-b*c,math.gcd(e,f))==1
def hunter(rows):
 n=len(rows); pa=list(range(n)); edges=[]
 def rt(i):
  while pa[i]!=i: i=pa[i]
  return i
 for i,r in enumerate(rows):
  for j in range(i):
   s=rows[j]
   if isind(r,s):edges.append((F(1,r[0]*s[0]),i,j))
 loss=F(0); out=[]
 for v,i,j in sorted(edges,reverse=True):
  a,b=rt(i),rt(j)
  if a!=b:pa[a]=b;loss+=v;out.append((rows[i][1],rows[j][1],str(v)))
 return loss,out
def main():
 for L in [360360,1081080,166320,277200,720720]:
  G,ps=w.factor_G(L); rows=[]
  prod=1; rem=G
  for p in ps:
   need(p<2**64 and w.is_prime(p),'primality outside proven MR radius')
   while rem%p==0:rem//=p;prod*=p
   e=w.e_of_p(p); need(L%e==0,'order')
   # Verify joint order minimality using primes dividing e, not p-1
   need(pow(2,e,p)==pow(3,e,p)==1 and all(pow(2,e//r,p)!=1 or pow(3,e//r,p)!=1 for r in w.factor_int(e)),'order proof')
   rows.append([e,p,*grad(p,e)])
  need(rem==1 and prod==G,'complete census')
  rows.sort()
  dens=sum(F(1,r[0]) for r in rows)
  loss,edges=hunter(rows); result=dict(L=L,n=len(rows),maxp=max(ps),census=rows,raw=str(dens),hunter_loss=str(loss),deficit=str(1-dens+loss),hunter_edges=edges)
  print(json.dumps(result),flush=True)
if __name__=='__main__':main()
