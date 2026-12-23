#!/usr/bin/env python3
"""Independent fixed-period pure-cover audit: trial division + modular-power kernels + Kruskal."""
from math import gcd,isqrt,lcm
from fractions import Fraction as F
from itertools import product, combinations
from pathlib import Path
import json

def require(c,m):
 if not c: raise ValueError(m)
def prime(n):
 return n>=2 and all(n%d for d in range(2,isqrt(n)+1))
def pdiv(n):
 return [d for d in range(2,n+1) if n%d==0 and prime(d)] if n<200 else pd(n)
def pd(n):
 f=[]; d=2
 while d*d<=n:
  if n%d==0:
   f.append(d)
   while n%d==0:n//=d
  d+=1
 if n>1:f.append(n)
 return f
def checked_pool(path):
 d=json.loads(path.read_text()); L=d['L']; rows=d['rows']
 pool={}
 G=gcd((1<<L)-1,pow(3,L)-1); rem=G
 for row in rows:
  p,e=row['p'],row['e']
  require(p>3 and prime(p) and p not in pool, ('prime',p))
  require(e>0 and L%e==0 and (p-1)%e==0 and pow(2,e,p)==pow(3,e,p)==1,('order',p,e))
  require(all(pow(2,e//r,p)!=1 or pow(3,e//r,p)!=1 for r in pd(e)),('minimal',p,e))
  require(rem%p==0,('G support',p))
  while rem%p==0:rem//=p
  pool[p]=e
 require(rem==1,'missing factor')
 return L,pool
def kernel(p,e,r):
 a,b=pow(2,e//r,p),pow(3,e//r,p)
 ker={(u,v) for u,v in product(range(r),repeat=2) if pow(a,u,p)*pow(b,v,p)%p==1}
 require(len(ker)==r,('bad kernel',p,e,r))
 return ker
def pair_edges(pool):
 ks={p:{r:kernel(p,e,r) for r in pd(e)} for p,e in pool.items()}
 return [(F(1,pool[p]*pool[t]),p,t) for p,t in combinations(pool,2)
         if all(ks[p][r]&ks[t][r]=={(0,0)} for r in ks[p].keys()&ks[t].keys())]
def max_union(core,pool):
 M=lcm(*(pool[p] for p in core))
 masks=[]
 for p in core:
  by={}
  for k,j in product(range(M),repeat=2):
   a=pow(2,k,p)*pow(3,j,p)%p
   by[a]=by.get(a,0)|(1<<(M*k+j))
  require(len(by)==pool[p],('fibres',p))
  require(all(x.bit_count()==M*M//pool[p] for x in by.values()),('size',p))
  masks.append(by)
 best=0
 # First row target set to identity by global torus translation (onto).
 for h in product(*[list(m.values()) for m in masks[1:]]):
  u=masks[0][1]
  for v in h:u|=v
  best=max(best,u.bit_count())
 return F(best,M*M),best,M
def forest(pool,es,core):
 par={p:p for p in pool}
 def root(p):
  while par[p]!=p:p=par[p]
  return p
 if core:
  lead=core[0]
  for p in core[1:]:par[p]=lead
 loss=F(0); edges=[]
 for w,p,t in sorted(es,reverse=True):
  a,b=root(p),root(t)
  if a!=b:par[a]=b;loss+=w;edges.append([p,t,str(w)])
 return loss,edges
def main():
 base=Path(__file__).resolve().parent.parent
 expected={1081080:F(359657,4989600),166320:F(13837,249480),277200:F(103,2475),360360:F(20417,216216),480480:F(885851,7207200),540540:F(4107973,32432400),600600:F(3233761,18018000),720720:F(2063,196560),864864:F(6854359,38054016),960960:F(769441,6406400)}
 records=[]
 for path in sorted(base.glob('pool_*.json')):
  L,pool=checked_pool(path)
  core=[5,7,13,19] if 19 in pool else [5,7,13]
  U,n,M=max_union(core,pool)
  require((U,M)==(F(103,216),36) if 19 in core else (U,M)==(F(31,72),12),'core maxima')
  require(pool[23]==11 and gcd(M,11)==1,'CRT independence')
  U=U+(1-U)/11
  core+=[23]
  edges=pair_edges(pool)
  loss,chosen=forest(pool,edges,core)
  rest=sum((F(1,e) for p,e in pool.items() if p not in core),F(0))
  deficit=1-U-rest+loss
  require(deficit==expected[L] and deficit>0,('deficit',L,deficit,expected[L]))
  rec=dict(L=L,n=len(pool),largest_p=max(pool),core_max=str(U),pair_edges=len(edges),forest_edges=len(chosen),deficit=str(deficit),upper=str(1-deficit))
  records.append(rec);print(json.dumps(rec),flush=True)
 require(len(records)==10,'ten periods')
if __name__=='__main__':main()
