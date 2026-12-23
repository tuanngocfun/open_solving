#!/usr/bin/env python3
"""Pair-surjective Hunter inequality and CRT-independent anchor debit, all-index finite pools."""
from pathlib import Path
from itertools import combinations
from math import gcd
from fractions import Fraction as F
import json
P=Path(__file__).resolve().parent
def check(c,msg):
 if not c:raise ValueError(msg)
def factors(n):
 ds=[];p=2
 while p*p<=n:
  if n%p==0:
   ds.append(p)
   while n%p==0:n//=p
  p+=1
 if n>1:ds.append(n)
 return ds
def normal(p,e,q):
 a,b=pow(2,e//q,p),pow(3,e//q,p)
 check(a!=1 or b!=1,'minimal order')
 if a==1:return (0,1)
 t=1
 for k in range(q):
  if t==b:return (1,k)
  t=t*a%p
 raise ValueError('log')
def graph(pool):
 gs={p:{q:normal(p,e,q) for q in factors(e)} for p,e in pool.items()}
 def w(p,r):
  for q in gs[p].keys() & gs[r].keys():
   a,b=gs[p][q];c,d=gs[r][q]
   if (a*d-b*c)%q==0:return F(0)
  return F(1,pool[p]*pool[r])
 return w
def hunter(allps,w):
 # Prim independent of edge order
 done={min(allps)};loss=F(0);edges=[]
 while len(done)<len(allps):
  z,p,r=max((w(p,r),p,r) for p in done for r in allps-done)
  done.add(r);loss+=z;edges.append([p,r,str(z)])
 return loss,edges
def main():
 for f in sorted(P.glob('pool_*.json')):
  d=json.loads(f.read_text());L=d['L'];pool={r['p']:r['e'] for r in d['rows']};ps=set(pool);w=graph(pool)
  tot=sum((F(1,e) for e in pool.values()),F(0))
  loss,edges=hunter(ps,w);core={5,7,13,19,23} if 19 in ps else {5,7,13,23};coreloss=F(145,1188) if 19 in core else F(43,396)
  # Extend exact initial union by a tree attaching each added row to a previous row.
  done=core.copy();extloss=coreloss;ext=[]
  while len(done)<len(ps):
   z,p,r=max((w(p,r),p,r) for p in done for r in ps-done)
   done.add(r);extloss+=z;ext.append([p,r,str(z)])
  print(json.dumps(dict(L=L,total=str(tot),hunter_loss=str(loss),hunter_upper=str(tot-loss),hunter_edges=edges,extended_loss=str(extloss),extended_upper=str(tot-extloss),extended_edges=ext,excluded=tot-extloss<1)),flush=True)
if __name__=='__main__':main()
