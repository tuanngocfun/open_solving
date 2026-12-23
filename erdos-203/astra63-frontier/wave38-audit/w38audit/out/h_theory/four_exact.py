#!/usr/bin/env python3
"""Exact four-direction cover decision for prime q with largest two directions normalized to X,Y.
No solver dependencies: affine/translation quotient + bipartite rectangle cover enumeration.
"""
from itertools import combinations,product
from math import comb
from pathlib import Path
import json,time

def transforms(q,k,affine):
 vals=range(q)
 seen=set()
 for v in combinations(vals,k):
  if v in seen:continue
  yield v
  for a in (range(1,q) if affine else (1,)):
   for b in vals:
    seen.add(tuple(sorted((a*x+b)%q for x in v)))

def cover4(q,a,b,c,d,m):
 # A,B are points missed by selected a,b axis-parallel lines.
 # Any cover can be augmented to a,b distinct axis offsets.
 # Under independent x,y translations and global nonzero scalar, slopes preserved.
 rects=leaf=0
 for A in transforms(q,q-a,True):
  for B in transforms(q,q-b,False):
   rects+=1
   edges={}
   for x,y in product(A,B):
    u=(x+y)%q;v=(x+m*y)%q
    edges[u]=edges.get(u,0)|(1<<v)
   vals=list(edges)
   for omitted in combinations(vals,max(0,len(vals)-c)):
    leaf+=1
    mask=0
    for u in omitted: mask|=edges[u]
    if mask.bit_count()<=d:
     return True,dict(A=A,B=B,C=sorted(set(range(q))-set(omitted)),D=[u for u in range(q) if mask>>u&1]),rects,leaf
 return False,None,rects,leaf
def central(q,a,b,c,d,m):
 # H=X^a Y^b (X+Y)^c (X+mY)^d.
 n=a+b+c+d;cs=[]
 for i in range(max(0,n-q+1),q):
  cc=sum(comb(c,j)*comb(d,i-a-j)*pow(m,d-(i-a-j),q)
      for j in range(c+1) if 0<=i-a-j<=d)%q
  cs.append(cc)
 return cs

def main():
 q=11; checked=0
 for n in range(q,2*q-1):
  for a in range(1,q):
   for b in range(1,a+1):
    for c in range(1,b+1):
     d=n-a-b-c
     if not 1<=d<=c:continue
     for m in range(2,q):
      if any(central(q,a,b,c,d,m)):continue
      ok,w,rects,leaf=cover4(q,a,b,c,d,m)
      checked+=1
      if ok:
       A=set(w["A"]);B=set(w["B"])
       # Replace complementary *all* nonomitted values by observed values only
       C={(x+y)%q for x,y in product(A,B)}&set(w["C"])
       D=set(w["D"])
       if len(C)>c or len(D)>d or not all((x+y)%q in C or (x+m*y)%q in D for x,y in product(A,B)):
        raise ValueError("invalid witness")
       w['C']=sorted(C)
      print(json.dumps(dict(q=q,n=n,counts=[a,b,c,d],m=m,cover=ok,witness=w,rectangles=rects,leaves=leaf)),flush=True)
      if not ok:
       print('COUNTEREXAMPLE',checked,flush=True);return
 print('ALL POSITIVE',checked,flush=True)
if __name__=='__main__':main()
