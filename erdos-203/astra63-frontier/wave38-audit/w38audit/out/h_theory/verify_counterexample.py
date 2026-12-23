#!/usr/bin/env python3
"""Standalone, independent exact counterexample to completeness of top homogeneous criterion.
Uses translation only; no affine quotient, no imports from the discovery code.
"""
from itertools import combinations
from math import comb

def require(b,msg):
 if not b:raise RuntimeError(msg)
q=11
# H=X^7 Y^5 (X+Y)^5 (X+8Y)^3
coef=sum(comb(5,j)*comb(3,3-j)*8**j for j in range(4))
require(coef%q==0,'central coefficient')
print('Central coefficient exact integer',coef,'residue',coef%q)
# Direct translation orbits, choose smallest sorted tuple in each orbit.
def representatives(size):
 result=[]
 for C in combinations(range(q),size):
  if C==min(tuple(sorted((c+t)%q for c in C)) for t in range(q)):
   result.append(C)
 require(len(result)*q==comb(q,size),'orbit bijection')
 return result
As=representatives(4); Bs=representatives(6)
# Enumerate 5 actual left-direction offsets from F11; compute required
# right-direction offsets directly on uncovered points without combining edge masks.
checks=0
allC=list(combinations(range(q),5))
for A in As:
 for B in Bs:
  land=[(x+y)%q for x in A for y in B]
  rand=[(x+8*y)%q for x in A for y in B]
  for C in allC:
   Cs=set(C);required={v for u,v in zip(land,rand) if u not in Cs}
   checks+=1
   require(len(required)>3,('unexpected covering offsets',A,B,C,required))
print('PASS',len(As), 'A orbits',len(Bs),'B orbits',len(As)*len(Bs),'rectangles',checks,'direct choices. Every choice needs >=4 right lines.')
