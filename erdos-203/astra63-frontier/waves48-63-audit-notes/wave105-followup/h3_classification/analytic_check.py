#!/usr/bin/env python3
"""Exact finite checks of analytic lower bound, leading moment condition,
and explicit two extremal families (not proof by sampling)."""
import json
from itertools import combinations
from math import comb
prs=[q for q in range(5,300) if all(q%d for d in range(2,int(q**.5)+1))]
n=0;nc=0
for q in prs:
 for m in range(2,q):
  c=(q-1)//2
  # x^2 coefficient in (x+y)^c(x+my)^c, divide by m^c
  ex=(comb(c,2)+c*c*pow(m,-1,q)+comb(c,2)*pow(m,-2,q))%q
  scaled=((3*m*m+2*m+3)*pow(8*m*m,-1,q))%q
  if ex!=scaled:raise SystemExit("leading coefficient mismatch")
  n+=1
 roots=[m for m in range(2,q) if (3*m*m+2*m+3)%q==0]
 if len(roots)!=(2 if q%8 in (1,3) else 0):raise SystemExit("quadratic-residue mismatch")
 m=3*pow(2,-1,q)%q
 A={0,m,2*m%q};B=set(range(2,q));C={2};D=set(range(q))-{m,2*m%q}
 if (len(A),len(B),len(C),len(D))!=(3,q-2,1,q-2) or not all((x+y)%q in C or (x+m*y)%q in D for x in A for y in B):raise SystemExit("extreme 1 fails")
 m2=pow(m,-1,q);A2={x*pow(m,-1,q)%q for x in A};C2={x*pow(m,-1,q)%q for x in D};D2={x*pow(m,-1,q)%q for x in C}
 if not all((x+y)%q in C2 or (x+m2*y)%q in D2 for x in A2 for y in B):raise SystemExit("extreme 2 fails")
 nc+=2
print(json.dumps({"prime_count":len(prs),"q_max":prs[-1],"coefficient_checks":n,"explicit_extreme_covers":nc,"status":"PASS"}))
