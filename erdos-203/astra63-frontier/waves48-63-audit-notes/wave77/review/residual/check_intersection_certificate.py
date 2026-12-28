#!/usr/bin/env python3
"""Fail-closed arithmetic/LC/common-root scope check of independent quotient results."""
import importlib.util,sys,json,math
from pathlib import Path
from math import comb
base=Path(sys.argv[1])
p=base/'wave65/review/derived-h3/certify_beta11_h3_all_minors.py'
spec=importlib.util.spec_from_file_location('w65',p);w=importlib.util.module_from_spec(spec);spec.loader.exec_module(w)
def need(c,m):
 if not c:raise ValueError(m)
rows=[json.loads(s) for s in Path(sys.argv[2]).read_text().splitlines() if s.startswith('{')]
branches=json.loads(Path(sys.argv[3]).read_text())
cases=w.enumerate_h3_outside_k0()
need(len(cases)==len(rows)==48,'scope rows')
need(len(branches['branches'])==20 and branches['branches_eliminated']==20,'finite branches')
coverkeys={tuple(z['shape'])+(z['q'],z['m'],z['branch']) for z in branches['branches']}
small=[];q23=[];lcs=set()
for i,((t,f,_),r) in enumerate(zip(cases,rows),1):
 need(r['row']==i and tuple(r['shape'])==t and r['lc']==abs(int(f.LC())),'row/shape/factor LC')
 l=r['lc'];lc=l
 for q in (2,3,5,7,11,13,17,19):
  if lc%q==0:lcs.add(q)
  while lc%q==0:lc//=q
 need(lc==1,'large LC prime outside denominator scope')
 need(math.gcd(*(abs(int(x)) for x in f.all_coeffs()))==1,'factor content')
 x=int(r['residual']); y=int(r['k0f_resultant']); z=int(r['intersection'])
 need(math.gcd(x,y)==z and y>0 and x>0 and z==(529 if i==46 else 1),'unexpected intersection')
 need(all(x%q for q in (2,3,5,7,11,13,17,19)),'stripped support')
 a,b,c,d=t
 for q in (13,17,19,23):
  if q<=max(t):continue
  for m in range(2,q):
   k0=sum(comb(c,b-1-j)*comb(d,j)*pow(m,j,q) for j in range(d+1) if 0<=b-1-j<=c)%q
   if k0 or int(f.eval(m))%q:continue
   if q==23:
    q23.append((i,*t,q,m));need(z%23!=0,'q23 simultaneous root at candidate row')
   else:
    small.append((i,*t,q,m))
    for b3 in ('v3=0','v3!=0'):need(t+(q,m,b3) in coverkeys,'small root missing finite branch')
need(len(small)==7 and len(q23)==2,'unexpected root scope')
print('LC primes',sorted(lcs),'all within <=19; primitive f content 48/48')
print('48/48 exact intersections: 47 units, row46=23^2')
print('small proper q<=19 common roots',small,'all 7 covered by 20-branch replay')
print('q23 common roots',q23,'both noncandidate rows; row46 none')
print('PASS scoped v2=0,v3!=0 all proper q specializing one of 48 outside-K0 factors')
