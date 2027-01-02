#!/usr/bin/env python3
"""Direct small proper characteristic K0=f roots for 48 outside K0 factors."""
import sys,importlib.util,json
from pathlib import Path
from math import comb
base=Path(sys.argv[1]); p=base/'wave65/review/derived-h3/certify_beta11_h3_all_minors.py'
spec=importlib.util.spec_from_file_location('w65',p);w=importlib.util.module_from_spec(spec);spec.loader.exec_module(w)
cases=[]
for idx,(shape,f,_) in enumerate(w.enumerate_h3_outside_k0(),1):
 a,b,c,d=shape
 for q in (13,17,19,23):
  if q<=max(shape):continue
  for m in range(2,q):
   k=sum(comb(c,b-1-j)*comb(d,j)*pow(m,j,q) for j in range(d+1) if 0<=b-1-j<=c)%q
   if k==0 and int(f.eval(m))%q==0:cases.append((idx,shape,q,m))
print('small proper roots',len(cases),cases)
