#!/usr/bin/env python3
"""Intersect candidate H3 factor support with necessary K0=0 before factoring large residuals."""
import sys,importlib.util
from pathlib import Path
from math import gcd,prod,isqrt
import sympy as sp
base=Path(sys.argv[1])
p=base/'wave65/review/derived-h3/certify_beta11_h3_all_minors.py'
spec=importlib.util.spec_from_file_location('w65',p); w=importlib.util.module_from_spec(spec);spec.loader.exec_module(w)
def need(c,msg):
 if not c:raise ArithmeticError(msg)
for idx,(shape,f,_) in enumerate(w.enumerate_h3_outside_k0(),1):
 a,b,c,d=shape;m=w.M_SYM
 k=w.dict_to_poly_z(w.k_dict(a-1,b-1,c,d))
 r=abs(int(sp.resultant(k,f,m)))
 need(r>0,'common QQ root outside K0')
 rem=r;sm={}
 for q in sp.primerange(2,102):
  n=0
  while rem%q==0:rem//=q;n+=1
  if n:sm[q]=n
 print(idx,shape,'Res bits',r.bit_length(),'resid bits',rem.bit_length(),'rem',rem,flush=True)
