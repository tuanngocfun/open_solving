#!/usr/bin/env python3
"""Recompute capped base pair sums without importing archived generator."""
from fractions import Fraction as F
from pathlib import Path
import json
root=Path(__file__).resolve().parents[4]
path=root/'w28audit/deliver/prior_w21/w17audit/deliver/rho_table.json'
rho={ (v['A'],v['B']):F(v['rho_exact']) for v in json.loads(path.read_text())['buckets'].values()}
def W(r,K,a,b):
    if a==K and b==K:return F(r*(r+1),r**K*(r-1)**2)
    if a==K or b==K:return F(r,r**K*(r-1))
    return F(1,r**max(a,b))
def branches(a,c):
    return int(a>=1 and not(a>=3 and c>=1))+int((a>=2 and c>=1)or(a==c==0))
a0=F(0);a1=F(0)
for a in range(5):
 for b in range(5):
  for c in range(3):
   for d in range(3):
    w=W(2,4,a,b)*W(3,2,c,d)*branches(a,c)*branches(b,d)
    a0+=w;a1+=w*rho[max(a,b),max(c,d)]
if a0!=F(63,4) or a1!=F(11770945995591419762,420616723037386655): raise RuntimeError('base cap mismatch')
print('base_raw',a0,'base_rho',a1)
