#!/usr/bin/env python3
from fractions import Fraction
import sys,json
from pathlib import Path
o=json.loads(Path(sys.argv[1]).read_text())
qs=set()
for l in Path(sys.argv[2]).read_text().splitlines():
 if not l[0].isdigit():continue
 q,w,n,g,tag,c=l.split()
 if q in qs or w!='512' or tag!='cap' or int(n)!=o['w512_gp_prime_bounds'][q] or Fraction(g)!=Fraction(o['w512_gp_prime_margins'][q]) or int(c)!=o['w512_stats'][q]['total_cap_512']:
  raise ValueError(l)
 qs.add(q); print(q,n,'margin/cap exact match')
if qs!={'5','7','11','13','17','19'}:raise ValueError(qs)
print('PASS 6/6 independent exact matches')
