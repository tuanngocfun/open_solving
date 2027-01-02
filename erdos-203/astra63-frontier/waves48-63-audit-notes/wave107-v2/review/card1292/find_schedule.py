import sys
from collections import defaultdict
from pathlib import Path
from functools import lru_cache
sys.path.insert(0,'/tmp/w107v2/repo/erdos-203/combined-screen/tools')
from verify_mod36_cardinality1200 import FIXED,factor_int,norm,pick
rows={int(p):int(e) for p,e in (s.split() for s in Path('/tmp/w107v2/input/track7_cardinality1506/data/order35000_pool.txt').read_text().splitlines())}
groups=defaultdict(list)
for p,e in sorted(rows.items(),key=lambda it:(it[1],it[0])):
 if p not in FIXED:
  for q,a in factor_int(e).items():
   if q>=5 and a==1:groups[q].append((p,norm(p,e,q)))
def count(sp,lc):
 used=set(FIXED);n=0
 for q in sorted(groups,reverse=True):
  cap=max(1,q*sp//100) if q<=100 else lc
  ds=set()
  for p,z in groups[q]:
   if p not in used and z not in ds:
    ds.add(z);used.add(p)
    if len(ds)==cap:break
  n+=bool(ds)
 return n,len(used)-len(FIXED)
print('pool',len(rows))
for sp in range(1,100):
 for lc in range(1,61):
  if count(sp,lc)==(1068,3458):print('MATCH',sp,lc,flush=True)
