"""Public GE100 independent rational aggregation; no private target queues."""
import sys,subprocess,json,hashlib
from pathlib import Path
from math import lcm,isqrt
from collections import Counter,defaultdict
from fractions import Fraction
from functools import lru_cache
from sympy import n_order
root=Path(sys.argv[1])/'erdos-203/astra63-frontier/waves48-63-audit-notes/wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs'
target={}
for s in (17,18,19):
 f=root/f's{s}_ge100.txt'
 ids=[int(x) for x in f.read_text().splitlines()]
 if len(ids)!=len(set(ids)) or set(ids)&target.keys():raise ValueError(f)
 target.update({i:s for i in ids})
raw=subprocess.check_output([sys.argv[2],'22000000',*map(str,sorted(target))])
@lru_cache(None)
def order(p):
 if p<5 or any(p%d==0 for d in range(2,isqrt(p)+1)):raise ValueError(p)
 return lcm(int(n_order(2,p)),int(n_order(3,p)))
mass=defaultdict(Fraction); seen=set(); count=Counter()
for row in raw.splitlines():
 L,p,e=map(int,row.split())
 if L not in target or (L,p) in seen or L%e or order(p)!=e:raise ValueError(row)
 seen.add((L,p));mass[L]+=Fraction(1,e);count[target[L]]+=1
res={}
for s in (17,18,19):
 ids=[L for L,g in target.items() if g==s]
 lo=min(ids,key=mass.__getitem__)
 hi=max(ids,key=mass.__getitem__)
 res[str(s)]={'count':len(ids),'known_mass_ge1':sum(mass[L]>=1 for L in ids),'occurrences':count[s],'min_L':lo,'min_mass':str(mass[lo]),'max_L':hi,'max_mass':str(mass[hi])}
print(json.dumps({'digest':hashlib.sha256(raw).hexdigest(),'orders':order.cache_info().misses,'occurrences':len(seen),'shards':res},indent=2))
