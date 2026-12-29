"""Triage only the six public W64 replay-input lists; no historical private queues."""
import argparse, hashlib, json, subprocess
from fractions import Fraction
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from functools import lru_cache
from sympy import isprime, factorint

p=argparse.ArgumentParser()
p.add_argument('repo',type=Path)
p.add_argument('census',type=Path)
args=p.parse_args()
b=args.repo/'erdos-203/astra63-frontier/waves48-63-audit-notes/wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs'
g={}; hashes={}
for k in (17,18,19):
 for suf in ('ge100','in95_100'):
  f=b/f's{k}_{suf}.txt'
  a=list(map(int,f.read_text().splitlines()))
  if a!=sorted(set(a)):raise ValueError(f.name)
  g[f's{k}_{suf}']=set(a);hashes[f.name]=hashlib.sha256(f.read_bytes()).hexdigest()
for x,y in combinations(g.values(),2):
 if x&y:raise ValueError('overlap')
keys=sorted(set.union(*(v for k,v in g.items() if k.endswith('ge100'))))
if len(keys)!=557 or len(set.union(*g.values()))!=1126:raise ValueError('counts')
@lru_cache(None)
def check(p,e):
 if p>22000000 or not isprime(p) or e<1 or (p-1)%e or pow(2,e,p)!=1 or pow(3,e,p)!=1:raise ValueError((p,e))
 for r in factorint(e):
  if pow(2,e//r,p)==pow(3,e//r,p)==1:raise ValueError((p,e,r))
rows=subprocess.check_output([str(args.census),'22000000',*map(str,keys)],text=True)
a=defaultdict(Fraction);n=Counter();seen=set();ks=set(keys)
for ln in rows.splitlines():
 L,p,e=map(int,ln.split())
 if L not in ks or (L,p) in seen or L%e:raise ValueError(ln)
 seen.add((L,p));check(p,e);a[L]+=Fraction(1,e);n[L]+=1
out={'public_counts':{k:len(v) for k,v in sorted(g.items())},'input_sha256':hashes,'total_distinct_public_ids':1126,'ge100':{},'census_sha256':hashlib.sha256(rows.encode()).hexdigest(),'prime_order_pairs_verified':check.cache_info().misses,'prime_occurrences':len(seen)}
for k,ls in sorted(g.items()):
 if not k.endswith('ge100'):continue
 lo=min(ls,key=lambda L:a[L]);hi=max(ls,key=lambda L:a[L])
 out['ge100'][k]={'total':len(ls),'known_mass_ge1':sum(a[L]>=1 for L in ls),'known_occurrences':sum(n[L] for L in ls),'min':{'L':lo,'charge':str(a[lo])},'max':{'L':hi,'charge':str(a[hi])}}
print(json.dumps(out,indent=2,sort_keys=True))
