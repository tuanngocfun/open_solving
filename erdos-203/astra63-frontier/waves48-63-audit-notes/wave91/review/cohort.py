"""Run python3 -BO cohort.py PATH_TO_waves48-63-audit-notes > cohort.json"""
import json,sys
from pathlib import Path
base=Path(sys.argv[1])
def require(ok):
    if not ok: raise ValueError("membership mismatch")
def ids(xs,n):
    require(len(xs)==len(set(xs))==n and all(type(x)==int for x in xs))
    return set(xs)
def load(path): return json.loads((base/path).read_text())
d=base/'wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs'
pop=ids([int(x) for k,n in [(17,183),(18,182),(19,192)] for x in ids(list(map(int,(d/f's{k}_ge100.txt').read_text().split())),n)],557)
a=load('wave89/review/cohort_reconciliation.json')
b=load('wave90/review/cohort_peer.json')
rows=load('wave90/review/final_numeric_join.json')['rows']
fresh=ids([r['L'] for r in rows if r['status']=='PASS'],45)
require(len(rows)==45 and fresh==ids(b['new_45_ids'],45))
prior,other,old,claims=[ids(a[k],n) for k,n in [('unverified_prior34',34),('unverified_new94',94),('certified85',85),('claimed213',213)]]
require(pop==ids(a['population'],557)==ids(b['canonical_557_ids'],557))
require(prior|other|old==claims<=pop and fresh<=prior|other)
pending=claims-(old|fresh)
require(pending==ids(b['conditional_unverified83_ids'],83) and pop-(old|fresh)==ids(b['conditional_remaining_427_ids'],427))
out={}
for name,key,x,n in [('prior22','conditional_prior22_ids',prior,22),('other61','conditional_new61_ids',other,61)]:
    require(x-fresh==ids(b[key],n))
    out[name]=sorted(x-fresh)
print(json.dumps(out,indent=2))
