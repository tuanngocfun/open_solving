"""Reproduce only the eight inherited Wave92 finite canaries; no new periods."""
import ast, hashlib, json, subprocess, sys, tempfile
from pathlib import Path
root=Path(sys.argv[1]).resolve()
incoming=Path(sys.argv[2]).resolve()
base=root/'erdos-203/astra63-frontier/waves48-63-audit-notes'
w=base/'wave92/review'
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def require(b,msg):
    if not b: raise ValueError(msg)
pins=next(ast.literal_eval(n.value) for n in ast.parse((incoming/'w99_redteam_and_manifest.py').read_text()).body if isinstance(n,ast.AnnAssign) and getattr(n.target,'id',None)=='PINNED_W92_FIXTURES')
hashes={k:sha(w/k) for k in pins}
require(hashes==pins,'fixture pins')
j=json.loads((w/'join.json').read_text())
ids={k:set(v) for k,v in j['ids'].items()}
counts={'canonical':557,'inherited':152,'canary':8,'finite_union':160,'remaining':397,'unverified_claims':53,'outside_claims':344}
require(all(len(j['ids'][k])==len(ids[k])==n and all(type(v) is int for v in j['ids'][k]) for k,n in counts.items()),'typed duplicate-free counts')
for parent,left,right in [('canonical','finite_union','remaining'),('finite_union','inherited','canary'),('remaining','unverified_claims','outside_claims')]:
    require(ids[parent]==ids[left]|ids[right] and not ids[left]&ids[right],f'partition {parent}')
require(all(not (incoming/k).exists() for k in pins),'incoming fixture availability changed')
print(json.dumps({'scope':'W99 archived fixture availability and authenticated finite partition','fixture_hashes':hashes,'partition_counts':counts,'incoming_raw_fixtures':False,'historical_748':'UNKNOWN_UNSUBTRACTED','batch_1b':'NOT_EXECUTED','new_exclusions':0},indent=2,sort_keys=True))
