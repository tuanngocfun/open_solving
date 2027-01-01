#!/usr/bin/env python3
"""Independent set reconciliation using pristine pinned W92 join JSON."""
import json,hashlib,sys
from pathlib import Path
p=Path(sys.argv[1])
q=Path(sys.argv[2])
r=Path(sys.argv[3])
def req(ok,msg):
    if not ok: raise ValueError(msg)
pin=p.read_bytes()
ref=q.read_bytes()
req(pin==ref,'archive reference does not equal authenticated pinned bytes')
sha=hashlib.sha256(pin).hexdigest()
req(sha=='4a648b0ce8b3f5245295536da4e63318488b7a981caab9a285b158ea86f9f582','sha mismatch')
j=json.loads(pin)
sets={}
for k,v in j['ids'].items():
    req(all(type(x) is int and x>0 for x in v) and len(set(v))==len(v)==j['counts'][k],f'bad set {k}')
    sets[k]=set(v)
u,a,b=sets['canonical'],sets['finite_union'],sets['remaining']
req(len(u)==557 and len(a)==160 and len(b)==397 and not a&b and a|b==u,'invalid partition')
req(not sets['inherited']&sets['canary'] and sets['inherited']|sets['canary']==a,'invalid prior partition')
req(len(sets['unverified_claims'])==53 and len(sets['outside_claims'])==344 and not sets['unverified_claims']&sets['outside_claims'] and sets['unverified_claims']|sets['outside_claims']==b,'invalid remaining partition')
c=json.loads(r.read_bytes())
ids=[x['L'] for x in c['certificates']]
req(all(type(x) is int for x in ids) and len(ids)==len(set(ids))==397 and set(ids)==b,'certificate cohort mismatch')
req(ids==sorted(ids),'cert order')
req(c['join_json_sha256']==sha,'certificate join hash mismatch')
print(json.dumps(dict(status='PASS',pinned_join_sha256=sha,canonical_count=len(u),canonical_range=[min(u),max(u)],prior_count=len(a),new_count=len(ids),candidate_range=[min(ids),max(ids)],overlap_count=len(a&set(ids)),union_count=len(a|set(ids)),prior_breakdown={'inherited':len(sets['inherited']),'canary':len(sets['canary'])},remaining_breakdown={'unverified_claims':53,'outside_claims':344},batch_1B_members=len(set(j['batches']['1B'])&set(ids)),scope='set-membership reconciliation only; no implication of certificate validity or historical shard provenance'),indent=2))
