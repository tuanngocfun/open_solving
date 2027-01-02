#!/usr/bin/env python3
import ast
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile

repo = Path(sys.argv[1])
archive = Path(sys.argv[2])
root = repo/'erdos-203/astra63-frontier/waves48-63-audit-notes'
sha = lambda b: hashlib.sha256(b).hexdigest()
r={}
with zipfile.ZipFile(archive) as z:
    names=z.namelist()
    m=json.loads(z.read('MANIFEST_SHA256.json'))
    r['zip']={'bytes':archive.stat().st_size,'sha256':sha(archive.read_bytes()),'crc_first_bad':z.testzip(),'entries':len(names),'unique_entries':len(set(names)),'manifest_entries':len(m['files']),'manifest_matches':sum(sha(z.read(k))==v for k,v in m['files'].items()),'exact_member_bijection':set(names)==set(m['files'])|{'MANIFEST_SHA256.json'},'portable_paths':all(not n.startswith('/') and '..' not in Path(n).parts and '\\' not in n for n in names)}
    gate=ast.parse(z.read('w104_provenance_manifest_v8.py'))
    r['W102_certificate_bytes_match_prior']=z.read('w102_beyond_ge100_hard_certificates.json')==(root/'wave102/input/w102_beyond_ge100_hard_certificates.json').read_bytes()
    r['W103_dense_bytes_match_prior']=z.read('w103_ultra_hp19_pool_5m.tsv')==(root/'wave103/input/w103_ultra_hp19_pool_5m.tsv').read_bytes()
    fixtures=json.loads(z.read('w104_track1_fixtures.json'))
    r['W104_topk_ids']=sorted({c['L'] for c in fixtures['hybrid_cases']})
chain=next(ast.literal_eval(n.value) for n in gate.body if isinstance(n,ast.AnnAssign) and isinstance(n.target,ast.Name) and n.target.id=='LINEAGE_CHAIN')
git=lambda *a: subprocess.run(['git','-C',str(repo),*a],capture_output=True,text=True)
r['ancestry']=[{'a':a['checkpoint'],'b':b['checkpoint'],'ancestor':git('merge-base','--is-ancestor',a['commit_ref'],b['commit_ref']).returncode==0,'a_type':git('cat-file','-t',a['commit_ref']).stdout.strip(),'b_type':git('cat-file','-t',b['commit_ref']).stdout.strip()} for a,b in zip(chain,chain[1:])]
r['review_head']=git('rev-parse','HEAD').stdout.strip()
r['W103_commit_count']=git('rev-list','--count',chain[-2]['commit_ref']+'..'+chain[-1]['commit_ref']).stdout.strip()
r['W103_changed_paths']=len(git('diff','--name-only',chain[-2]['commit_ref'],chain[-1]['commit_ref']).stdout.splitlines())
ge=json.loads((root/'wave101/review/finite_ge100_register.json').read_bytes())
beyond=json.loads((root/'wave102/review/finite_beyond_ge100_register.json').read_bytes())
join_bytes=(root/'wave92/review/join.json').read_bytes()
join=json.loads(join_bytes)
w101=json.loads((root/'wave101/input/w101_ge100_open397_certificates.json').read_bytes())
w102=json.loads((root/'wave102/input/w102_beyond_ge100_hard_certificates.json').read_bytes())
old,new,allids=[set(ge[k]) for k in ['prior_ids','new_ids','canonical_ids']]
outside={p['L'] for p in beyond['periods']}
r['registers']={'prior':len(old),'new':len(new),'canonical':len(allids),'prior_new_disjoint':not old&new,'union_equals_canonical':old|new==allids,'join_sha256':sha(join_bytes),'join_pin_matches':sha(join_bytes)==w101['join_json_sha256'],'join_canonical_matches':allids==set(join['ids']['canonical']),'join_remaining_matches':new==set(join['ids']['remaining']),'w101_candidate_matches':new=={p['L'] for p in w101['certificates']},'beyond':len(outside),'outside_canonical_disjoint':not outside&allids,'w102_candidate_matches':outside=={p['L'] for p in w102['certificates']},'w104_topk_ids_in_canonical':set(r['W104_topk_ids'])<=allids,'historical_748':ge['historical_748'],'batch_1B_protocol':ge['batch_1B_protocol']}
print(json.dumps(r,indent=2,sort_keys=True))
