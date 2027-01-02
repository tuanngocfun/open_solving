#!/usr/bin/env python3
"""Contrast truthful cohort semantics with stock W94 registry labels (W92 join cross-check)."""
import ast, hashlib, json, pathlib, subprocess, sys, tempfile
waves, source, census = (pathlib.Path(x).resolve() for x in sys.argv[1:4])
verifier=source/'w94_issue3_provenance_verifier.py'
registry=next(ast.literal_eval(n.value) for n in ast.parse(verifier.read_text()).body
              if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='CANONICAL_RECORDS' for t in n.targets))
join=json.loads((waves/'wave92/review/join.json').read_text())
ids=join['ids']
def ser(xs): return ''.join(str(x)+'\n' for x in sorted(xs)).encode()
def sha(raw): return hashlib.sha256(raw).hexdigest()
def doc(path): return json.loads((waves/path).read_text())
w90={x['L'] for x in doc('wave90/review/final_numeric_join.json')['rows'] if x['status']=='PASS'}
w91={x['L'] for x in doc('wave91/review/direction.json')['rows'] if x['passed'] is True}
sources={
'W90_CERTIFIED_45':ser(ids['finite_union']),
'W91_CERTIFIED_22':ser(ids['outside_claims']),
'W92_BATCH1A_8':(waves/'wave92/review/batch.tsv').read_bytes(),
'W89_UNVERIFIED_53':ser(ids['unverified_claims']),
'LEGACY_PROXY_748_READONLY':census.read_bytes(),
}
def run(base,records):
    p=base/'ledger.json'; p.write_text(json.dumps({'records':records,'original_w87_w88_artifact_present':False,
                                                  'legacy_proxy_748_status':'UNSUBTRACTED','issue_3_status':'OPEN'}))
    q=subprocess.run([sys.executable,'-B',str(verifier),'--ledger',str(p),'--base-dir',str(base)],capture_output=True,text=True)
    return dict(rc=q.returncode,result=json.loads(q.stdout))
with tempfile.TemporaryDirectory() as d:
    base=pathlib.Path(d)
    records=[]
    for role,spec in registry.items():
        p=base/spec['expected_relpath']; p.parent.mkdir(parents=True,exist_ok=True)
        data=sources[role]; p.write_bytes(data)
        if sha(data)!=spec['pinned_sha256']: raise ValueError(role)
        records.append({'record_id':role,'relpath':spec['expected_relpath'],'sha256':sha(data),'count':spec['expected_count'],'role':spec['role']})
    mislabeled=run(base,records)
    for item in records:
        key=item['record_id']
        if key not in ('W90_CERTIFIED_45','W91_CERTIFIED_22'): continue
        data=ser(w90 if key=='W90_CERTIFIED_45' else w91)
        (base/item['relpath']).write_bytes(data); item.update(sha256=sha(data),count=len(data.splitlines()))
    truthful=run(base,records)
    if mislabeled['rc']!=0 or truthful['rc']!=1: raise ValueError('unexpected control')
    print(json.dumps({'mislabel_stock_registry':mislabeled,'truthful_W90_W91_control':truthful,
                      'actual_w90_45':sha(ser(w90)),'actual_w91_22':sha(ser(w91))},indent=2,sort_keys=True))
