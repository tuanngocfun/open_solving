"""Audit evidence inventory and previously executed receipts, not a new arithmetic gate."""
import json, pathlib, hashlib, sys, ast
root=pathlib.Path(sys.argv[1]); repo=pathlib.Path(sys.argv[2]); inp=pathlib.Path(sys.argv[3])
gate=inp/'w98_redteam_and_manifest.py'
tree=ast.parse(gate.read_text())
pins=next(ast.literal_eval(n.value) for n in tree.body if isinstance(n,ast.AnnAssign) and getattr(n.target,'id',None)=='PINNED_W92_FIXTURE_SHA256')
w=repo/'erdos-203/astra63-frontier/waves48-63-audit-notes'
out={}
out['master']={}
for mode in ['B','BO']:
 p=root/'master'/f'master_{mode}.json'; r=json.loads(p.read_text())
 out['master'][mode]={'mode':r['mode'],'count':sum(v is True for v in r['checks'].values()),'total':len(r['checks']),'children':sum(k.startswith('child_') and v is True for k,v in r['checks'].items()),'pass':r['status']=='PASS' and all(v is True for v in r['checks'].values()) and r['total_checks']==12 and r['passed_checks']==12,'stderr_empty':(root/'master'/f'master_{mode}.stderr').stat().st_size==0}
out['archive_files']=sorted(p.name for p in inp.iterdir() if p.is_file())
out['w92_pinned']={n:hashlib.sha256((w/'wave92/review'/n).read_bytes()).hexdigest()==s for n,s in pins.items()}
j=json.loads((w/'wave92/review/join.json').read_text())
d=j['ids']; ids={k:set(v) for k,v in d.items()}
out['partition']={'counts':{k:len(v) for k,v in ids.items()},'duplicate_free':all(len(v)==len(ids[k]) for k,v in d.items()),'finite_disjoint_union':ids['finite_union']==ids['inherited']|ids['canary'] and not ids['inherited']&ids['canary'],'remaining_disjoint_union':ids['remaining']==ids['unverified_claims']|ids['outside_claims'] and not ids['unverified_claims']&ids['outside_claims'],'canonical_disjoint_union':ids['canonical']==ids['finite_union']|ids['remaining'] and not ids['finite_union']&ids['remaining']}
log=(root/'native_peer/residual-replay.log').read_text()
out['native_peer_residual_receipt']={'summary':next(s for s in log.splitlines() if s.startswith('PASS ')),'controls':sum(s.startswith('REJECT ') for s in log.splitlines())}
p=root/'native_peer/native_replay.json'
if p.stat().st_size:
 r=json.loads(p.read_text());out['native_independent_receipt']={'status':r['status'],'records':len(r['rows']),'routes_match':all(t['route_match'] is True for t in r['rows'])}
else: out['native_independent_receipt']={'status':'PENDING_AT_READ'}
f=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=='verify_manifest_v2')
names={n.id for n in ast.walk(f) if isinstance(n,ast.Name)}
out['manifest_scope']={'references_fixture_pins':'PINNED_W92_FIXTURE_SHA256' in names,'references_file_reader':bool(names&{'Path','open','read_bytes'})}
print(json.dumps(out,indent=2,sort_keys=True))
