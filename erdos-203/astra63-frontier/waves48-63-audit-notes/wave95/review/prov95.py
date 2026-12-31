#!/usr/bin/env python3
"""Independent W95 provenance audit. Usage: python -B prov95.py WAVES W95_SOURCE
Reconstruct public memberships and census; test metadata-only API and real join changes.
No proof promotion or historical inference.
"""
import hashlib, importlib.util, itertools, json, pathlib, shutil, subprocess, sys, tempfile
from copy import deepcopy
waves, source = map(pathlib.Path, sys.argv[1:])
def need(c, why):
    if not c:
        raise ValueError(why)
def sha(b): return hashlib.sha256(b).hexdigest()
def js(p): return json.loads(p.read_text())
def unique(xs,n):
    need(len(xs)==len(set(xs))==n and all(type(x) is int and x>0 for x in xs), 'nonunique or bad IDs')
    return set(xs)
def bytes_ids(s): return ''.join(f'{x}\n' for x in sorted(s)).encode()
def loadmod(file,name):
    spec=importlib.util.spec_from_file_location(name, source/file)
    m=importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m
sys.path.insert(0,str(source))
pv=loadmod('w95_issue3_provenance_verifier.py','pv')
rv=loadmod('w95_real_cert_verifier.py','rv')
raw=waves/'wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs'
U=set.union(*(unique([int(x) for x in (raw/f's{s}_ge100.txt').read_text().splitlines()],n) for s,n in [(17,183),(18,182),(19,192)]))
need(len(U)==557,'raw universe')
w89=js(waves/'wave89/review/cohort_reconciliation.json')
A=unique(w89['certified85'],85)
B=unique([r['L'] for r in js(waves/'wave90/review/final_numeric_join.json')['rows']],45)
need(B==set(js(waves/'wave90/review/cohort_peer.json')['new_45_ids']),'W90 join')
C=unique(js(waves/'wave91/review/cohort.json')['prior22'],22)
D=unique([r['L'] for r in js(waves/'wave92/review/direction.json')['rows']],8)
need(all(not (x&y) for x,y in itertools.combinations([A,B,C,D],2)),'overlap')
cert=A|B|C|D; claims=unique(w89['claimed213'],213)
need(cert <= claims <= U, 'cohort not nested')
pending=claims-cert; other=U-claims; remaining=U-cert
join=js(waves/'wave92/review/join.json')
for k,s in {'canonical':U,'inherited':A|B|C,'canary':D,'finite_union':cert,
            'remaining':remaining,'unverified_claims':pending,'outside_claims':other}.items():
    need(unique(join['ids'][k],len(s))==s and join['counts'][k]==len(s),'join '+k)
need(set(js(waves/'wave91/review/join.json')['ids']['finite_union'])==A|B|C,'W91 join')
batches={k:unique(join['batches'][k],n) for k,n in [('1A',8),('1B',12),('1C',4),('tail',37)]}
need(batches['1A']==D and (batches['1B']|batches['1C']|batches['tail'])==pending
     and all(not(x&y) for x,y in itertools.combinations(batches.values(),2)),'batch partition')
roles={'CANONICAL_GE100_557':U,'W89_CERTIFIED_85':A,'W90_CERTIFIED_45':B,'W91_CERTIFIED_22':C,
       'W92_BATCH1A_IDS_8':D,'CERTIFIED_160':cert,'OPEN_397':remaining,'W89_UNVERIFIED_53':pending,
       'OTHER_OPEN_344':other,'BATCH_1B_12':batches['1B'],'BATCH_1C_4':batches['1C'],'TAIL_37':batches['tail']}
expected={k:(len(v),sha(bytes_ids(v))) for k,v in roles.items()}
bundle=waves/'wave92/review'
fold=(bundle/'fold.tsv').read_bytes()
need(fold==(bundle/'batch.tsv').read_bytes(),'GCD bytes')
need(unique([int(x.split(b'\t')[0]) for x in fold.splitlines()],8)==D,'GCD IDs')
expected['W92_BATCH1A_GCD_8']=(8,sha(fold))
with tempfile.TemporaryDirectory(prefix='prov95-') as td:
    exe=pathlib.Path(td)/'census'
    subprocess.run(['g++','-std=c++17','-O3',str(waves/'wave90/review/provenance_census.cpp'),'-o',str(exe)],check=True,capture_output=True)
    data=subprocess.run([str(exe)],input=bytes_ids(U),check=True,capture_output=True).stdout
    rows=[tuple(map(int,x.split(b'\t'))) for x in data.splitlines()]
    need(len(rows)==len({(L,p) for L,p,e in rows})==49240 and {L for L,p,e in rows}==U,'census rows')
    expected['MODERN_CENSUS_GE100_22M']=(len(rows),sha(data))
    expected['LEGACY_PROXY_748_READONLY']=(748,None)
    registry=pv.CANONICAL_REGISTRY
    old=js(waves/'wave94/review/census94.json')['registry']
    comparison={}
    for key,(count,digest) in expected.items():
        need(registry[key]['count']==count and registry[key]['sha256']==digest,'W95 registry '+key)
        need(old[key].get('count',old[key].get('count_claimed'))==count and old[key]['sha256']==digest,'W94 registry '+key)
        comparison[key]={'count':count,'sha256':digest,'matches_W94':True,'matches_W95':True}
    need(set(expected)==set(registry),'registry key set')
    print('registry comparison: all 15 metadata records match',flush=True)
    # Actual CLI only permits selftest; no record files or corpus provided.
    proc=subprocess.run([sys.executable,'-BO',str(source/'w95_issue3_provenance_verifier.py'),'--selftest'],capture_output=True,text=True,check=True)
    report=json.loads(proc.stdout)
    need(report['all_passed'] is True,'selftest failure')
    controls={}
    rec=lambda k: {**registry[k],'registry_key':k}
    sample=rec('W90_CERTIFIED_45')
    controls['metadata_no_artifact']=pv.verify_provenance_record(sample)
    controls['contradictory_historical_flags_on_modern']=pv.verify_provenance_record(dict(sample,subtraction_state='SUBTRACTED',original_w87_w88_artifact_present=True))
    leg=dict(rec('LEGACY_PROXY_748_READONLY'),original_w87_w88_artifact_present=False)
    del leg['sha256']
    controls['legacy_required_sha_absent']=pv.verify_provenance_record(leg)
    controls['malformed_unhashable_key']=None
    try: pv.verify_provenance_record(dict(sample,registry_key=[]))
    except TypeError as ex: controls['malformed_unhashable_key']=type(ex).__name__
    # Fixture joins preserve all actual arithmetic files while forging cohort identity.
    b=pathlib.Path(td)/'bundle'; b.mkdir()
    for f in ('direction.json','fold.tsv','batch.tsv'): shutil.copyfile(bundle/f,b/f)
    mutations={}
    # correct join baseline and mutation keeping all counts/sets internally correct
    target=min(A); fake=1
    need(fake not in U,'fake in canonical')
    z=deepcopy(join)
    for k in ('canonical','inherited','finite_union'):
        z['ids'][k]=sorted(fake if x==target else x for x in z['ids'][k])
    # all inherited counts and partition cardinalities unchanged, actual W89 ID lost
    jp=b/'join.json'; jp.write_text(json.dumps(z))
    mutations['foreign_inherited_id']={'old':target,'new':fake,'join_result':rv.verify_join_json(str(jp),D)}
    actual=subprocess.run([sys.executable,'-BO',str(source/'w95_real_cert_verifier.py'),'--verify-dir',str(b)],capture_output=True,text=True)
    mutations['foreign_inherited_id']['cli_rc']=actual.returncode
    mutations['foreign_inherited_id']['cli_result']=json.loads(actual.stdout)
    # "1B" batch contains arbitrary IDs of wrong length; 1A duplicates accepted
    z=deepcopy(join)
    z['batches']['1A'].append(z['batches']['1A'][0])
    z['batches']['1B']=[fake]
    z['batches']['1C']=[]
    z['batches']['tail']=[]
    z['historical_intersection']=10163
    jp.write_text(json.dumps(z))
    mutations['corrupt_batches_and_history']={'join_result':rv.verify_join_json(str(jp),D)}
    actual=subprocess.run([sys.executable,'-BO',str(source/'w95_gate_peer_validator.py'),'--real-dir',str(b)],capture_output=True,text=True)
    mutations['corrupt_batches_and_history']['cli_rc']=actual.returncode
    mutations['corrupt_batches_and_history']['cli_result']=json.loads(actual.stdout)
    print(json.dumps(dict(registry=comparison,counts={'canonical':len(U),'certified':len(cert),'open':len(remaining),'pending':len(pending),'other':len(other)},selftest=report,controls=controls,mutations=mutations),indent=2,sort_keys=True))
