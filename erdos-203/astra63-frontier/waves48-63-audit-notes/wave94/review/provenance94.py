#!/usr/bin/env python3
"""Independent W94 Issue #3 probes. Usage: python -B provenance94.py WAVES SOURCE CENSUS.

Requires genuine W92 public join/batch and regenerated census. All test staging
is isolated in temporary directories. No modifications to source or repository.
"""
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile

waves, source, census = map(Path, sys.argv[1:])
source = source.resolve()
module_path = source / 'w94_issue3_provenance_verifier.py'
mspec = importlib.util.spec_from_file_location('incoming_i3', module_path)
m = importlib.util.module_from_spec(mspec)
mspec.loader.exec_module(m)
def check(ok, why):
    if not ok:
        raise ValueError(why)
def read(path):
    return json.loads((waves / path).read_text())
def idbytes(xs):
    return ''.join(f'{i}\n' for i in sorted(xs)).encode()
def digest(data):
    return hashlib.sha256(data).hexdigest()

# Recover from source cohorts, independently of W92 aggregate join.
s = waves/'wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs'
parts = [list(map(int,(s/f's{i}_ge100.txt').read_text().split())) for i in (17,18,19)]
u = set().union(*map(set,parts))
check([len(v) for v in parts]==[183,182,192] and len(u)==557,'canonical sizes')
w89 = read('wave89/review/cohort_reconciliation.json')
claim = set(w89['claimed213'])
sets = [set(w89['certified85']),
        {r['L'] for r in read('wave90/review/final_numeric_join.json')['rows'] if r['status']=='PASS'},
        {r['L'] for r in read('wave91/review/direction.json')['rows'] if r['passed'] is True},
        {r['L'] for r in read('wave92/review/direction.json')['rows'] if r['passed'] is True}]
cert = set().union(*sets)
check([len(x) for x in sets]==[85,45,22,8] and len(cert)==160 and cert<=claim<=u and len(claim)==213,'cert partition')
pending, outside = claim-cert, u-claim
check(len(pending)==53 and len(outside)==344 and len(u-cert)==397,'open partition')
batch = (waves/'wave92/review/batch.tsv').read_bytes()
census_bytes = census.read_bytes()
# Authenticate each byte string to the incoming constants, not a forged registry.
objects = {
    'W90_CERTIFIED_45': (idbytes(cert), 160, 'Certified160 sorted IDs'),
    'W91_CERTIFIED_22': (idbytes(outside), 344, 'Other344 OPEN sorted IDs'),
    'W92_BATCH1A_8': (batch, 8, 'W92 Batch1A real GCD table'),
    'W89_UNVERIFIED_53': (idbytes(pending), 53, 'Pending53 sorted IDs'),
    'LEGACY_PROXY_748_READONLY': (census_bytes, 49240, 'modern 22M prime census'),
}
rows = []
def invoke(ledger, base):
    q = subprocess.run([sys.executable, '-B', str(module_path), '--ledger', str(ledger), '--base-dir', str(base)], text=True, capture_output=True)
    return {'rc':q.returncode,'report':json.loads(q.stdout),'stderr':q.stderr}
with tempfile.TemporaryDirectory(prefix='i3_real_pins_') as temp:
    root=Path(temp)
    for rid,(data,n,meaning) in objects.items():
        spec=m.CANONICAL_RECORDS[rid]
        check(digest(data)==spec['pinned_sha256'],rid+' pin mismatch')
        count=len(data.splitlines())-(1 if rid=='LEGACY_PROXY_748_READONLY' and data.splitlines()[0].split(b'\t')[0]==b'L' else 0)
        check(count==n,(rid,count,n))
        target=root/spec['expected_relpath']
        target.parent.mkdir(parents=True,exist_ok=True)
        target.write_bytes(data)
        rows.append(dict(record_id=rid,relpath=spec['expected_relpath'],sha256=spec['pinned_sha256'],count=spec['expected_count'],role=spec['role']))
    data={'original_w87_w88_artifact_present':False,'legacy_proxy_748_status':'UNSUBTRACTED','issue_3_status':'OPEN','records':rows}
    p=root/'ledger.json'
    p.write_text(json.dumps(data))
    genuine_mislabel=invoke(p,root)
    # These arbitrary sample IDs and impossible historical counts are not parsed or rejected.
    data['sample_row_ids']=['not-an-L','out-of-universe','']
    data['historical_intersection_count']=10163
    data['historical_residual_pool_count']=0
    p.write_text(json.dumps(data))
    ignored_metadata=invoke(p,root)
    # A directory symlink to genuine bytes passes the leaf-only check.
    alt=root/'elsewhere'
    (root/'manifests').rename(alt)
    (root/'manifests').symlink_to(alt,target_is_directory=True)
    parent_symlink=invoke(p,root)
    # Explicitly mixed CLI flag is rejected.
    q=subprocess.run([sys.executable,'-B',str(module_path),'--selftest','--ledger',str(p)],capture_output=True,text=True)
    mixed_cli=q.returncode
    # Genuine W90/W91-specific ID lists should not match bogus pins.
    actual45=digest(idbytes(sets[1]))
    actual22=digest(idbytes(sets[2]))
    receipt={'cohort_counts':[len(v) for v in sets], 'certified':len(cert),'pending':len(pending),'outside':len(outside),
             'registry_pins':[{'record_id':rid,'claimed_count':m.CANONICAL_RECORDS[rid]['expected_count'],'actual_count':n,'meaning':meaning,'sha256':digest(data)} for rid,(data,n,meaning) in objects.items()],
             'actual_w90_45_sha256':actual45,'actual_w91_22_sha256':actual22,
             'genuine_mislabeled_pin_acceptance':genuine_mislabel,'ignored_metadata_acceptance':ignored_metadata,
             'parent_symlink_acceptance':parent_symlink,'mixed_cli_rc':mixed_cli}
    print(json.dumps(receipt,indent=2,sort_keys=True))
