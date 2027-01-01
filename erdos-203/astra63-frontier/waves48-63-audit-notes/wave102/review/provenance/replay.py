"""Independent archival and provenance audit (read-only input, local evidence only)."""
import hashlib, json, sys, subprocess, zipfile
from pathlib import Path
import importlib.util
from tempfile import TemporaryDirectory

root = Path(sys.argv[1] if len(sys.argv)>1 else '/tmp/w102audit')
input_dir=root/'input/erdos203_wave102_hard_frontier_and_h3_gate_v2'
parent=root/'repo/erdos-203/astra63-frontier/waves48-63-audit-notes/wave101'
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p): return json.loads(p.read_text())
def need(cond,reason):
    if not cond: raise RuntimeError(reason)
zip_path=root/'w102.zip'
with zipfile.ZipFile(zip_path) as z:
    inventory=[i.filename for i in z.infolist() if not i.is_dir()]
    need(len(inventory)==15 and len(set(inventory))==15 and z.testzip() is None,'ZIP inventory')
    need(all(z.read(n)==(input_dir/Path(n).name).read_bytes() for n in inventory),'extracted bytes')
need(zip_path.stat().st_size==86489 and sha(zip_path)=='fb1a03976fdbd570292b59fbb959dbf3f0e525d102fdbbc98c3414bf6b9cb0fd','ZIP identity')
man=load(input_dir/'MANIFEST_SHA256.json')
actual={p.name:sha(p) for p in input_dir.iterdir() if p.is_file() and p.name!='MANIFEST_SHA256.json'}
need(actual==man['files'] and len(actual)==14 and man['file_count']==14,'manifest mismatch')
head=subprocess.check_output(['git','-C',str(root/'repo'),'rev-parse','HEAD'],text=True).strip()
need(head==man['parent_ratified_commit'],'parent checkout')
spec=importlib.util.spec_from_file_location('v6',input_dir/'w102_provenance_manifest_v6.py')
mod=importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
stock=mod.build_manifest(input_dir,mod.DEFAULT_TRACKED_RELPATHS)
need(mod.validate_manifest(stock)['valid'],'stock v6 baseline')
prior_primes=load(parent/'review/council_primes.json')
prior_integrity=load(parent/'review/prime_and_integrity.json')
prior_fan=load(parent/'review/fan_independent/evidence.json')
prior_arith=load(parent/'review/council_arith_final.json')
prior_text=(parent/'review/VERDICT.md').read_text()
pins=mod.WAVE101_CODEX_PINS
independent=dict(
    lucas_nodes=prior_primes['certificate_nodes'],
    lucas_primes=prior_primes['registered_primes'],
    exact_valuations=prior_primes['exact_valuations'],
    sieve_trial_divisions=prior_integrity['trial_divisions'],
    cpp_center_assignments=prior_fan['assignments'],
    min_strict_margin=prior_integrity['margin_min'],
    max_strict_margin=prior_integrity['margin_max'],
    new_certificates=prior_arith['unique_gcd_matches'],
)
need(all(pins[k]==v for k,v in independent.items()),'W101 numerical pin disagreement')
# Check genuine absent evidence classification: v6 may describe absence; not complete verification.
with TemporaryDirectory() as temp:
    absent=mod.build_manifest(Path(temp),mod.DEFAULT_TRACKED_RELPATHS)
    absent_verdict=mod.validate_manifest(absent)
    need(not any(a['present'] for a in absent['artifacts']),'unexpected artifact present')
    need(absent_verdict['valid'],'recorded absence should be represented')
# Independent toy baseline diagnosis: determine whether those declared factors can even divide
# 2^L-1 AND 3^L-1. No mutation; inspect unchanged fixture semantics.
spec2=importlib.util.spec_from_file_location('redteam',input_dir/'w102_redteam_gate_v2.py')
red=importlib.util.module_from_spec(spec2); spec2.loader.exec_module(red)
fixture,_=red.make_clean_fixtures()
membership=[(r['period'],p,pow(2,r['period'],p)==1 and pow(3,r['period'],p)==1) for r in fixture['certificates'] for p in r['primes']]
suite=red.run_suite()
need(suite['all_pass'] and suite['killed']==8,'stock toy regression')
# Workspace-clone and archive verify are separate from v6 CLI.
report={
  'archive_sha256':sha(zip_path),'archive_bytes':zip_path.stat().st_size,
  'archive_count':len(inventory),'archive_crc':'PASS','artifact_hashes':actual,
  'exact_inventory_match':True,'manifest_pins':len(actual),'parent_head':head,
  'prior_text_pins_all_present':all(str(pins[k]) in prior_text for k in ['input_zip_sha256','prior_review_head']),
  'prior_numeric_pins_from_independent_reports':independent,
  'v6_default_tracks':mod.DEFAULT_TRACKED_RELPATHS,
  'v6_lineage_chain':stock['lineage_chain'],
  'v6_stock_valid':mod.validate_manifest(stock)['valid'],
  'v6_absent_evidence_summary':absent_verdict,
  'toy_redteam':{'baseline':'PASS','mutations_killed':8,'fixture_periods':len(fixture['certificates']),
       'factor_occurrences':len(membership),'actual_pool_members':sum(x[2] for x in membership),
       'first_membership_checks':membership[:6]},
}
print(json.dumps(report,indent=2,sort_keys=True))
