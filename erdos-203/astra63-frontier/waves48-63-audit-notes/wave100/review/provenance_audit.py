"""Read-only local mathematical-evidence inventory and provenance consistency check.
Run: python -B provenance_audit.py REPO INCOMING
"""
import hashlib, json, sys, subprocess, tempfile, pathlib
from copy import deepcopy
repo=pathlib.Path(sys.argv[1]); incoming=pathlib.Path(sys.argv[2]); sys.path.insert(0,str(incoming))
import w100_provenance_manifest_v4 as v
from pathlib import Path
sha=lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
base=repo/'erdos-203/astra63-frontier/waves48-63-audit-notes'
w92=base/'wave92/review'
pins={f:sha(w92/f) for f in v.PINNED_W92_W94_FIXTURES}
assert pins==v.PINNED_W92_W94_FIXTURES
j=json.loads((w92/'join.json').read_text())
ids=j['ids']; assert all(type(a) is int for vals in ids.values() for a in vals)
s={k:set(a) for k,a in ids.items()}
assert all(len(a)==len(s[k])==j['counts'][k] for k,a in ids.items())
assert not (s['inherited'] & s['canary']) and s['inherited']|s['canary']==s['finite_union']
assert not(s['finite_union']&s['remaining']) and s['finite_union']|s['remaining']==s['canonical']
assert not(s['unverified_claims']&s['outside_claims']) and s['unverified_claims']|s['outside_claims']==s['remaining']
assert min(s['canonical'])>65520
dr=json.loads((w92/'direction.json').read_text()); assert len(dr['rows'])==8
# Check the lineage declarations against prior archived review documents, not original ZIP bytes.
prior_zip_text={str(e['wave']):e['zip_sha256'] in (base/f'wave{e["wave"]}'/'review/VERDICT.md').read_text() for e in v.PINNED_LINEAGE_CHAIN[1:]}
# Verify actual manifest semantics on a copy, without modifying input files.
rd={k:'0'*64 for k in v.ALLOWED_RECEIPT_KEYS}
m=v.build_provenance_manifest_v4(incoming,rd)
checks={'actual_package_inventory_with_dummy_receipts':v.verify_provenance_manifest_v4(m,incoming)}
m2=deepcopy(m); m2['issue_3_historical_provenance']['reference_fixtures_w92_w94']['join.json']['label_status']='VERIFIED'
m2['manifest_sha256']=v._canonical_sha256({k:x for k,x in m2.items() if k!='manifest_sha256'})
checks['metadata_only_verified_label_without_reference_bytes']=v.verify_provenance_manifest_v4(m2,incoming)
with tempfile.TemporaryDirectory() as td:
 p=Path(td); x=v.build_provenance_manifest_v4(p,rd)
 checks['empty_inventory']=v.verify_provenance_manifest_v4(x,p)
 (p/'sub').mkdir(); (p/'sub'/'receipt.json').write_text('{}')
 checks['unlisted_nested_file']=v.verify_provenance_manifest_v4(x,p)
# Redteam module defines a different verifier of the same schema name.
import w100_redteam_and_manifest as rt
rtm=rt.build_provenance_manifest_v4(incoming,rd)
checks['standalone_manifest_in_redteam_verifier']=rt.verify_provenance_manifest_v4(m,incoming)
checks['redteam_manifest_in_standalone_verifier']=v.verify_provenance_manifest_v4(rtm,incoming)
out={'repo_head':subprocess.check_output(['git','-C',str(repo),'rev-parse','HEAD'],text=True).strip(),
'actual_w92_pins':pins,'distinct_raw_sha_count':len(set(pins.values())),'incoming_fixture_names_present':[f for f in pins if (incoming/f).is_file()],
'canonical_partition_counts':j['counts'],'canonical_min':min(s['canonical']),'canonical_max':max(s['canonical']),
'target_periods_in_GE100':{str(L):L in s['canonical'] for L in (55440,65520)},'prior_zip_hashes_in_prior_verdicts':prior_zip_text,
'local_manifest_semantic_scope_checks':checks,'schema_name':m['schema_version'],'standalone_top_keys':sorted(m),'redteam_top_keys':sorted(rtm)}
print(json.dumps(out,sort_keys=True,indent=2))
