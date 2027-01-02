"""Independent disposable tests; re-pin modified synthetic packages to distinguish integrity vs semantics."""
from pathlib import Path
from tempfile import TemporaryDirectory
import json, sys, subprocess, shutil
SRC=Path('/tmp/w107v2/input/track10_gate_v2')
sys.path.insert(0,str(SRC))
import test_w107_gate_mutants as fixture
import run_w107_failclosed_gate as gate
records=[]
def run(name, mutate, **kwargs):
  with TemporaryDirectory(prefix="w107_independent_gate_") as t:
    base=Path(t)
    pkg,z,pin,tpin=fixture.create_clean_fixture(base)
    mutate(pkg)
    pin,tpin=fixture.write_manifests(pkg)
    fixture.build_zip_from_dir(pkg,z)
    rc,out=fixture.invoke_gate(pkg,pin,zip_path=z,txt_pin_sha=tpin,**kwargs)
    records.append({"case":name,"rc":rc,"report":out})
def fake(pkg):
  (pkg/"verify_sample.py").write_text('import sys,json\nprint(json.dumps({"schema":"anything","status":"PASS","verifier_kind":"not-a-verifier","optimize_flag":sys.flags.optimize,"witness_count":999,"exact_rational":"99/1","computed_sha256":"0"*64,"proof_scope":"all mathematics certified","strict_types_verified":True}))\n')
def absent(pkg):
  fake(pkg)
  for f in ["verify_native.cpp","W107Sample.lean","cert_sample.json"]:
    (pkg/f).unlink()
  # Misleading aggregate mathematical claim, never evaluated.
  (pkg/"CLAIMS.json").write_text('{"status":"Erdős #203 proved","claims":{"cap":true,"raw_primes":6e1,"worst":"99/1","witness_count":false}}')
def bad_int(pkg):
  j=json.loads((pkg/"cert_sample.json").read_text())
  j["witness_count"]=-1
  j["prime_limit"]=-100
  j["orbit_count"]=0
  j["anchor_count"]=-500
  j["exact_rational"]="99/1"
  (pkg/"cert_sample.json").write_text(json.dumps(j))
def ignored_script(pkg):
  (pkg/"track4_census.py").write_text('raise RuntimeError("must not pass if checked")\n')
def bogus_json(pkg):
  (pkg/"cert_sample.json").write_text('{"schema":"wrong","witness_count":false,"prime_limit":6e1,"exact_rational":"NOT A FRACTION"}')
run("forged_complete_receipt",fake)
run("omitted_required_tracks_lean_despite_require_lean",absent,require_lean=True)
run("negative_strict_integers",bad_int)
run("omitted_non_verify_child",ignored_script)
run("unrecognized_certificate_schema",bogus_json)
run("single_mode_only",lambda p: None,dual_mode=False)
# Probe real package post-coverage phases separately without editing input.
root=SRC.parent
stages=[]
for name,fn in [
    ("AST",lambda:gate.audit_python_ast_hygiene(root, sorted(str(f.relative_to(root)) for f in root.rglob("*.py")))),
    ("JSON",lambda:gate.audit_json_certificates(root, sorted(str(f.relative_to(root)) for f in root.rglob("*.json") if not f.name.startswith("MANIFEST")))),
    ("python_dispatch",lambda:gate.run_python_verifiers(root, sorted(str(f.relative_to(root)) for f in root.rglob("*.py")),True,10)),
    ("native_dispatch",lambda:gate.run_cpp_verifiers(root,["track6_mod36_cap60000/census.cpp"],20)),
]:
    try: stages.append({"stage":name,"result":fn()})
    except gate.GateFailure as e: stages.append({"stage":name,"rc":e.exit_code,"error":e.error_code,"detail":e.detail})
print(json.dumps({"independent_cases":records,"actual_package_component_probes":stages},indent=2))
