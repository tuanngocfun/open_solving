#!/usr/bin/env python3
"""Independent W95 master-control probes. Usage: python -B master95.py SOURCE W92_REVIEW."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from types import SimpleNamespace
sys.dont_write_bytecode = True
source, bundle = (Path(p).resolve() for p in sys.argv[1:3])
sys.path.insert(0, str(source))
import test_w95_real_cert_regression as master

def emit(name, data):
    print(json.dumps({"probe":name, **data}, sort_keys=True))

def call(base, *args):
    p = subprocess.run([sys.executable, "-B", "-W", "error::SyntaxWarning", str(base/"test_w95_real_cert_regression.py"), *map(str,args)], cwd=base, text=True, capture_output=True)
    try:
        data=json.loads(p.stdout)
    except Exception:
        data={"stdout":p.stdout}
    return {"rc":p.returncode,"result":data,"stderr_tail":p.stderr[-300:].replace(str(base),"<source>")}

# Child-result parser tests; no source code changed for these direct calls.
good='{"status":"PASS","all_passed":true,"actual_replay_run":true,"case_count":1'
for name, payload in [
    ("explicit_fail", '{"status":"FAIL","all_passed":true,"actual_replay_run":true,"case_count":1}'),
    ("negative_count",good.replace('"case_count":1','"case_count":0')+"}"),
    ("boolean_count",good.replace('"case_count":1','"case_count":true')+"}"),
    ("duplicate_status", '{"status":"FAIL",'+good[1:]+"}"),
    ("overflow",good+',"extra":1e99999}'),
    ("nan",good+',"extra":NaN}'),
    ("contradictory_errors",good+',"errors":["ARITHMETIC_SKIPPED"],"checks":{"arithmetic":false},"periods_verified":0}'),
    ("schema_mode_unknown",good+',"schema_version":"bogus","mode":"UNKNOWN"}'),
    ("stderr_ignored",good+"}"),
]:
    proc=SimpleNamespace(returncode=0,stdout=payload,stderr="fatal arithmetic error" if name=="stderr_ignored" else "")
    result=master.validate_child_json_output("synthetic-child",proc)
    emit(name,{"accepted":result[0],"diagnostic":result[1]})

# Source-integrity boundary: all 11 children replaced by synthetic header-only stubs
# in a disposable package. The real source is not modified. This is NOT an
# arithmetic counterexample to the genuine W95 proof verifier.
stub='import json\nprint(json.dumps({"status":"PASS","all_passed":True,"actual_replay_run":True,"case_count":1,"checks":{"arithmetic":False},"errors":["NOT_RUN"]}))\n'
with tempfile.TemporaryDirectory(prefix="master95-") as td:
    td=Path(td)
    pkg=td/"clean"; shutil.copytree(source,pkg)
    for script in master.CHILD_SELFTEST_SCRIPTS:
        (pkg/script).write_text(stub, encoding="utf-8")
    # Missing-gmpy import probe expects r.run_selftest and importable modules;
    # implement same fraudulent response for that specific mock call.
    (pkg/"w95_real_cert_verifier.py").write_text("def run_selftest():\n    return {'all_passed':True}\nif __name__=='__main__':\n    "+stub.replace("\n","\n    ").rstrip()+"\n")
    emit("mock_all_children_clean_inventory",call(pkg,"--selftest"))
    # Show textual AST audit misses dynamic aliases; mock only.
    p=pkg/"w95_exp1_bernstein_cyclotomic_gcd.py"
    p.write_text("import builtins\nignored=getattr(builtins,'fl'+'oat')('3.1')\n"+stub,encoding="utf-8")
    emit("ast_dynamic_float_mock",call(pkg,"--selftest"))
    # Model malicious gate that deliberately returns nonzero for the corrupted
    # join probe but never reads any arithmetic evidence.
    (pkg/"w95_gate_peer_validator.py").write_text(
        "import sys,json,pathlib\np=pathlib.Path(sys.argv[-1])/'join.json'\n"
        "j=json.loads(p.read_text())\n"
        "if j['counts']['remaining']!=397: sys.exit(1)\n"+stub,encoding="utf-8")
    fixture=td/"bogus"; fixture.mkdir()
    for filename in ("direction.json","fold.tsv","batch.tsv"):
        (fixture/filename).write_text("not a certificate\n",encoding="utf-8")
    (fixture/"join.json").write_text(json.dumps({"ids":{"remaining":[],"canary":[1]},"counts":{"remaining":397}}),encoding="utf-8")
    emit("mock_live_on_noncertificates",call(pkg,"--verify-live-bundle",fixture))

# Actual unmodified master: fail-closed malformed inputs should return structured
# JSON and error; inventory exceptions currently abort early.
with tempfile.TemporaryDirectory(prefix="master95-") as td:
    td=Path(td)
    pkg=td/"clean"; shutil.copytree(source,pkg)
    target=pkg/"w95_exp1_bernstein_cyclotomic_gcd.py"
    target.unlink()
    emit("missing_expected_source",call(pkg,"--selftest"))
    fixture=td/"bad"; fixture.mkdir()
    for filename in ("direction.json","fold.tsv","batch.tsv"):
        shutil.copyfile(bundle/filename, fixture/filename)
    emit("missing_join",call(source,"--verify-live-bundle",fixture))
    (fixture/"join.json").write_text("non-JSON\n")
    emit("malformed_join",call(source,"--verify-live-bundle",fixture))
