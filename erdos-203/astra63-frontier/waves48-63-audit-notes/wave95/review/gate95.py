#!/usr/bin/env python3
"""Independent gate red team against copied W92 fixtures, no writes to source/repo.
Usage: python -B gate95.py W95_SOURCE W92_REVIEW
"""
from pathlib import Path
from tempfile import TemporaryDirectory
import hashlib, json, shutil, sys
src, fixture = map(Path, sys.argv[1:3])
sys.path.insert(0, str(src.resolve()))
import w95_real_cert_verifier as rcv
import w95_gate_peer_validator as gate
names = ("direction.json","fold.tsv","batch.tsv","join.json")
def load(root, name):
    return json.loads((root/name).read_text())
def dump(root, name, obj):
    (root/name).write_text(json.dumps(obj,sort_keys=True)+"\n")
def run(label, mutate):
    with TemporaryDirectory(prefix="gate95-audit-") as tmp:
        root=Path(tmp)
        for name in names: shutil.copyfile(fixture/name,root/name)
        mutate(root)
        a=rcv.verify_bundle(str(root))
        b=gate.validate_real_dir(str(root))
        print(json.dumps(dict(case=label,real_cert=a,gate=b),sort_keys=True),flush=True)
        return a,b
def trunc(root):
    d=load(root,"direction.json")
    d["census_sha256"]="0"*64
    L=10920000
    row=next(r for r in d["rows"] if r["L"]==L)
    row.update(gcd_hex="0x7",residual_hex="0x1",known=[[7,6,1]],bins=[],
        global_known_mass="1/6",directional_known="0",tail="0",bound="0",margin="1",
        q=3,k=1,normal=[1,2],selected_primes=[7],passed=True)
    lines=(root/"fold.tsv").read_text().splitlines()
    data="\n".join(str(L)+"\t7" if line.split("\t")[0]==str(L) else line for line in lines)+"\n"
    for name in ("fold.tsv","batch.tsv"): (root/name).write_text(data)
    d["gcd_sha256"]=hashlib.sha256(data.encode()).hexdigest()
    dump(root,"direction.json",d)
def wrong_join(root):
    j=load(root,"join.json")
    old=j["ids"]["outside_claims"][0]
    for key in ("outside_claims","remaining","canonical"):
        j["ids"][key]=[1 if n==old else n for n in j["ids"][key]]
    j["batches"]["1A"].append(j["batches"]["1A"][0])
    j["batches"]["1B"]=[1]
    j["batches"]["1C"]=[]
    j["batches"]["tail"]=[]
    j["scope"]="forged"
    j["largest_prime"]=1
    dump(root,"join.json",j)
def fake_census(root):
    d=load(root,"direction.json")
    d["census_sha256"]="0"*64
    dump(root,"direction.json",d)
def duplicate(root):
    data=(root/"fold.tsv").read_text()
    data+=data.splitlines()[0]+"\n"
    for n in ("fold.tsv","batch.tsv"): (root/n).write_text(data)
    d=load(root,"direction.json");d["gcd_sha256"]=hashlib.sha256(data.encode()).hexdigest();dump(root,"direction.json",d)
def missing(root): (root/"batch.tsv").unlink()
def corrupt(root): (root/"join.json").write_text('{"status":"PASS"}')
for label,fn,expected in [
    ("genuine",lambda p:None,True),
    ("coherent_truncated_gcd",trunc,True),
    ("self_consistent_wrong_join",wrong_join,True),
    ("forged_census_digest",fake_census,True),
    ("duplicate_gcd",duplicate,False),
    ("missing_batch",missing,False),
    ("corrupt_join",corrupt,False)
]:
    a,b=run(label,fn)
    if a["all_passed"]!=expected or b["all_passed"]!=expected: raise RuntimeError(label+" unexpected")
for label,records,cohort in [
    ("self_declared_actual_replay",[{"period_L":10701600,"fixture_only":False,"status":"PASS","actual_replay_run":True,"case_count":1}],{10701600}),
    ("failed_live_record",[{"period_L":10701600,"fixture_only":False,"status":"FAIL","actual_replay_run":False}],{10701600}),
    ("missing_cohort",[{"period_L":1,"fixture_only":False,"status":"PASS","actual_replay_run":True}],None),
]:
    ok,errors=gate.validate_record_manifest(records,cohort)
    print(json.dumps(dict(case=label,accepted=ok,errors=errors),sort_keys=True),flush=True)
    if not ok: raise RuntimeError(label)
# Full stock master CLI tests against coherently forged complete bundles.
import subprocess
def master(label,mutate):
    with TemporaryDirectory(prefix="gate95-master-") as tmp:
        root=Path(tmp)
        for name in names: shutil.copyfile(fixture/name,root/name)
        mutate(root)
        proc=subprocess.run([sys.executable,"-BO","-W","error::SyntaxWarning",str(src/"test_w95_real_cert_regression.py"),"--verify-live-bundle",str(root)],capture_output=True,text=True)
        print(json.dumps(dict(case=label,master_rc=proc.returncode,stdout=proc.stdout,stderr=proc.stderr),sort_keys=True),flush=True)
        if proc.returncode!=0: raise RuntimeError(label)
master("master_coherent_truncated_gcd_wrong_join",lambda p:(trunc(p),wrong_join(p)))
