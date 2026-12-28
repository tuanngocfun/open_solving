"""Local regression design review of the Wave 78 release interface."""
import json
import os
import pathlib
import subprocess
import sys
from unittest.mock import patch

source = pathlib.Path(os.environ.get("W78_SOURCE", str(pathlib.Path(__file__).resolve().parents[2] / "source")))
sys.path.insert(0, str(source))
import w78_gate_validator as gv
import run_w78_unified_gate as runner
import external_preflight_w78 as preflight

def record(**kw):
    d = {"track":"T07","status":"PASS","skipped":[],"errors":[],"checks":{"exact_identity":True}}
    d.update(kw)
    return d

def adapter(d):
    proc = subprocess.CompletedProcess([], 0, json.dumps(d), "")
    with patch.object(runner.subprocess, "run", return_value=proc):
        return runner._run_one_track(source, {}, "T07", runner.TRACK_SPECS[1][1], ["--count", "25"])[2]

def test(label, f):
    try:
        outcome = f()
    except (gv.GateValidationError,RuntimeError,ValueError) as exc:
        return {"case":label,"accepted":False,"reason":str(exc)}
    return {"case":label,"accepted":True,"result":outcome}

cmds={tid:["python3",fname]+args for tid,fname,args in runner.TRACK_SPECS}
bad_cmds=dict(cmds)
bad_cmds["T07"]=["python3","w78_t07_s19_public_batch_gmp.py","--count","1","--unused","25"]
results=[
    test("explicit_failed_check",lambda:adapter(record(checks={"exact_identity":False}))),
    test("missing_required_field",lambda:adapter({k:v for k,v in record().items() if k!="errors"})),
    test("irrelevant_only_check_and_no_measured_count",lambda:adapter(record(checks={"unrelated":True}))),
    test("zero_completed_batch",lambda:adapter(record(batch_verified_count=0))),
    test("nonadjacent_flag_value",lambda:gv.validate_release_mode_contract(list(cmds),[],gv.EXPECTED_TRACKS,bad_cmds,runner.REQUIRED_W78_RELEASE_FLAGS)),
    test("duplicate_executed_track",lambda:gv.validate_release_mode_contract(list(cmds)+["T07"],[],gv.EXPECTED_TRACKS,cmds,runner.REQUIRED_W78_RELEASE_FLAGS)),
]
print(json.dumps({"scope":"local mocked release-contract consistency; no actual track execution","results":results},indent=2,sort_keys=True))
