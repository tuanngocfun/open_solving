#!/usr/bin/env python3
"""Verify fail-open cases of mutable v20 manifest; all mutations go to temp."""
from pathlib import Path
import copy, hashlib, json, subprocess, sys,tempfile
P=Path
work=P(__file__).resolve().parent
if len(sys.argv)!=2: raise SystemExit("usage: mutate_manifest.py STAGING_DIR")
staging=P(sys.argv[1]).resolve()
base=work.parents[1]/"w20/W20A-09_release_verifier"
old=json.loads((base/"release_manifest_v20.json").read_text())
with tempfile.TemporaryDirectory() as temp:
    folder=P(temp)
    def run(name,data):
        f=folder/'manifest.json';f.write_text(json.dumps(data))
        r=subprocess.run([sys.executable,'-O',str(base/'verify_release_bundle_v20.py'),'--manifest',str(f),'--root',str(staging)],capture_output=True,text=True)
        print(name,r.returncode,r.stdout.splitlines()[-1] if r.stdout else r.stderr)
        return r.returncode
    m=copy.deepcopy(old);m["artifacts"]=m["artifacts"][:1];run("omitted_four_artifacts",m)
    m=copy.deepcopy(old);m["artifacts"][0]["files"]=[];run("unhashed_pathi",m)
    m=copy.deepcopy(old);m["erdos_203_status"]="SOLVED";run("status_solved",m)
    m=copy.deepcopy(old);m["artifacts"].append(copy.deepcopy(m["artifacts"][0]));run("duplicated_pathi_artifact",m)
    # Change one numerical score, and use absolute path with freshly computed hash.
    m=copy.deepcopy(old)
    exp=m["artifacts"][0]["expected"];file=staging/exp["ledger_file"]
    rows=[json.loads(line) for line in file.read_text().splitlines()]
    rows[358]["val_N"]=10**18
    new_ledger=folder/"bad.jsonl";new_ledger.write_text("\n".join(map(json.dumps,rows))+"\n")
    exp["ledger_file"]=str(new_ledger)
    file_record=m["artifacts"][0]["files"][1];file_record["rel_path"]=str(new_ledger);file_record["sha256"]=hashlib.sha256(new_ledger.read_bytes()).hexdigest();file_record["size_bytes"]=new_ledger.stat().st_size
    run("rehashed_failed_score_absolute_path",m)
