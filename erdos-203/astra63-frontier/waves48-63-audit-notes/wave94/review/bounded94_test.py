#!/usr/bin/env python3
"""Pinned artifact mode regression: python -B bounded94_test.py WAVES ARTIFACTS."""
from pathlib import Path
import json
import shutil
import subprocess
import sys
import tempfile

waves, artifacts=map(Path,sys.argv[1:])
driver=Path(__file__).with_name("bounded94.py")
files=["join.json","fold.tsv","batch.tsv","census.tsv","direction.json"]
def require(x,label):
    if not x: raise ValueError(label)
with tempfile.TemporaryDirectory(prefix="bounded94-test-") as td:
    d=Path(td)
    for f in files:
        shutil.copyfile(artifacts/f,d/f)
    def invoke():
        return subprocess.run([sys.executable,"-B",str(driver),str(waves),"--check-artifacts",str(d)],capture_output=True,text=True)
    p=invoke()
    require(p.returncode==0 and "PINNED_ARTIFACTS_ONLY_NOT_FRESH" in p.stdout,"clean artifact failure")
    print("PASS existing artifacts (not fresh)")
    for f in files:
        path=d/f
        original=path.read_bytes()
        if f=="join.json":
            j=json.loads(original)
            j["counts"]["finite_union"]+=1
            mutated=json.dumps(j).encode()
        elif f=="direction.json":
            j=json.loads(original)
            j["rows"][0]["bound"]="1"
            mutated=json.dumps(j).encode()
        else:
            mutated=original+b"1\t1\n"
        path.write_bytes(mutated)
        p=invoke()
        require(p.returncode==1 and "digest mismatch" in p.stderr,f)
        path.write_bytes(original)
        print("REJECT",f)
