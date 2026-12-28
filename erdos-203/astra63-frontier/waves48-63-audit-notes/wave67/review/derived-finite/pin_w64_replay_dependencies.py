#!/usr/bin/env python3
"""Pin historical archive identity and exact replay dependencies (not a full replay)."""
import hashlib
import json
import sys
from pathlib import Path
from zipfile import ZipFile
PIN="8b97000002e34b8475c56a4f8cead1dfb3d6ae3211fdcb2614325e24b017c5a0"
def need(condition,msg):
    if not condition:
        raise ValueError(msg)
def sha(b): return hashlib.sha256(b).hexdigest()
def main(p,out):
    need(sha(p.read_bytes())==PIN,"archive SHA mismatch")
    with ZipFile(p) as z:
        names=z.namelist()
        need(z.testzip() is None and len(names)==len(set(names))==393,"zip CRC/shape")
        expected={}
        for ln in z.read("SHA256SUMS.txt").decode().splitlines():
            h,name=ln.split("  ",1)
            need(name not in expected and len(h)==64,"manifest uniqueness")
            expected[name]=h
        need(set(expected)==set(names)-{"SHA256SUMS.txt"},"manifest complete")
        for name,h in expected.items():
            need(sha(z.read(name))==h,"mismatch "+name)
        prefix="wave_64/w64_s3/replay_inputs/"
        entries=[]
        for ln in z.read(prefix+"REPLAY_INPUTS_SHA256SUMS.txt").decode().splitlines():
            h,n=ln.split("  ",1)
            n=n.split("  #",1)[0]
            name=prefix+n
            b=z.read(name)
            need(sha(b)==h,"replay dependency mismatch "+name)
            entries.append({"path":name,"sha256":h,"bytes":len(b),"lines":len(b.splitlines())})
        need(len(entries)==18,"replay-input count")
        relevant=[]
        for name in sorted(expected):
            if name.startswith(("wave_62/w62_s3_dir2_s17/","wave_62/w62_s5_dir2_s19/","wave_63/w63_s3_s4_S17/","wave_63/w63_s5_S18/","wave_64/w64_s4/","wave_64/w64_s5/")):
                b=z.read(name)
                relevant.append({"path":name,"sha256":expected[name],"bytes":len(b)})
        obj={"archive_name":p.name,"archive_sha256":PIN,"archive_manifest_sha256":sha(z.read("SHA256SUMS.txt")),"archive_verified_file_count":len(expected),"replay_input_dependencies":entries,"relevant_historical_shards_and_ledgers":relevant,"scope":"Archive content verified and pinned; absent original S18 shards are not restored. Presence of a file does not prove all rows independently regenerated."}
        out.write_text(json.dumps(obj,indent=2)+"\n")
        print(f"PIN PASS {len(expected)}/{len(expected)} historical members, {len(entries)}/18 replay inputs and {len(relevant)} relevant materialized metadata records")
if __name__=="__main__":
    if len(sys.argv)!=3: raise SystemExit("usage: pin_w64_replay_dependencies.py W64.zip output.json")
    main(Path(sys.argv[1]),Path(sys.argv[2]))
