#!/usr/bin/env python3
"""Reproduce a bounded, fresh 20-row strict producer replay on public W70 targets only."""
import argparse,csv,hashlib,io,runpy,subprocess,tempfile,zipfile
from pathlib import Path

def require(ok,message):
    if not ok:raise RuntimeError(message)

def rows(b):return list(csv.DictReader(io.StringIO(b.decode()),delimiter="\t"))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--w64",required=True,type=Path)
    p.add_argument("--w70-track04",required=True,type=Path)
    p.add_argument("--producer",required=True,type=Path)
    a=p.parse_args()
    mod=runpy.run_path(str(a.w70_track04/"run_w70_s18_complete_in95_and_gmp_stage_b.py"))
    require(hashlib.sha256(a.producer.read_bytes()).hexdigest()=="e4bb272577eb40f7f3f8e8c7c3776b8e4ea5a3dfb37bfa6cdee02ca2b6840ce1","producer pin mismatch")
    with zipfile.ZipFile(a.w64) as z:
        target=z.read("wave_64/w64_s3/replay_inputs/s18_in95_100.txt")
    require(hashlib.sha256(target).hexdigest()=="5b0aa81ce0b1e36f4a964a427f271656425f379149255a60b815bb0d587ea2bb","target pin mismatch")
    with tempfile.TemporaryDirectory(prefix="wave70_audit_") as td:
        t=Path(td);inp=t/"in95.txt";inp.write_bytes(target)
        gen=t/"cnt.cpp";gen.write_text(mod["CNT_E_GEN_CPP"]);gexe=t/"cnt";census=t/"cnt.txt";prod=t/"prod";out=t/"stage_b_output.tsv"
        subprocess.run(["g++","-O3","-std=c++17",str(gen),"-o",str(gexe)],check=True)
        subprocess.run([str(gexe),str(census)],check=True)
        require(hashlib.sha256(census.read_bytes()).hexdigest()=="e3c4728f680416e5a9ec5d8d2f86466c1454c7d14204075ea24778c4e789e893","fresh census mismatch")
        print("fresh census hash exact",flush=True)
        subprocess.run(["g++","-O3","-std=c++17",str(a.producer),"-o",str(prod),"-lgmpxx","-lgmp"],check=True)
        subprocess.run([str(prod),"--unit-test"],check=True)
        subprocess.run([str(prod),str(inp),str(out),"60","20",str(census)],check=True)
        rr=rows(out.read_bytes());expected=rows((a.w70_track04/"s18_regen_in95_60_187_w70.tsv").read_bytes())[:20]
        fields=("L","bits","nz","tcap","qS","qR","qTot","closed","G_hex")
        require(len(rr)==20 and all(all(r[f]==q[f] for f in fields) for r,q in zip(rr,expected)),"fresh producer mismatch")
        print("FRESH PRODUCER REPLAY PASS: 20/20 rows 180/180 fields",rr[0]["L"],rr[-1]["L"])
if __name__=="__main__":main()
