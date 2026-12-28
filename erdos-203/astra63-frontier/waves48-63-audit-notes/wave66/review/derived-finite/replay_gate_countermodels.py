#!/usr/bin/env python3
"""Regression countermodels for the archival Wave66 sample gate.
PASS here means a known insufficiency was reproduced, not validation of a proof.
No on-disk fixtures are modified.
"""
import argparse
import csv
from pathlib import Path
import subprocess
import sys

def need(cond,msg):
    if not cond:
        raise ValueError(msg)

def run(script,label,args,data,needle):
    p=subprocess.run([sys.executable,"-B","-O",str(script),*args],input=data,text=True,capture_output=True)
    need(p.returncode==0 and needle in p.stdout,f"{label}: did not reproduce expected acceptance: {p.stderr}")
    print(label,"KNOWN_BAD_ACCEPTANCE",p.returncode,flush=True)
    print(p.stdout.strip(),flush=True)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--wave66",type=Path,required=True)
    a=ap.parse_args()
    script=a.wave66/"02_issue3_replay_and_s18/replay_finite_certificate_w66.py"
    sb=(a.wave66/"04_dir2_s20_100_200/s20_sb_w66_batch2_100_200.tsv").read_text().splitlines()[1].split("\t")
    need(sb[0]=="11015280" and int(sb[-1],16)>1,"fixture identity")
    forge=list(sb)
    forge[1:7]=["1","0","0","0","0","0"]
    forge[-1]="1"
    table="FORGED_HEADER\n"+"\t".join(forge)+"\n"
    d1=list(csv.DictReader((a.wave66/"03_dir1_2m_2p5m_14col/gl_2M_2p5M_w66_250_raw.tsv").open(),delimiter="\t"))
    chosen=next(x for x in d1 if x["status"]=="FREE_GT_1")
    chosen["known_sum_ceil"]="1000000000001";chosen["saving"]="0"
    d1_bad="FORGED_HEADER\n"+"\t".join(chosen.values())+"\n"
    run(script,"NO_TRACK",[],"","0/0 PASS")
    run(script,"ZERO_SAMPLE",["--track","S20:stage_b:/dev/stdin","--per-track","0"],"FORGED_HEADER\n","0/0 PASS")
    run(script,"REAL_S20_FORGED_G_AND_DENSITY_DUPLICATE",["--track","S20:stage_b:/dev/stdin","--per-track","2"],table+"\t".join(forge)+"\n","2/2 PASS")
    run(script,"REAL_D1_GT1_KNOWN_BOUND_GT_1",["--track","D1:d1_7:/dev/stdin","--per-track","1"],d1_bad,"1/1 PASS")
    print("4/4 archived gate insufficiencies reproduced")
if __name__=="__main__":
    main()
