#!/usr/bin/env python3
"""Regenerate W66 cache schema from the exact pinned 511-pair census.

Historical status tags are not certified geometric conclusions (Wave66 correction).
The candidate census TSV is a pinned input, not a proof of exhaustive bad primes.
"""
import csv
import hashlib
import importlib.util
import json
import sys
from pathlib import Path

CENSUS_PIN="0ea5664dec039c12066d259d2839e90655760567fc88c73aa9ce50508b7fad15"
CHECKER_PIN="69e502a9421bd3ee49f93fc7ab90af40e154787abad5921e55d15cc5145569cd"

def require(c,m):
    if not c:
        raise ValueError(m)

def main():
    require(len(sys.argv)==4,"Usage: rebuild_historical_cache.py census.tsv pinned_checker.py output.json")
    census,checker,out=map(Path,sys.argv[1:])
    require(hashlib.sha256(census.read_bytes()).hexdigest()==CENSUS_PIN,"census hash mismatch")
    require(hashlib.sha256(checker.read_bytes()).hexdigest()==CHECKER_PIN,"checker hash mismatch")
    spec=importlib.util.spec_from_file_location("h3",checker)
    h=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(h)
    with census.open() as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    tested=[]
    live=[]
    for row in rows:
        idx,a,b,c,d,q,m=(int(row[k]) for k in ("row","a","b","c","d","q","m"))
        status,det=h.test_fq_w2_to_w6(a,b,c,d,m,q)
        require(status==row["orig_status"],f"historical status mismatch: {idx} {q} {m}")
        entry=[idx,[a,b,c,d],q,m,status,det]
        tested.append(entry)
        if not status.startswith("W"):
            live.append(entry)
    require(len(tested)==511 and len(live)==218, "historical counts mismatch")
    data={"tested":tested,"live":live}
    material=(json.dumps(data,ensure_ascii=True,separators=(",",":"),sort_keys=True)+"\n").encode("utf-8")
    out.write_bytes(material)
    print("PASS: regenerated actual W66-format cache from all 511 pinned rows; historical status match, 218 LIVE")
    print("cache_sha256",hashlib.sha256(material).hexdigest())

if __name__=="__main__":
    main()
