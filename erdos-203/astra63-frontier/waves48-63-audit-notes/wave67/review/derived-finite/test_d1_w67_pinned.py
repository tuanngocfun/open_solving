#!/usr/bin/env python3
"""Regression cases for the scoped D1 verifier's mathematical checks."""
import csv
import sys
from pathlib import Path
import verify_d1_w67_pinned as v
def need(ok,msg):
    if not ok: raise RuntimeError(msg)
def reject(name,fn):
    try: fn()
    except ValueError:
        print("PASS REJECT",name)
        return
    raise RuntimeError("accepted "+name)
def main(kfile,table):
    v.verify_pin(kfile,v.KNOWN_SHA)
    with kfile.open() as f:
        k={int(r["L"]):(r["known_sum_ceil"],r["saving"]) for r in csv.DictReader(f,delimiter="\t")}
    valid=table.read_text().splitlines()[1].split("\t")
    v.verify_header_and_known(valid,k)
    print("PASS actual pinned row preflight")
    need(v.prime_exact(5670547) and not v.prime_exact(1105),"prime test")
    print("PASS exact prime check")
    # Product of two primes >5M exceeds the narrow 110M domain; any
    # in-domain composite is checked separately (the old L48 gap).
    def mutate(index,value):
        r=valid[:];r[index]=value;return r
    reject("changed known",lambda:v.verify_header_and_known(mutate(1,"0"),k))
    reject("changed saving",lambda:v.verify_header_and_known(mutate(2,"0"),k))
    reject("unexpected period",lambda:v.verify_header_and_known(mutate(0,"48"),k))
    reject("historical legacy d1_7 row",lambda:v.verify_header_and_known(valid[:7],k))
    reject("contradictory verdict",lambda:v.verify_header_and_known(mutate(13,"CLOSED_FREE_EQ_1"),k))
    reject("residual composite",lambda:v.verify_header_and_known(mutate(8,"5000005"),k))
    reject("residual outside scoped proof",lambda:v.verify_header_and_known(mutate(8,"120000001"),k))
    print("9/9 PASS, scoped D1 proof preflight")
if __name__=="__main__":
    if len(sys.argv)!=3: raise SystemExit("usage: test_d1_w67_pinned.py known.tsv corrected.tsv")
    main(Path(sys.argv[1]),Path(sys.argv[2]))
