#!/usr/bin/env python3
"""Narrow independent verifier: the 250 W66 D1 rows, no generic closure claim.

Requires the original W67 engine by SHA, W66 immutable known/saving input,
and a corrected strict 14-column table. All residual primes in this historical
batch are <110 million; trial division is exact and cheap. Reject other ranges.
Legacy D1_7 is diagnostic only and not an accepted input to this verifier.
"""
import argparse
import csv
import hashlib
import importlib.util
import math
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction

ENGINE_SHA="740d1c3f715327faad7121fa7223b81be416cfb9f41bf7210a9922ae2e9e39d6"
KNOWN_SHA="52d6329063129985f45be42b182a0f49281ec727be385189f0fda51e5aac0e2c"
CUTOFF=5_000_000
MAX_RESIDUAL=110_000_000
def need(ok,msg):
    if not ok: raise ValueError(msg)
def verify_pin(path,expected):
    need(hashlib.sha256(path.read_bytes()).hexdigest()==expected,f"pin mismatch: {path.name}")
def load_engine(path):
    verify_pin(path,ENGINE_SHA)
    spec=importlib.util.spec_from_file_location("wave67_engine_pinned",path)
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module
def prime_exact(p):
    if not 2<=p<MAX_RESIDUAL: return False
    if p%2==0: return p==2
    return all(p%d for d in range(3,math.isqrt(p)+1,2))
def verify_header_and_known(row,known):
    need(len(row)==14,"not strict 14-column D1 format")
    L=int(row[0])
    need(L in known,"unexpected D1 period")
    need((row[1],row[2])==known[L],"pinned known/saving mismatch")
    need(row[4] in ("FREE_EQ_1","FREE_GT_1"),"bad D1 status")
    need(row[13]=={"FREE_EQ_1":"CLOSED_FREE_EQ_1","FREE_GT_1":"CLOSED_GT1_FACTORED"}[row[4]],"status/verdict mismatch")
    if row[4]=="FREE_GT_1":
        factors=[int(p) for p in row[8].split("*")]
        need(all(CUTOFF<p<MAX_RESIDUAL and prime_exact(p) for p in factors),"composite or unsupported residual")
    need(Fraction(row[3])==Fraction(int(row[1])-int(row[2]),10**12),"known arithmetic mismatch")
def init_worker(engine_path):
    global eng,ctx,primes
    eng=load_engine(Path(engine_path))
    ctx=eng.GmpContext()
    primes=eng.build_primes_upto(CUTOFF)
def replay_row(row):
    return eng.verify_d1_14_row(ctx,row,CUTOFF,primes,False)
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--engine",type=Path,required=True)
    ap.add_argument("--known",type=Path,required=True)
    ap.add_argument("--corrected",type=Path,required=True)
    ap.add_argument("--workers",type=int,default=2)
    ap.add_argument("--per-track",type=int,default=250)
    args=ap.parse_args()
    need(1<=args.workers<=4 and 1<=args.per_track<=250,"bad worker/sample count")
    engine=load_engine(args.engine)
    verify_pin(args.known,KNOWN_SHA)
    with args.known.open() as f:
        krows=list(csv.DictReader(f,delimiter="\t"))
    known={int(r["L"]):(r["known_sum_ceil"],r["saving"]) for r in krows}
    need(len(krows)==len(known)==250,"expected unique historical 250-row known table")
    rows=engine.parse_track_file("W66", "d1_14", str(args.corrected))
    need(len(rows)==250 and set(int(r[0]) for r in rows)==set(known),"not exact pinned 250-row period set")
    for r in rows: verify_header_and_known(r,known)
    sample=engine.select_stratified(rows,args.per_track)
    print("Pinned known/saving and period set: 250/250. Exact residual primality and status preflight: 250/250.",flush=True)
    print("Inherited known/saving proof not independently derived by this verifier; historical pin only.",flush=True)
    with ProcessPoolExecutor(max_workers=args.workers,initializer=init_worker,initargs=(str(args.engine),)) as ex:
        results=[]
        for idx,result in enumerate(ex.map(replay_row,sample),1):
            results.append(result)
            if idx%25==0 or idx==len(sample): print(f"exact replay {idx}/{len(sample)}",flush=True)
    worst=max((Fraction(r["correct_bound"]),r["L"]) for r in results)
    print(f"{'FULL_SCOPED_REPLAY' if len(results)==250 else 'SAMPLED_ONLY'}: {len(results)}/250 exact, worst={worst[0]} at L={worst[1]}, Erdos_203=OPEN")
if __name__=="__main__":main()
