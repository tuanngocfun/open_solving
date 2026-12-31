"""Capture a bounded W98 run and replay its arithmetic witnesses independently."""
import argparse, hashlib, json, math, pathlib, sys, time
p=argparse.ArgumentParser()
p.add_argument("incoming",type=pathlib.Path)
p.add_argument("period",type=int)
p.add_argument("out",type=pathlib.Path)
p.add_argument("--budget",type=float,default=20)
a=p.parse_args()
sys.path.insert(0,str(a.incoming.resolve()))
import w98_decoupled_cegar_harness as h
import w98_compact_amo_binder as b
orig_witness=b.verify_sat_witness_crt
orig_point=h._verify_point_uncovered_by_crt
rows=[]
def record_witness(period,points,primes,chosen):
    ans=orig_witness(period,points,primes,chosen)
    rows.append({"points":[list(x) for x in points],"primes":list(primes),"chosen":dict(chosen),"crt_m":ans[2],"uncovered":None})
    return ans
def record_point(point,primes,crt_m):
    ans=orig_point(point,primes,crt_m)
    rows[-1]["uncovered"]=list(point)
    return ans
b.verify_sat_witness_crt=record_witness
h._verify_point_uncovered_by_crt=record_point
t=time.monotonic()
res=h.run_decoupled_cegar(a.period,a.budget)
elapsed=time.monotonic()-t
# Independent modular arithmetic check: no binder or harness computations here.
checks=0
last=None
for row in rows:
    pts=[tuple(x) for x in row["points"]]; primes=row["primes"]; chosen=row["chosen"]; m=row["crt_m"]
    if len(set(primes))!=len(primes) or any(not (0<=r<q) or m%q!=r for q,r in chosen.items()):
        raise ValueError("CRT check")
    if set(primes)!=set(chosen) or not all(any((m*pow(2,x,q)*pow(3,y,q)+1)%q==0 for q in primes) for x,y in pts):
        raise ValueError("coverage")
    if len(set(pts))!=len(pts) or any(not (0<=x<a.period and 0<=y<a.period) for x,y in pts):
        raise ValueError("point domain")
    if last is not None and last!=pts: raise ValueError("trace continuity")
    checks+=len(pts)
    if row["uncovered"] is not None:
        x,y=row["uncovered"]
        if (x,y) in pts or not(0<=x<a.period and 0<=y<a.period) or any((m*pow(2,x,q)*pow(3,y,q)+1)%q==0 for q in primes):
            raise ValueError("uncovered check")
        last=pts+[(x,y)]
    else: last=pts
if len(rows)!=res["verified_sat_witnesses"]: raise ValueError("trace total")
if sum(r["uncovered"] is not None for r in rows)!=res["verified_uncovered_points"]: raise ValueError("counterexample total")
if last is not None:
    pts=sorted(last)
    if len(pts)!=res["final_point_count"] or hashlib.sha256(json.dumps(pts,separators=(",",":"),sort_keys=True).encode()).hexdigest()!=res["terminal_points_sha256"]: raise ValueError("terminal digest")
    cnts=[len({(-pow(pow(2,x,q)*pow(3,y,q)%q,-1,q))%q for x,y in pts}) for q in rows[0]["primes"]]
    sizes=res["terminal_encoding_sizes"]
    if any(s["primary_vars"]!=sum(cnts) or s["total_clauses"]!=len(pts)+s["amo_clauses"] for s in sizes.values()): raise ValueError("sizes")
    if sizes["pairwise"]["amo_clauses"]!=sum(v*(v-1)//2 for v in cnts): raise ValueError("pairwise sizes")
# Compress repeated point prefix: retain initial set, then each uncovered point plus witness.
initial=rows[0]["points"] if rows else []
primes=rows[0]["primes"] if rows else []
compact=[{"m":str(row["crt_m"]),"residues":[row["chosen"][q] for q in primes],"added":row["uncovered"]} for row in rows]
a.out.write_text(json.dumps({"run":res,"wall_with_capture":round(elapsed,5),"independent_checks":{"coverage_points":checks,"sat_rows":len(rows),"uncovered":sum(r["uncovered"] is not None for r in rows),"terminal_digest":bool(last)},"initial_points":initial,"primes":primes,"trace":compact},separators=(",",":"),sort_keys=True)+"\n")
print(json.dumps({"run":res,"coverage_checks":checks,"trace_rows":len(rows)},indent=2))
