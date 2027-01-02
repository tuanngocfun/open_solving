#!/usr/bin/env python3
"""Replay stock W97 CEGAR primitives with an external walltime budget and retained witnesses."""
import argparse,json,random,time,sys,math
p=argparse.ArgumentParser()
p.add_argument("source")
p.add_argument("period",type=int)
p.add_argument("--budget",type=float,default=118.0)
p.add_argument("--seed-size",type=int,default=30)
p.add_argument("--seed",type=int,default=2026097)
a=p.parse_args()
sys.path.insert(0,a.source)
import w97_m2_cegar_harness as h
import w97_canonical_cnf_builder as c
import w97_m1_arithmetic_freeze as m
import ortools
def emit(x): print(json.dumps(x,sort_keys=True),flush=True)
def req(ok,msg):
    if not ok: raise RuntimeError(msg)
t0=time.monotonic()
arith=m.build_frozen_arithmetic(a.period)
primes=arith["primes"]
S=set(h.generate_deterministic_seed(a.period,a.seed_size,a.seed))
rng=random.Random(a.seed+a.period)
emit({"event":"start","period":a.period,"seed":a.seed,"seed_size":len(S),"initial_points":sorted(S),"ortools":ortools.__version__,"primes":primes,"budget_seconds":a.budget})
step=0
reason="budget_reached"
while time.monotonic()-t0<a.budget:
    b=c.build_canonical_cnf(a.period,sorted(S),arith["prime_records"],method="A")
    st,chosen=h.solve_step_portable(b)
    if st!="SAT" or chosen is None:
        reason="solver_"+st
        emit({"event":"terminal_solver_status","status":st,"proof_not_certified":True})
        break
    ok,err,crt=c.verify_sat_witness_crt(a.period,sorted(S),primes,chosen)
    req(ok and crt is not None,err)
    req(all(crt%q==chosen.get(q,0) for q in primes),"CRT congruence failure")
    # Independent direct arithmetic check, not shared residue_method_a.
    def iscovered(pt):
        x,y=pt
        return any((crt%q*pow(2,x,q)*pow(3,y,q)+1)%q==0 for q in primes)
    req(all(iscovered(pt) for pt in S),"independent witness incomplete")
    ce=h.find_uncovered_point(a.period,primes,chosen,S,rng)
    if ce is None:
        reason="probe_cap_no_counterexample"
        break
    req(ce not in S and all(0<=v<a.period for v in ce),"invalid added point")
    req(not iscovered(ce),"independent counterexample was covered")
    emit({"event":"verified_step","step":step,"point_count":len(S),"vars":b["manifest"]["num_vars"],"pos_clauses":b["manifest"]["num_pos_clauses"],"amo_clauses":b["manifest"]["num_amo_clauses"],"cnf_sha256":b["manifest"]["cnf_sha256"],"chosen":chosen,"crt_m":str(crt),"added":ce,"elapsed_seconds":round(time.monotonic()-t0,4)})
    S.add(ce)
    step+=1
    del b
emit({"event":"finish","outcome":reason,"elapsed_seconds":round(time.monotonic()-t0,4),"steps":step,"final_point_count":len(S),"full_grid_excluded_certified":False})
