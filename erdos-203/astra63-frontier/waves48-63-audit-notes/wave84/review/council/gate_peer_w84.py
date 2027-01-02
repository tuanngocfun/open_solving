#!/usr/bin/env python3
"""Reconcile retained W84 artifacts without rerunning expensive gates.

Usage: python3 -B -O gate_peer_w84.py REVIEW_DIR [--require-unified]
The optional unified result is read only if present. Static PASS is never
reported as a combined/standalone execution PASS.
"""
import argparse, hashlib, json, math
from fractions import Fraction as F
from pathlib import Path

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

def load(base, name):
    return json.loads((base / name).read_text())

def main():
    p = argparse.ArgumentParser()
    p.add_argument("review", type=Path)
    p.add_argument("--require-unified", action="store_true")
    a = p.parse_args()
    b = a.review
    head = "9bc26314f58b79f950fc30ef8277b8be8708ad64"
    static = load(b,"preflight_static.json")
    pins=load(b,"gate/independent_pins.json")
    require(static["status"]=="PASS" and not static["errors"] and "unified_gate" not in static, "static scope")
    require(static["head"]==pins["pinned_head"]==head, "head")
    require(static["pins_verified"]==static["pins_total"]==pins["git_and_worktree_pins"]==766, "pins")
    require(static["payload_hashes_verified"]==14 and static["zip_entries"]==15 and static["neg_tests_total"]==static["neg_tests_rejected"]==17, "archive")
    require("unified_gate_failed:rc=1:" in (b/"first_preflight_failure.log").read_text(),"failure log")
    fresh=load(b,"ge100/independent.json")
    rows=fresh["certified_rows"]
    promotions=fresh["promoted_full_G"]
    require(len(rows)==23 and len(promotions)==2,"independent row counts")
    by_id={}
    for r in rows+promotions:
        L=r["L"]; fs=r["factors"]; fdict={q:(e,v) for q,e,v in fs}
        require(L not in by_id and len(fs)==len(fdict),"duplicate")
        by_id[L]=r
        require(math.prod(q**v for q,e,v in fs)==int(r["gcd_hex"],16),"product")
        require(int(r["gcd_hex"],16).bit_length()==r["gcd_bits"],"bits")
        small={q:e for q,e,v in fs if q<=22000000}
        mass=sum((F(1,e) for e in small.values()),F(0))
        used=set(); charge=F(0)
        for q,e,s,f in r["matched_pairs"]:
            require(q!=s and q not in used and s not in used and small[q]==e and small[s]==f,"pair support")
            used.update((q,s));charge+=F(1,e*f)
        require(mass==F(r["mass"]) and charge==F(r["charge"]),"mass/charge")
        R=math.prod(q**v for q,e,v in fs if q>22000000)
        require(R==int(r["residual_hex"],16),"residual")
        require(F(r["ap_upper_bound"])==mass-charge+F(r["ap_tail"])<1,"AP net")
        if r["exact_bound"] is not None:
            require(F(r["exact_bound"])==mass-charge+F(r["tail"])<1,"certified net")
    provenance=load(b,"provenance/independent_provenance.json")["pilot_and_batch10_ID_join"]
    old=set(provenance["pilot_ids"]+provenance["batch10_ids"]);new=set(provenance["batch84_ids"])
    require(len(old)==13 and len(new)==10 and not old&new and old|new=={r["L"] for r in rows},"23 IDs")
    require(provenance["combined"]==23 and provenance["remaining"]==534 and len(by_id)==25,"separate 25 IDs")
    require({r["L"] for r in promotions}=={10805760,10783080},"promoted candidates")
    require(all(int(r["residual_hex"],16)==1 for r in promotions),"promoted residual")
    bridge=load(b,"bridge/independent_bridge.json")["by_q"]
    source2=load(b,"bridge/t02_live.json")
    for k in (500,1000):
        for q,r in bridge.items():
            c=r["cutoffs"][str(k)];s=source2["cutoff_k"+str(k)][q]
            require(s["minimum_prime_count"]==c["total"],"bridge total")
            for direction,d in c["directions"].items():
                e=s["directions"][direction]
                require(e["minimum_prime_count"]==d["bound"] and F(e["delta_fraction"])==F(d["delta"]),"bridge direction")
    source3=load(b,"crt/t03_live.json")["part_b_two_moduli_crt_census"]["pairs"]
    for key,c in load(b,"crt/census_peer.json")["pairs"].items():
        s=source3[key]
        require(s["primes_with_q1q2_div_ep"]==c["n"] and s["distinct_slope_pairs_seen"]==c["slope_pairs"],"CRT census")
        require(s["in_template_count"]==len(c["template"]) and s["diagonal_template_count"]==c["diagonal"] and s["offdiagonal_template_count"]==c["off_diagonal"],"CRT counts")
        for src,peer in (("all","all"),("in_template","in_template"),("diagonal","diagonal"),("offdiagonal","offdiagonal")):
            require(F(s["mass_"+src+"_sum_1_over_ep"])==F(c["exact_mass"][peer]),"CRT mass")
    r={"status":"PASS","static_pins":766,"static_payloads":14,"static_negative_controls":17,"first_outer_dispatch":"FAIL_RC1_CAUSE_NOT_RETAINED","independent_union":25,"outside_25_pilot":532,"source_union":23,"outside_23_pilot":534,"bridge_direction_results":32,"crt_prime_occurrences":sum(v["primes_with_q1q2_div_ep"] for v in source3.values()),"unified_replay_status":"NOT_PRESENT"}
    u=b/"unified_replay.json"
    if not u.is_file():
        require(not a.require_unified,"missing standalone unified replay")
    else:
        v=json.loads(u.read_text());r["unified_replay_status"]=v["status"];r["unified_errors"]=v["errors"]
        if v["status"]=="PASS":
            expected={"T01":12,"T02":9,"T03":11,"T04":10,"T05":9,"T06":8,"T07":7,"T08":8,"T09":7}
            require(v["repo_head"]==head and v["gate_label"]=="W84_UNIFIED_GATE_AUDIT_ALL_TRACKS" and not v["errors"],"unified metadata")
            require(v["executed_tracks"]==list(expected) and set(v["tracks"])==set(expected) and v["tracks_passed"]==v["tracks_total"]==9,"executed tracks")
            for tid,cnt in expected.items():
                t=v["tracks"][tid]
                require(t["track"]==tid and t["status"]=="PASS" and not t["skipped"] and not t["errors"] and len(t["checks"])==cnt and all(x is True for x in t["checks"].values()),tid+" actual checks")
            require(sum(expected.values())==v["total_checks_passed"]==81,"actual check total")
            t01=v["tracks"]["T01"]
            for group,ids in (("prior_13_reverification",old),("w84_batch10_results",new)):
                rs=t01[group]
                require(len(rs)==len(ids) and {x["id"] for x in rs}==ids,"actual source IDs")
                for d in rs:
                    c=by_id[d["id"]]
                    require(d["gcd_bits"]==c["gcd_bits"] and d["gcd_sha256"]==hashlib.sha256(c["gcd_hex"].encode()).hexdigest(),"actual GCD digest")
                    require(F(d["exact_bound"])==F(c["exact_bound"]) and F(d["conservative_ap_bound"])==F(c["ap_upper_bound"]),"actual bound")
                    require(F(d["additive_mass"])==F(c["mass"]) and F(d["matching_charge"])==F(c["charge"]) and F(d["tail_bound_failclosed"])==F(c["tail"]),"actual arithmetic")
            require(v["cross_track_reconciliation"]=={"ge100_total_reconciled":557,"ge100_excluded_reconciled":23,"ge100_open_reconciled":534},"source count cross-track")
            require(v["tracks"]["T08"]["neg_tests_total"]==v["tracks"]["T08"]["neg_tests_rejected"]==162,"actual T08 controls")
            require(v["tracks"]["T07"]["cert_schema"]["negative_schema_tests_rejected"]==24,"actual T07 controls")
            r.update({"unified_tracks":9,"unified_checks":81,"actual_source_rows_reconciled":23,"unified_elapsed_ms":v["elapsed_ms"]})
        elif a.require_unified:
            raise ValueError("standalone unified replay failed: "+str(v["errors"]))
    print(json.dumps(r,indent=2,sort_keys=True))
if __name__=="__main__":
    main()
