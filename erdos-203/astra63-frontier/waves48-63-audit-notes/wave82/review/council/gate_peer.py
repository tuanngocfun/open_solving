"""Reconcile recorded successful Wave 82 execution (not a proof checker)."""
import json
from pathlib import Path
from fractions import Fraction

def check(ok, why):
    if not ok:
        raise ValueError(why)

def main():
    p = json.loads((Path(__file__).resolve().parent.parent / "preflight.json").read_text())
    g = p["unified_gate"]
    tracks = g["tracks"]
    expected = ["T%02d" % x for x in range(1,10)]
    check(list(tracks) == g["executed_tracks"] == expected, "track inventory")
    check(g["tracks_total"] == g["tracks_passed"] == len(tracks) == 9, "track count")
    check(p["status"] == g["status"] == "PASS", "status")
    check(g["repo_head"] == p["head"] == "914d2112fdab9a8c60398037a4931aeabf639b46", "baseline")
    check(p["pins_total"] == p["pins_verified"] == 577, "pin count")
    check(p["zip_entries"] == p["payload_hashes_verified"]+1 == 15, "archive payload count")
    check(g["errors"] == [], "outer errors")
    counts={}
    for k,v in tracks.items():
        check(v["status"] == "PASS", k)
        check(all(x is True for x in v["checks"].values()), k+" checks")
        check(v.get("errors",[]) == [] and v.get("skipped",[]) == [], k+" reported errors/skips")
        counts[k] = len(v["checks"])
    check(sum(counts.values()) == g["total_checks_passed"] == 103, "total checks")
    for k,v in tracks["T03"]["overlap_pilots"].items():
        raw = Fraction(v["additive_sum"]["fraction"])
        tail = Fraction(v["certified_omitted_tail"]["certified_all_divisor_tail_bound"]["fraction"])
        for method in ["coprime_order_baseline","exact_2d_crt_pilot"]:
            a = v[method]
            overlaps = sum((Fraction(m["overlap"]) for m in a["matched_pairs"]),Fraction(0))
            check(overlaps == Fraction(a["pairwise_overlap_charge"]["fraction"]),k+" charge")
            check(raw-overlaps == Fraction(a["known_only_net_upper_bound"]["fraction"]) < 1,k+" known net")
            check(raw-overlaps+tail >= 1,k+" original full tail remains >=1")
    check(tracks["T08"]["neg_tests_total"] == tracks["T08"]["neg_tests_rejected"] == 134,"mock count")
    check(tracks["T08"]["positive_controls_accepted"] == 9, "positive controls")
    check(tracks["T09"]["negative_schema_tests_rejected"] == len(tracks["T09"]["negative_schema_tests"]) == 24, "schema mocks")
    print(json.dumps({"status":"PASS","counts":counts,"sum":sum(counts.values()),"pins":p["pins_verified"],"archive_negatives":p["neg_tests_rejected"],"mock_negatives":tracks["T08"]["neg_tests_rejected"],"schema_negatives":tracks["T09"]["negative_schema_tests_rejected"]}, indent=2))
if __name__=="__main__":
    main()
