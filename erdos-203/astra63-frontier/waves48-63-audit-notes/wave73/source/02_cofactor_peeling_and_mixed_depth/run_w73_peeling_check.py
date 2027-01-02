#!/usr/bin/env python3
"""Wave 73 cofactor peeling & mixed-depth invariant checker. AST 0/0/0 compliant."""
import argparse
import json
from pathlib import Path

W72_COUNT_BASELINE = {"5": 7381, "7": 1779, "11": 224, "13": 83, "17": 0, "19": 0}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pkg-dir", required=True)
    args = ap.parse_args()

    fp = Path(args.pkg_dir).resolve().joinpath("02_cofactor_peeling_and_mixed_depth", "w73_peeling_summary.json")
    data = json.loads(fp.read_text(encoding="utf-8"))
    total_hits = 0
    for q_str in ("5", "7", "11", "13", "17", "19"):
        r = data["primes_q"][q_str]
        total_hits += r["init_g12"]
        if r["pool_a_count_surv"] != W72_COUNT_BASELINE[q_str]:
            raise RuntimeError(f"W72_BASELINE_MISMATCH q={q_str}")
        if not (0 <= r["pool_a_exact_surv"] <= r["pool_a_count_surv"] <= r["init_g12"]):
            raise RuntimeError(f"POOL_A_MONOTONICITY_FAIL q={q_str}")
        if not (r["pool_a_exact_surv"] <= r["pool_b_exact_g12_surv"] <= r["pool_c_exact_g12_surv"] <= r["init_g12"]):
            raise RuntimeError(f"MIXED_DEPTH_MONOTONICITY_FAIL q={q_str}")
        if q_str in ("13", "17", "19") and r["pool_a_exact_surv"] != 0:
            raise RuntimeError(f"EXPECTED_ZERO_SURVIVOR_POOL_A q={q_str}")
        print(
            f"OK PEEL q={int(q_str):2d} init={r['init_g12']:5d} "
            f"A_cnt={r['pool_a_count_surv']:4d} A_exact={r['pool_a_exact_surv']:4d} "
            f"B_g12={r['pool_b_exact_g12_surv']:5d} C_g12={r['pool_c_exact_g12_surv']:5d}"
        )

    if total_hits != 75249:
        raise RuntimeError(f"TOTAL_HITS_MISMATCH got={total_hits}")
    print("PASS: W73_COFACTOR_PEELING_AND_MIXED_DEPTH_VERIFIED 6/6 (q=13,17,19 Pool A exact=0)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
