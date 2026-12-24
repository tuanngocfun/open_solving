#!/usr/bin/env python3
"""
Wave 43 Phase-1 Specialist W43-S5:
Reproducible exact certification script for L = 8,648,640,000 (8.648B)
using W41-S4/W42-S7 Joint Engine (core8_180_joint / core_cmax_joint).
Exact integers and fractions.Fraction only; safe under python3 -B -O; zero bare asserts.
"""
import argparse
import sys
import time
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, "/working_dir/c_39460fd2459116fe")
import w41_s4_joint as w41

# Point at upgraded core_cmax_joint if supported by w41_s4_joint
CORE_CMAX_BIN = Path("/working_dir/c_39460fd2459116fe/core_cmax_joint")
CORE_DEFS = {
    "C10": {5, 7, 11, 13, 19, 23, 31, 37, 61, 73},       # M=[180, 11]
    "C8_41_73": {5, 7, 11, 13, 19, 23, 31, 37, 41, 73},  # M=[360, 11]
}


def need(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--L", type=int, default=8648640000)
    ap.add_argument("--gcd-file", type=str, default="/working_dir/c_60c2779fa0afe659/g_8648m.txt")
    ap.add_argument("--cuts", type=str, default="1000,5000")
    ap.add_argument("--cores", type=str, default="C10,C8_41_73")
    args = ap.parse_args()

    L = args.L
    gpath = Path(args.gcd_file)
    need(gpath.exists(), f"GCD file not found: {gpath}")
    G = w41.load_gcd(gpath, L)
    need(G > 1, "Invalid G")
    print(f"Loaded G_{L:,} ({G.bit_length()} bits) from {gpath}", flush=True)

    cuts = [int(x) for x in args.cuts.split(",") if x.strip()]
    cores = [x.strip() for x in args.cores.split(",") if x.strip()]

    for cut in cuts:
        t_ex = time.monotonic()
        rows, prim = w41.extract_factorfree_state(L, G, cut)
        dt_ex = time.monotonic() - t_ex
        print(
            f"\n==================== L = {L:,} | cut = {cut} | known = {len(rows)} | "
            f"G_bits = {G.bit_length()} | extract = {dt_ex:.2f}s ====================",
            flush=True,
        )
        for cname in cores:
            need(cname in CORE_DEFS, f"Unknown core {cname}")
            res = w41.run_joint_core(L, G, rows, prim, CORE_DEFS[cname], cut, label=cname)
            to_cnt = res.get("timed_out", 0)
            need(to_cnt == 0, f"timed_out={to_cnt} for {cname} cut={cut}")
            tot = res["tot_joint_full"]
            margin = F(1) - tot
            print(
                f"  [{cname} M={res['M_parts']}] timed_out={to_cnt} | "
                f"cv_min={float(res['cv_min']):.6f} ({res['cv_min']}) | "
                f"cv_max={float(res['cv_max']):.6f} ({res['cv_max']})",
                flush=True,
            )
            print(
                f"    queries: single={res['n_single_q']}, pair={res['n_pair_q']} | "
                f"cpp={res['cpp_s']}s, buckets={res['buckets_s']}s, total={res['total_s']}s",
                flush=True,
            )
            print(
                f"    res_w38   = {res['res_w38']} ({float(res['res_w38']):.9f})",
                flush=True,
            )
            print(
                f"    res_core  = {res['res_core']} ({float(res['res_core']):.9f}) | imp_orders={res['improved_orders']}",
                flush=True,
            )
            print(
                f"    known_tc  = {res['known_tc']} ({float(res['known_tc']):.9f}) | "
                f"known_exact = {res['known_exact']} ({float(res['known_exact']):.9f})",
                flush=True,
            )
            print(
                f"    TOTAL_tc_W38ff = {res['tot_tc_w38ff']} ({float(res['tot_tc_w38ff']):.9f})",
                flush=True,
            )
            print(
                f"    TOTAL_JOINT    = {tot} ({float(tot):.9f}) | "
                f"margin = {margin} ({float(margin):.9f}) | EXCLUDED={tot < F(1)}",
                flush=True,
            )


if __name__ == "__main__":
    main()
