#!/usr/bin/env python3
"""
Wave 42 Phase-1 Specialist W42-S7:
Zero-Blowup Core Classification (M_1=180 vs M_1=360) + Upgraded Joint Engine Benchmarks.
Exact integers and fractions.Fraction, safe under python3 -B -O, zero bare asserts.
"""
import argparse
import math
import sys
import time
from fractions import Fraction as F

sys.path.insert(0, "/working_dir/c_39460fd2459116fe")
from w41_s4_joint import (
    load_gcd,
    extract_factorfree_state,
    run_joint_core,
)

BENCHMARKS = [
    (1081080000, "/working_dir/c_0e8738e55bd2767e/g_1081m.txt"),
    (1470268800, "/working_dir/c_2e4e004295f7472d/g_1470m.txt"),
    (2162160000, "/working_dir/c_60c2779fa0afe659/g_2162m.txt"),
]

CORE_DEFS = {
    "C8": {5, 7, 11, 13, 19, 23, 31, 37},                  # M=[180, 11]
    "C10": {5, 7, 11, 13, 19, 23, 31, 37, 61, 73},         # M=[180, 11]
    "C8_41": {5, 7, 11, 13, 19, 23, 31, 37, 41},           # M=[360, 11]
    "C8_41_73": {5, 7, 11, 13, 19, 23, 31, 37, 41, 73},    # M=[360, 11]
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cuts", type=str, default="1000,5000")
    ap.add_argument("--cores", type=str, default="C10")
    ap.add_argument("--only-L", type=int, default=0)
    args = ap.parse_args()

    cuts = [int(x) for x in args.cuts.split(",") if x.strip()]
    cores = [x.strip() for x in args.cores.split(",") if x.strip()]
    targets = [b for b in BENCHMARKS if not args.only_L or b[0] == args.only_L]

    for L, gpath in targets:
        G = load_gcd(gpath, L)
        for cut in cuts:
            t_ex = time.monotonic()
            rows, prim = extract_factorfree_state(L, G, cut)
            dt_ex = time.monotonic() - t_ex
            print(
                f"\n==================== L = {L:,} | cut = {cut} | known = {len(rows)} | "
                f"G_bits = {G.bit_length()} | extract = {dt_ex:.2f}s ====================",
                flush=True,
            )
            for cname in cores:
                res = run_joint_core(L, G, rows, prim, CORE_DEFS[cname], cut, label=cname)
                print(
                    f"  [{cname} M={res['M_parts']}] "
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
                    f"    Residual: W38={float(res['res_w38']):.6f} | "
                    f"CoreAware={float(res['res_core']):.6f} | "
                    f"min={float(res['res_min']):.6f} (imp_orders={res['improved_orders']})",
                    flush=True,
                )
                print(
                    f"    known_tc={float(res['known_tc']):.6f} | "
                    f"known_exact={float(res['known_exact']):.6f} | "
                    f"gain_exact={float(res['gain_exact']):.6f}",
                    flush=True,
                )
                print(
                    f"    TOTAL JOINT (FULL) = {float(res['tot_joint_full']):.6f} "
                    f"({res['tot_joint_full']}) | margin={float(F(1) - res['tot_joint_full']):.6f}",
                    flush=True,
                )


if __name__ == "__main__":
    main()
