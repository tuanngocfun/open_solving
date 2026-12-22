#!/usr/bin/env python3
"""Unified Single-Law Optimization & Exact Budget Ledger for W15A-03.

Combines:
- suffix_data.json (exact 50M directed-rounding RS Thm 7 suffix bounds for delta_tail in {0.08..0.20})
- Exact head charges q in {5, 7, 11, 13, 17, 19, 23} on B0b under the EXACT SAME unified D_r schedule,
  using (a) Codex's positive gcd-convolution monotone infinite-series correction (e <= 2M, NO tail truncation)
  and (b) empirical p <= 2M pair-only charge.

Computes exact distortion inflation factor Phi({D_r}_{r<=23}; D_tail) = prod_{r<=23} F_r(D_r)/F_r(D_tail)
and exact single-law certified suffix = Phi * suffix_uninflated (exact Fraction / ceil@1e12).
"""
import json
from fractions import Fraction as F
from math import prod
from time import perf_counter
from w15a_03_head_charges import (
    HEAD_Q, D0, C_EFF, C_MOD24, build_cache, eval_schedule_on_cache
)

def ceil_div(a, b):
    return (a + b - 1) // b

def F_r(r, D_r):
    return 1 + D_r * F(3 * r - 1, (r - 1)**2)

def load_suffix_data():
    with open("/working_dir/c_96aefb9049c5cf99/suffix_data.json") as f:
        return json.load(f)

def exact_suffix_for_schedule(suffix_data, D_map, delta_tail_str, q0, use_anchor_aware=True):
    S = int(suffix_data["S"])
    ent = suffix_data["entries"][delta_tail_str]
    d_tail = F(delta_tail_str)
    D_tail = F(1, 1 - d_tail)
    raw = int(ent["raw_by_q0"][str(q0)])
    prod_X = int(ent["prod_X"])
    crf_n, crf_d = map(int, suffix_data["common_rem_fac"])
    common_rem_fac = F(crf_n, crf_d)

    # Exact prefix product ratio Phi = prod_{r<=23} F_r(D_r) / F_r(D_tail)
    prefix_head = prod((F_r(r, D_map[r]) for r in HEAD_Q), start=F(1))
    prefix_tail = F(int(ent["prefix23_num"]), int(ent["prefix23_den"]))
    Phi = prefix_head / prefix_tail

    rem = F(prod_X, S) * common_rem_fac
    coeff = C_EFF if use_anchor_aware else (C_MOD24 * D0)
    fac = coeff / (4 * d_tail * (1 - d_tail))
    uninflated = fac * (F(raw, S) + rem)
    inflated = Phi * uninflated
    return Phi, uninflated, inflated

def main():
    t0 = perf_counter()
    suffix_data = load_suffix_data()
    cache = build_cache()

    # Helper to compute exact total for a uniform-tail schedule specified by (d5, d7, d11..23, d_tail)
    def make_maps(d5, d7, d_mid_head):
        dmap = {5: d5, 7: d7, 11: d_mid_head, 13: d_mid_head, 17: d_mid_head, 19: d_mid_head, 23: d_mid_head}
        Dmap = {r: F(1, 1 - d) for r, d in dmap.items()}
        return dmap, Dmap

    # 1. Exact Phi & suffix table for representative feasible schedules
    print("\n=== TABLE 1: Exact Distortion Inflation Phi({D_r}_{r<=23}; D_tail) & Certified Single-Law Suffix ===")
    rep_schedules = [
        ("Conservative (0.28, 0.22, 0.15)", F(28,100), F(22,100), F(15,100)),
        ("Standard (0.30, 0.22, 0.15)",     F(30,100), F(22,100), F(15,100)),
        ("Moderate (0.35, 0.25, 0.18)",     F(35,100), F(25,100), F(18,100)),
        ("Aggressive (0.45, 0.35, 0.22)",   F(45,100), F(35,100), F(22,100)),
        ("Max-head (0.50, 0.45, 0.30)",     F(50,100), F(45,100), F(30,100)),
    ]
    for name, d5, d7, dm in rep_schedules:
        dmap, Dmap = make_maps(d5, d7, dm)
        print(f"\nSchedule: {name}  [D5={Dmap[5]}, D7={Dmap[7]}, D11..23={Dmap[11]}]")
        for dt_str in suffix_data["deltas"]:
            row = []
            Phi_val = None
            for q0 in suffix_data["q0_list"]:
                Phi, uninf, inf = exact_suffix_for_schedule(suffix_data, Dmap, dt_str, q0, use_anchor_aware=True)
                Phi_val = Phi
                c12 = ceil_div(inf.numerator * 10**12, inf.denominator)
                row.append(f"{q0//1000}k:{c12/1e12:.6f}")
            print(f"  d_tail={float(F(dt_str)):.2f} | Phi={float(Phi_val):.6f} | " + " | ".join(row))

    # 2. Fast sensitivity check at a fixed schedule for exact gcd-corrected head vs empirical p<=2M
    print("\n=== TABLE 2: Grid Search over (d5, d7, d11..23, d_tail) minimizing head(5..23) + suffix(>=q0) ===")
    # Note: d5 in [0.28, 0.50], d7 in [0.22, 0.45], d11..23 in [0.15, 0.30], d_tail in {0.08..0.20}
    # For fast exact evaluation, first sweep using dmax=200 (fast), then re-evaluate best with dmax=5000!
    d5_grid = [F(28,100), F(35,100), F(42,100), F(50,100)]
    d7_grid = [F(22,100), F(30,100), F(38,100), F(45,100)]
    dm_grid = [F(15,100), F(20,100), F(25,100), F(30,100)]

    # Precompute head(5..23) for each (d5, d7, dm) combo ONCE (only 64 combos? Wait: use dmax=200 for speed, then refine!)
    best_by_q0_corr = {}
    best_by_q0_emp = {}
    head_evals = []
    # 3x3x3 = 27 combos first to be super fast
    d5_s = [F(28,100), F(38,100), F(50,100)]
    d7_s = [F(22,100), F(34,100), F(45,100)]
    dm_s = [F(15,100), F(22,100), F(30,100)]
    print(f"Evaluating {len(d5_s)*len(d7_s)*len(dm_s)} head schedules (dmax=5000)...", flush=True)
    for d5 in d5_s:
        for d7 in d7_s:
            for dm in dm_s:
                dmap, Dmap = make_maps(d5, d7, dm)
                res = eval_schedule_on_cache(cache, Dmap, dmap, dmax=5000)
                h_corr = sum(res[q]["charge_corr_D0"] for q in HEAD_Q)
                h_emp = sum(res[q]["charge_emp_p2M_D0"] for q in HEAD_Q)
                head_evals.append((d5, d7, dm, Dmap, h_corr, h_emp, res))
    print(f"Head grid done in {perf_counter()-t0:.2f}s", flush=True)

    for q0 in suffix_data["q0_list"]:
        best_c = None
        best_e = None
        for d5, d7, dm, Dmap, h_corr, h_emp, res in head_evals:
            for dt_str in suffix_data["deltas"]:
                Phi, uninf, inf = exact_suffix_for_schedule(suffix_data, Dmap, dt_str, q0, use_anchor_aware=True)
                tot_c = h_corr + inf
                tot_e = h_emp + inf
                if best_c is None or tot_c < best_c[0]:
                    best_c = (tot_c, h_corr, inf, Phi, d5, d7, dm, dt_str, res)
                if best_e is None or tot_e < best_e[0]:
                    best_e = (tot_e, h_emp, inf, Phi, d5, d7, dm, dt_str, res)
        best_by_q0_corr[q0] = best_c
        best_by_q0_emp[q0] = best_e

    print("\n--- Best Unified Single-Law Schedule (Exact Monotone GCD-Corrected Head, dmax=5000, D0=5184/2257) + Anchor-Aware Suffix ---")
    for q0 in suffix_data["q0_list"]:
        tot, h, suf, Phi, d5, d7, dm, dt_str, _ = best_by_q0_corr[q0]
        print(
            f"q0={q0//1000:3d}k | (d5,d7,d11..23,dt)=({float(d5):.2f},{float(d7):.2f},{float(dm):.2f},{float(F(dt_str)):.2f}) | "
            f"Phi={float(Phi):.5f} | head={float(h):.6f} | suffix={float(suf):.6f} | head+suffix={float(tot):.6f} | rem={float(1-tot):+.6f}"
        )

    print("\n--- Best Unified Single-Law Schedule (Empirical p<=2M Pair-Only Head, D0=5184/2257) + Anchor-Aware Suffix ---")
    for q0 in suffix_data["q0_list"]:
        tot, h, suf, Phi, d5, d7, dm, dt_str, _ = best_by_q0_emp[q0]
        print(
            f"q0={q0//1000:3d}k | (d5,d7,d11..23,dt)=({float(d5):.2f},{float(d7):.2f},{float(dm):.2f},{float(F(dt_str)):.2f}) | "
            f"Phi={float(Phi):.5f} | head_emp={float(h):.6f} | suffix={float(suf):.6f} | head+suffix={float(tot):.6f} | rem={float(1-tot):+.6f}"
        )

    # 3. Print full per-q exact breakdown for the overall best q0=50k (and q0=500k) unified schedule
    print("\n=== TABLE 3: Exact Per-q Breakdown for Optimal q0=500k Schedule (dmax=5000 & dmax=200) ===")
    tot, h, suf, Phi, d5, d7, dm, dt_str, res = best_by_q0_corr[500_000]
    dmap, Dmap = make_maps(d5, d7, dm)
    print(f"Optimal (d5={d5}, d7={d7}, d11..23={dm}, d_tail={dt_str}) | Phi={Phi} (approx {float(Phi):.8f})")
    for q in HEAD_Q:
        r = res[q]
        print(
            f"  q={q:2d} | delta={r['delta']} (D={r['D']}) | "
            f"Q_raw={float(r['Q_raw']):.8f} | Q_corr={float(r['Q_corr']):.8f} (ret={float(r['retained_ratio']):.5f}) | "
            f"chg_corr(D0)={float(r['charge_corr_D0']):.6f} | emp(p<=2M)={float(r['charge_emp_p2M_D0']):.6f} | "
            f"emp(e<=2M)={float(r['charge_emp_e2M_D0']):.6f}"
        )
    # Also check exact non-uniform anchor-aware suffix vs generic suffix (no anchor discount)
    Phi_gen, uninf_gen, inf_gen = exact_suffix_for_schedule(suffix_data, Dmap, dt_str, 500_000, use_anchor_aware=False)
    print(f"  Suffix q>=500k (anchor-aware C_eff): {float(suf):.6f}  |  (generic C_mod24*D0): {float(inf_gen):.6f}")

    # 4. Print exact smooth-taper comparison: what if d_q decays smoothly instead of constant d11..23?
    print("\n=== TABLE 4: Smooth Taper Schedule Comparison (q0=500k, dmax=5000) ===")
    taper_dmap = {
        5: F(50, 100),
        7: F(40, 100),
        11: F(30, 100),
        13: F(25, 100),
        17: F(22, 100),
        19: F(20, 100),
        23: F(18, 100),
    }
    taper_Dmap = {r: F(1, 1 - d) for r, d in taper_dmap.items()}
    res_taper = eval_schedule_on_cache(cache, taper_Dmap, taper_dmap, dmax=5000)
    h_corr_t = sum(res_taper[q]["charge_corr_D0"] for q in HEAD_Q)
    h_emp_t = sum(res_taper[q]["charge_emp_p2M_D0"] for q in HEAD_Q)
    for dt_str in [str(F(12,100)), str(F(15,100))]:
        Phi_t, _, inf_t = exact_suffix_for_schedule(suffix_data, taper_Dmap, dt_str, 500_000, use_anchor_aware=True)
        print(
            f"  Taper (0.50,0.40,0.30,0.25,0.22,0.20,0.18) + d_tail={float(F(dt_str)):.2f} | "
            f"Phi={float(Phi_t):.6f} | head_corr={float(h_corr_t):.6f} | head_emp={float(h_emp_t):.6f} | "
            f"suf(500k)={float(inf_t):.6f} | corr+suf={float(h_corr_t+inf_t):.6f} | emp+suf={float(h_emp_t+inf_t):.6f}"
        )

    print(f"\nCompleted in {perf_counter()-t0:.2f}s.")

if __name__ == "__main__":
    main()
