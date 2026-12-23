#!/usr/bin/env python3
"""Wave 28C-04: Model B-native 30M weighted C_2 * E[e_2] on [439, 499].

Target primes (11): [439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499].
Zero-float exact int / fractions.Fraction script runnable under `python3 -O` (0 bare asserts).

Baseline note:
- For q in (250, 500], the Wave 24 audited baseline is W24A-02
  (`w24a02_verify_ab_rho_250_500_results.json`), which verifies W23B-01
  (`w23b01_modelb_exact_250_500_results.json`). (W24A-01 covers [101, 250].)

References:
- /working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/wave27_bundle/w27b04_q211_241_modelb_30m.py
- /working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/wave24_bundle/w24a02_verify_ab_rho_250_500_results.json
- /working_dir/c_602e86d6c48ff48b/w23b01_modelb_exact_250_500_results.json
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import gcd
from pathlib import Path
from time import perf_counter
import argparse
import hashlib
import json
import sys

W17_DIR = "/working_dir/c_f1747e554a7d588a/wave17_pkg/03_cardinality_free_wave17"
W15B03_DIR = "/working_dir/c_57752a0240576781/master/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine"
W18_DIR = "/working_dir/c_f1747e554a7d588a/wave18_council"
W21A02_DIR = "/working_dir/c_f1747e554a7d588a/wave21_release_stage/W21A-02_modelb_heavy16"
W22B02_DIR = "/working_dir/c_28d18e75fed0cd96"
W22C01_DIR = "/working_dir/c_50968745d710d33f"
W25A02_DIR = "/working_dir/c_f3fe55c70c271870"

RHO_JSON = "/working_dir/c_f1747e554a7d588a/wave18_council/rho_table.json"
W24A02_JSON = "/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/wave24_bundle/w24a02_verify_ab_rho_250_500_results.json"
W23B01_JSON = "/working_dir/c_602e86d6c48ff48b/w23b01_modelb_exact_250_500_results.json"

for _p in (W17_DIR, W15B03_DIR, W18_DIR, W21A02_DIR, W22B02_DIR, W22C01_DIR, W25A02_DIR):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import w17a01_heavy16_m385 as w17
import w15b03_heavy16 as h16
import w21a02_modelb_heavy16 as w21
import w22b02_q31_weighted_pilot as w22b
import w22c01_modelb_exact_101_250 as w22c
import w25a02_q31_modelb_30m as w25

# ---------- Pinned Schedule Constants (exact int / Fraction only) ----------
TARGET_QS = [439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499]
DELTA = F(3, 20)
ETA = F(2257, 5184)
D0 = F(5184, 2257)
D_PRIOR = F(20, 17)
CHARGE_DEN = F(51, 100)  # 4 * delta * (1 - delta)
M_WHEEL = 385            # 5 * 7 * 11
DEFAULT_DMAX = 2000      # adjusted from 5000 for runtime parity with W27B-04 (~170s/prime at DMAX=2000)
S_MAX = 16               # 2^16 * 439 = 28,770,304 <= 30M < 2^17 * 439
T_MAX = 10               # 3^10 * 499 = 29,466,351 <= 30M < 3^11 * 439
S = 10 ** 24
B = 10 ** 40

CUTOFF_VERIFY = 20_000_000
CUTOFF_EXTEND = 30_000_000

require = w25.require
sha256_file = w25.sha256_file
is_prime_det = w25.is_prime_det
v_p = w25.v_p
frac_str = w25.frac_str
frac_dec_str = w25.frac_dec_str
fmt_dec_S = w25.fmt_dec_S
pack_frac = w25.pack_frac
pack_S = w25.pack_S


def compute_head_joint57_mr(q, M, cutoff, d_max):
    """Exact Model B joint {5,7} D_{5,7}=20/17 head enumeration with deterministic MR."""
    delta_abd = defaultdict(F)
    h_odd_map = {1: F(1)}
    survivors = []
    n_gen = 0
    n_adm = 0
    n_bad = 0
    tail_d_odd_orders = 0
    max_a_bad = 0
    max_b_bad = 0
    d_odd_set = set()

    for e, fac in h16.smooth_orders(q, cutoff):
        v = dict(fac)
        a, b = v.get(2, 0), v.get(3, 0)
        bs = h16.branches(a, b)
        n_gen += len(bs)
        k_bad = 0
        odd_w = F(1)
        if 5 in v or 7 in v:
            odd_w *= D_PRIOR
        for r, _ in fac:
            if r >= 11:
                odd_w *= D_PRIOR
        for i in bs:
            p = i * e + 1
            if gcd(p, M) != 1:
                continue
            n_adm += 1
            bad = False
            if not is_prime_det(p):
                bad = True
            elif pow(2, e, p) != 1 or pow(3, e, p) != 1:
                bad = True
            elif any(pow(2, e // r, p) == pow(3, e // r, p) == 1 for r, _ in (fac + ((q, 1),))):
                bad = True
            if bad:
                k_bad += 1
            else:
                survivors.append((p, e, i, a, b, fac, odd_w))
        n_bad += k_bad
        if not k_bad:
            continue
        if a > max_a_bad:
            max_a_bad = a
        if b > max_b_bad:
            max_b_bad = b
        u_odd = e // ((1 << a) * (3 ** b))
        w = F(k_bad, u_odd) * odd_w
        dlist = w22c.odd_divisor_weights_modelb(fac, d_max)
        if u_odd > d_max:
            tail_d_odd_orders += 1
        for d_odd, hd in dlist:
            delta_abd[(a, b, d_odd)] += w
            h_odd_map[d_odd] = hd
            d_odd_set.add(d_odd)

    return delta_abd, h_odd_map, sorted(d_odd_set), survivors, {
        "n_gen": n_gen,
        "n_adm": n_adm,
        "n_bad": n_bad,
        "n_surv": len(survivors),
        "tail_d_odd_orders": tail_d_odd_orders,
        "max_a_bad": max_a_bad,
        "max_b_bad": max_b_bad,
    }


def compute_vq_excess_modelb_q(q, survivors, rho_map):
    """Exact Model B check of v_q >= 2 multiset excess: w_p = v_q * I_p vs I_p."""
    n_surv = len(survivors)
    vq_counts = Counter()
    exc_unif = F(0)
    exc_rho = F(0)
    exc_mb = F(0)
    for p, e, i, a, b, fac, odd_w in survivors:
        vq = v_p(e, q)
        vq_counts[vq] += 1
        if vq >= 2:
            mult = vq * (vq - 1)
            e_no_q = e // (q ** vq)
            p_unif = F(1, e_no_q * (q ** (2 * vq)))
            rho_g = rho_map[(min(a, 4), min(b, 2))]
            exc_unif += mult * p_unif
            exc_rho += mult * rho_g * p_unif
            exc_mb += mult * rho_g * odd_w * p_unif
    n_ge2 = sum(v for k, v in vq_counts.items() if k >= 2)
    return {
        "n_surv": n_surv,
        "vq_counts": {str(k): v for k, v in sorted(vq_counts.items())},
        "n_vq_ge_2": n_ge2,
        "frac_vq_ge_2": pack_frac(F(n_ge2, n_surv), places=6) if n_surv else {"exact": "0", "dec": "0.000000"},
        "diag_excess_unif": pack_frac(exc_unif, places=10),
        "diag_excess_rho": pack_frac(exc_rho, places=10),
        "diag_excess_mb": pack_frac(exc_mb, places=10),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--dmax", type=int, default=DEFAULT_DMAX)
    parser.add_argument("--skip-verify", action="store_true")
    parser.add_argument("--qs", type=str, default="")
    parser.add_argument("--out", type=str, default="")
    args = parser.parse_args()

    dmax = args.dmax
    run_qs = TARGET_QS if not args.qs else [int(x.strip()) for x in args.qs.split(",") if x.strip()]

    t_start = perf_counter()
    print("=" * 100)
    print("WAVE 28C-04: MODEL B-NATIVE 30M WEIGHTED C_2 * E[e_2] ON [439, 499]")
    print(f"Targets ({len(run_qs)}): {run_qs} | DMAX={dmax} | S_MAX={S_MAX} | T_MAX={T_MAX}")
    print("Guarantees: 0 floats | 0 bare asserts | python3 -O | deterministic MR < 3.317e24 | joint D_{5,7}=20/17")
    print("=" * 100, flush=True)

    rho_map, lam_fn, _n_tele = w21.verify_and_build_lambda(RHO_JSON)
    lam_mat = {(s, t): lam_fn(s, t) for s in range(S_MAX + 1) for t in range(T_MAX + 1)}

    w24a02_j = json.loads(Path(W24A02_JSON).read_text(encoding="utf-8"))
    w23b01_j = json.loads(Path(W23B01_JSON).read_text(encoding="utf-8"))

    w24_map = {r["q"]: r for r in w24a02_j["rows"] if r["q"] in run_qs}
    w23_map = {r["q"]: r for r in w23b01_j["rows"] if r["q"] in run_qs}
    require(len(w24_map) == len(run_qs), "Missing q in W24A-02")
    require(len(w23_map) == len(run_qs), "Missing q in W23B-01")

    psi, c1, c2 = w17.build_mod_basis_ball([5, 7, 11])
    pref_vecs = w21.build_base_prefix_vectors_ball(psi, c1, c2, S_MAX, T_MAX)

    max_q = max(run_qs)
    all_ps_ge11 = [r for r in h16.primes_upto(max_q - 1) if r >= 11]
    f0_cache_ge11 = {
        r: [w17.local_f_1d_ball(r, 0, psi[c][r % M_WHEEL], D_PRIOR) for c in range(M_WHEEL)]
        for r in all_ps_ge11
    }
    fv_cache_ge11 = {}
    f5_1_cache = {}
    f7_1_cache = {}
    f57_cache = {}

    alpha_cache = {}
    h2_cache = {}
    h3_cache = {}

    verify_info = None
    if not args.skip_verify and 439 in run_qs:
        print(f"\n[VERIFY] Checking q=439 at CUTOFF={CUTOFF_VERIFY:,d}, DMAX=2000 (16,9) vs W23B-01/W24A-02...", flush=True)
        qv = 439
        t_v0 = perf_counter()
        d_abd_v, h_map_v, d_list_v, surv_v, st_v = compute_head_joint57_mr(qv, M_WHEEL, CUTOFF_VERIFY, 2000)
        prior_v = [r for r in h16.primes_upto(qv - 1) if r < qv]
        corr_v, n_cls_v, _lin_v, _d2_v, n_c1_v, n_c2_v = w22c.compute_pos_gcd_correction_lo_fast_modelb(
            qv, M_WHEEL, psi, prior_v, d_list_v, d_abd_v, h_map_v,
            pref_vecs, lam_mat, 16, 9,
            f0_cache_ge11, fv_cache_ge11, f5_1_cache, f7_1_cache, f57_cache,
        )
        require(corr_v == int(w23_map[qv]["corr_d2d6_lo_S"]),
                f"q=439 20M corr_d2d6_lo_S mismatch: {corr_v} vs {w23_map[qv]['corr_d2d6_lo_S']}")
        verify_info = {
            "q": qv,
            "cutoff": CUTOFF_VERIFY,
            "dmax": 2000,
            "s_max": 16,
            "t_max": 9,
            "n_surv": st_v["n_surv"],
            "corr_d2d6_lo_S": str(corr_v),
            "exact_match_w23b01_w24a02": True,
            "runtime_ms": int((perf_counter() - t_v0) * 1000),
        }
        print(
            f"  [OK] q=439 20M (16,9) EXACT BIT-FOR-BIT MATCH: n_surv={st_v['n_surv']}, "
            f"corr_d2d6_lo_S={corr_v} ({perf_counter() - t_v0:.2f}s)\n",
            flush=True,
        )

    rows = []
    tot_w24_all_S = 0
    tot_new_Ip_all_S = 0
    tot_new_wp_all_S = 0
    tot_delta_Ip_pass_S = 0
    tot_delta_wp_pass_S = 0
    tot_w24_pass_S = 0
    n_pass = 0
    n_nogo = 0

    for q in run_qs:
        t0 = perf_counter()
        w24_r = w24_map[q]
        w23_r = w23_map[q]
        w24_stg_ab_S = int(w24_r["stg_exact_ab_hi_S"])
        require(w24_stg_ab_S == int(w23_r["stg_d2d4d6_ratscarf_hi_S"]), f"q={q}: W24A-02 != W23B-01")
        qw_mb_hi_S = int(w23_r["ball_qw_rho_hi_S"])
        w23_corr_lo_S = int(w23_r["corr_d2d6_lo_S"])

        lem_c2 = w22b.factorial_lemma_params(q, DELTA, 2)["C_t"]
        half_q2 = F(q * q, 2)

        def eval_bound(m2_eff_S):
            m2_fr = F(m2_eff_S, S)
            e2_fr = half_q2 * m2_fr
            chg_fr = lem_c2 * e2_fr
            chg_ceil_S = w21.ceil_S_frac(chg_fr)
            delta_S = chg_ceil_S - w24_stg_ab_S
            return {
                "M2_eff": pack_S(m2_eff_S, None, 8),
                "E_e2_upper": pack_frac(e2_fr, None, 6),
                "C2_times_E_e2_upper": pack_frac(chg_fr, F(w24_stg_ab_S, S), 12),
                "C2_times_E_e2_ceil_S": str(chg_ceil_S),
                "C2_times_E_e2_ceil_dec12": fmt_dec_S(chg_ceil_S, S, 12),
                "delta_vs_W24A02_S": str(delta_S),
                "delta_vs_W24A02_dec12": fmt_dec_S(delta_S, S, 12),
                "delta_vs_W24A02_pct": w21.fmt_pct_num(delta_S, w24_stg_ab_S, 4),
                "status": "PASS" if delta_S < 0 else "NO-GO",
            }

        delta_abd, h_odd_map, d_odd_list, survivors, stats = compute_head_joint57_mr(
            q, M_WHEEL, CUTOFF_EXTEND, dmax
        )
        require(stats["max_a_bad"] <= S_MAX and stats["max_b_bad"] <= T_MAX,
                f"q={q}: exponent overflow a={stats['max_a_bad']} b={stats['max_b_bad']}")
        t_enum = perf_counter()

        prior_ps = [r for r in h16.primes_upto(q - 1) if r < q]
        corr_pg_lo_S, n_cls, _lin_lo_S, _d2_hi_S, n_c1, n_c2 = w22c.compute_pos_gcd_correction_lo_fast_modelb(
            q, M_WHEEL, psi, prior_ps, d_odd_list, delta_abd, h_odd_map,
            pref_vecs, lam_mat, S_MAX, T_MAX,
            f0_cache_ge11, fv_cache_ge11, f5_1_cache, f7_1_cache, f57_cache,
        )
        require(corr_pg_lo_S >= 0, f"q={q}: corr_pg_lo_S < 0")
        t_d2 = perf_counter()

        sxs = w25.compute_sxs_modelb_dp1_exact(q, survivors, rho_map, alpha_cache, h2_cache, h3_cache)
        t_sxs = perf_counter()

        q_pg_hi_S = qw_mb_hi_S - corr_pg_lo_S
        require(q_pg_hi_S >= 0, f"q={q}: q_pg_hi_S < 0")

        m2_mb_rule_S = q_pg_hi_S - sxs["comb_mb_all_save_lo_S"]
        m2_dp1_rule_S = q_pg_hi_S - sxs["comb_dp1_all_save_lo_S"]
        m2_exact_full_diag_sub_S = q_pg_hi_S - sxs["diag_gen_mb_lo_S"] - (sxs["off_gen_mb_lo_S"] - sxs["off_dp1_hi_S"])
        require(0 <= m2_exact_full_diag_sub_S, f"q={q}: m2_exact_full_diag_sub_S < 0")
        tail_rem_S = m2_exact_full_diag_sub_S - sxs["off_dp1_hi_S"]
        require(tail_rem_S >= 0, f"q={q}: tail_rem_S < 0")

        vq_info = compute_vq_excess_modelb_q(q, survivors, rho_map)
        exc_mb_ceil_S = w21.ceil_S_frac(F(vq_info["diag_excess_mb"]["exact"]))
        m2_wp_exact_full_diag_sub_S = m2_exact_full_diag_sub_S + exc_mb_ceil_S

        bounds = {
            "Ip_mb_rule_no_diag": eval_bound(m2_mb_rule_S),
            "Ip_dp1_all_sxs_no_diag": eval_bound(m2_dp1_rule_S),
            "Ip_dp1_all_sxs_exact_full_diag_sub": eval_bound(m2_exact_full_diag_sub_S),
            "wp_multiset_dp1_exact_full_diag_sub": eval_bound(m2_wp_exact_full_diag_sub_S),
        }

        b_best = bounds["Ip_dp1_all_sxs_exact_full_diag_sub"]
        b_wp = bounds["wp_multiset_dp1_exact_full_diag_sub"]
        new_Ip_S = int(b_best["C2_times_E_e2_ceil_S"])
        new_wp_S = int(b_wp["C2_times_E_e2_ceil_S"])
        delta_Ip_S = new_Ip_S - w24_stg_ab_S
        delta_wp_S = new_wp_S - w24_stg_ab_S
        status = b_best["status"]
        if status == "PASS":
            n_pass += 1
            tot_w24_pass_S += w24_stg_ab_S
            tot_delta_Ip_pass_S += delta_Ip_S
            tot_delta_wp_pass_S += delta_wp_S
        else:
            n_nogo += 1

        tot_w24_all_S += w24_stg_ab_S
        tot_new_Ip_all_S += new_Ip_S
        tot_new_wp_all_S += new_wp_S

        dt_ms = int((perf_counter() - t0) * 1000)
        print(
            f"q={q:3d} | W24A02={fmt_dec_S(w24_stg_ab_S, S, 12)} | "
            f"30M_Ip={b_best['C2_times_E_e2_ceil_dec12']} | "
            f"delta_Ip_S={delta_Ip_S:+d} ({b_best['delta_vs_W24A02_pct']}) [{status}] | "
            f"delta_wp_S={delta_wp_S:+d} | "
            f"surv={stats['n_surv']:,d} vq>=2:{vq_info['n_vq_ge_2']} | "
            f"enum={t_enum-t0:.1f}s d2={t_d2-t_enum:.1f}s sxs={t_sxs-t_d2:.1f}s ({dt_ms}ms)",
            flush=True,
        )

        rows.append({
            "q": q,
            "runtime_ms": dt_ms,
            "params_run": {
                "dmax": dmax,
                "s_max": S_MAX,
                "t_max": T_MAX,
                "cutoff": CUTOFF_EXTEND,
            },
            "w24a02_baseline": {
                "stg_exact_ab_hi_S": str(w24_stg_ab_S),
                "dec12": fmt_dec_S(w24_stg_ab_S, S, 12),
                "scarf_mode": w24_r["scarf_mode_ab"],
                "ball_qw_rho_hi_S": str(qw_mb_hi_S),
                "corr_d2d6_20M_lo_S": str(w23_corr_lo_S),
            },
            "params_q": {
                "C_2": pack_frac(lem_c2, places=12),
                "half_q2": frac_str(half_q2),
            },
            "stats_30M": stats,
            "n_c1_d_odd": n_c1,
            "n_c2_d_odd": n_c2,
            "n_std_classes_used": n_cls,
            "vq_analysis": vq_info,
            "m2_decomposition": {
                "qw_mb_hi_S": str(qw_mb_hi_S),
                "corr_pg_30M_lo_S": str(corr_pg_lo_S),
                "d2p_gain_over_20M_S": str(corr_pg_lo_S - w23_corr_lo_S),
                "q_pg_hi_pre_sxs_S": str(q_pg_hi_S),
                "comb_mb_all_save_lo_S": str(sxs["comb_mb_all_save_lo_S"]),
                "comb_dp1_all_save_lo_S": str(sxs["comb_dp1_all_save_lo_S"]),
                "diag_gen_mb_lo_S": str(sxs["diag_gen_mb_lo_S"]),
                "off_gen_mb_lo_S": str(sxs["off_gen_mb_lo_S"]),
                "off_dp1_hi_S": str(sxs["off_dp1_hi_S"]),
                "tail_rem_S": str(tail_rem_S),
            },
            "e2_bounds": bounds,
            "new_Ip_S": str(new_Ip_S),
            "new_wp_S": str(new_wp_S),
            "delta_Ip_S": str(delta_Ip_S),
            "delta_wp_S": str(delta_wp_S),
            "delta_Ip_pct": b_best["delta_vs_W24A02_pct"],
            "delta_wp_pct": b_wp["delta_vs_W24A02_pct"],
            "status": status,
        })

    tot_delta_Ip_all_S = tot_new_Ip_all_S - tot_w24_all_S
    tot_delta_wp_all_S = tot_new_wp_all_S - tot_w24_all_S
    total_ms = int((perf_counter() - t_start) * 1000)

    this_script = str(Path(__file__).resolve())
    out_path = Path(args.out) if args.out else (Path(__file__).resolve().parent / "w28c04_q439_499_modelb_30m_results.json")

    payload = {
        "wave": "28C-04",
        "title": "Model B-Native 30M Weighted C_2 * E[e_2] on [439, 499]",
        "targets": run_qs,
        "baseline_note": "Compared against W24A-02 (w24a02_verify_ab_rho_250_500_results.json) / W23B-01, which is the audited Wave 24 baseline for q in (250, 500].",
        "arithmetic": "Exact int / fractions.Fraction only (0 floats, python3 -O, 0 bare asserts)",
        "total_runtime_ms": total_ms,
        "parameters": {
            "delta": frac_str(DELTA),
            "eta": frac_str(ETA),
            "D0": frac_str(D0),
            "D_prior_global": frac_str(D_PRIOR),
            "D_prior_SxS": "1",
            "joint_57_block": "D_{5,7}=20/17",
            "CHARGE_DEN": frac_str(CHARGE_DEN),
            "M_wheel": M_WHEEL,
            "dmax": dmax,
            "S_MAX": S_MAX,
            "T_MAX": T_MAX,
            "S": str(S),
            "B": str(B),
            "cutoff_verify": CUTOFF_VERIFY,
            "cutoff_extended": CUTOFF_EXTEND,
            "primality_test": "Deterministic Miller-Rabin bases (2,3,5,7,11,13,17,19,23,29,31,37), exact < 3.317e24",
            "unique_H_cached": len(alpha_cache),
        },
        "verification_q439_20M": verify_info,
        "summary": {
            "n_primes": len(run_qs),
            "n_pass": n_pass,
            "n_nogo": n_nogo,
            "sum_w24a02_all_S": str(tot_w24_all_S),
            "sum_w24a02_all_dec12": fmt_dec_S(tot_w24_all_S, S, 12),
            "sum_new_Ip_all_S": str(tot_new_Ip_all_S),
            "sum_new_Ip_all_dec12": fmt_dec_S(tot_new_Ip_all_S, S, 12),
            "sum_delta_Ip_all_S": str(tot_delta_Ip_all_S),
            "sum_delta_Ip_all_dec12": fmt_dec_S(tot_delta_Ip_all_S, S, 12),
            "sum_delta_Ip_all_pct": w21.fmt_pct_num(tot_delta_Ip_all_S, tot_w24_all_S, 4),
            "sum_new_wp_all_S": str(tot_new_wp_all_S),
            "sum_new_wp_all_dec12": fmt_dec_S(tot_new_wp_all_S, S, 12),
            "sum_delta_wp_all_S": str(tot_delta_wp_all_S),
            "sum_delta_wp_all_dec12": fmt_dec_S(tot_delta_wp_all_S, S, 12),
            "sum_delta_wp_all_pct": w21.fmt_pct_num(tot_delta_wp_all_S, tot_w24_all_S, 4),
            "pass_only_sum_w24a02_S": str(tot_w24_pass_S),
            "pass_only_sum_delta_Ip_S": str(tot_delta_Ip_pass_S),
            "pass_only_sum_delta_Ip_dec12": fmt_dec_S(tot_delta_Ip_pass_S, S, 12),
            "pass_only_sum_delta_Ip_pct": w21.fmt_pct_num(tot_delta_Ip_pass_S, tot_w24_pass_S, 4) if tot_w24_pass_S else "0.0000%",
            "pass_only_sum_delta_wp_S": str(tot_delta_wp_pass_S),
            "pass_only_sum_delta_wp_dec12": fmt_dec_S(tot_delta_wp_pass_S, S, 12),
            "pass_only_sum_delta_wp_pct": w21.fmt_pct_num(tot_delta_wp_pass_S, tot_w24_pass_S, 4) if tot_w24_pass_S else "0.0000%",
        },
        "rows": rows,
        "input_sha256": {
            "w28c04_script": sha256_file(this_script),
            "w25a02_script": sha256_file(str(Path(W25A02_DIR) / "w25a02_q31_modelb_30m.py")),
            "w22c01_script": sha256_file(str(Path(W22C01_DIR) / "w22c01_modelb_exact_101_250.py")),
            "W24A02_JSON": sha256_file(W24A02_JSON),
            "W23B01_JSON": sha256_file(W23B01_JSON),
            "rho_table": sha256_file(RHO_JSON),
        },
    }

    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print("=" * 100)
    print(f"WROTE: {out_path}")
    print(f"Summary: PASS={n_pass}/{len(run_qs)}, NO-GO={n_nogo}/{len(run_qs)}")
    print(f"Sum W24A-02 (all {len(run_qs)}): {fmt_dec_S(tot_w24_all_S, S, 12)} (S={tot_w24_all_S})")
    print(f"Sum 30M Ip  (all {len(run_qs)}): {fmt_dec_S(tot_new_Ip_all_S, S, 12)} | delta={tot_delta_Ip_all_S:+d} ({payload['summary']['sum_delta_Ip_all_pct']})")
    print(f"Sum 30M wp  (all {len(run_qs)}): {fmt_dec_S(tot_new_wp_all_S, S, 12)} | delta={tot_delta_wp_all_S:+d} ({payload['summary']['sum_delta_wp_all_pct']})")
    print(f"PASS-only Ip delta ({n_pass}): {tot_delta_Ip_pass_S:+d} ({fmt_dec_S(tot_delta_Ip_pass_S, S, 12)}, {payload['summary']['pass_only_sum_delta_Ip_pct']})")
    print(f"PASS-only wp delta ({n_pass}): {tot_delta_wp_pass_S:+d} ({fmt_dec_S(tot_delta_wp_pass_S, S, 12)}, {payload['summary']['pass_only_sum_delta_wp_pct']})")
    print(f"Total runtime: {total_ms} ms")
    print("=" * 100)


if __name__ == "__main__":
    main()
