#!/usr/bin/env python3
"""Wave 28C-03: Model B-native 30M weighted C_2 * E[e_2] on [373, 433].

Target primes (11): q in [373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433].
Zero-float exact int / fractions.Fraction script runnable under `python3 -O` (0 bare asserts).

Adapts W27B-04 (`w27b04_q211_241_modelb_30m.py`) directly using:
- W22C-01 `compute_pos_gcd_correction_lo_fast_modelb` (D2+ positive-gcd Model B subtraction)
- W25A-02 `compute_sxs_modelb_dp1_exact` (full S x S D_prior=1 affine + D4+ direction collision + exact full diag sub)
- Deterministic Miller-Rabin exact < 3.317 * 10^24 (bases 2..37)
- Joint {5, 7} block D_{5,7} = 20/17, M_WHEEL = 385, S = 10^24, B = 10^40
- Baseline comparison strictly against W24A-02 (`stg_exact_ab_hi_S`) / W23B-01 (`ball_qw_rho_hi_S`)
  (note: [373, 433] falls in the (250, 500] band covered by W24A-02 & W23B-01; W24A-01 covers [101, 250]
  and W24A-04 covers q=11..97).

DMAX=2000 (adjusted from preferred 5000 for sandbox runtime: ~90s/prime D2+ DFT at DMAX=2000 vs >10min/prime at DMAX=5000).
S_MAX=16 (2^16 * 433 = 28.4M <= 30M < 2^17 * 373 = 48.9M), T_MAX=10 (3^10 * 433 = 25.6M <= 30M < 3^11 * 373 = 66.1M).

CLI:
  python3 -O w28c03_q373_433_modelb_30m.py                # run all 11 primes & write final JSON
  python3 -O w28c03_q373_433_modelb_30m.py --q 373 379    # run subset & cache per-prime JSON
  python3 -O w28c03_q373_433_modelb_30m.py --merge        # merge cached per-prime JSONs into final JSON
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

OUT_DIR = Path("/working_dir/c_8020cd9c80051684")
CACHE_DIR = OUT_DIR / "cache_w28c03"
OUT_JSON = OUT_DIR / "w28c03_q373_433_modelb_30m_results.json"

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
TARGET_QS = [373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433]
DELTA = F(3, 20)
ETA = F(2257, 5184)
D0 = F(5184, 2257)
D_PRIOR = F(20, 17)
CHARGE_DEN = F(51, 100)  # 4 * delta * (1 - delta)
M_WHEEL = 385            # 5 * 7 * 11
DMAX = 2000              # adjusted from 5000 for runtime (~90s/prime D2+ vs >10min/prime)
S_MAX = 16               # 2^16 * 433 = 28.4M <= 30M < 2^17 * 373 = 48.9M
T_MAX = 10               # 3^10 * 433 = 25.6M <= 30M < 3^11 * 373 = 66.1M
S = 10 ** 24
B = 10 ** 40
CUTOFF_EXTEND = 30_000_000

require = w25.require
sha256_file = w25.sha256_file
is_prime_det = w25.is_prime_det
v_p = w25.v_p
frac_str = w25.frac_str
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


def run_single_prime(
    q, w24_r, w23_r, rho_map, lam_mat, psi, pref_vecs,
    f0_cache_ge11, fv_cache_ge11, f5_1_cache, f7_1_cache, f57_cache,
    alpha_cache, h2_cache, h3_cache,
):
    t0 = perf_counter()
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
        q, M_WHEEL, CUTOFF_EXTEND, DMAX
    )
    require(
        stats["max_a_bad"] <= S_MAX and stats["max_b_bad"] <= T_MAX,
        f"q={q}: exponent overflow a={stats['max_a_bad']} b={stats['max_b_bad']}",
    )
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
    status_Ip = b_best["status"]
    status_wp = b_wp["status"]

    dt_ms = int((perf_counter() - t0) * 1000)
    print(
        f"q={q:3d} | W24A02={fmt_dec_S(w24_stg_ab_S, S, 12)} | "
        f"30M_Ip={b_best['C2_times_E_e2_ceil_dec12']} ({b_best['delta_vs_W24A02_pct']}) [{status_Ip}] | "
        f"30M_wp={b_wp['C2_times_E_e2_ceil_dec12']} ({b_wp['delta_vs_W24A02_pct']}) [{status_wp}] | "
        f"surv={stats['n_surv']:,d} vq>=2:{vq_info['n_vq_ge_2']} | "
        f"enum={t_enum-t0:.1f}s d2={t_d2-t_enum:.1f}s sxs={t_sxs-t_d2:.1f}s ({dt_ms}ms)",
        flush=True,
    )

    row = {
        "q": q,
        "runtime_ms": dt_ms,
        "params_run": {
            "dmax": DMAX,
            "S_MAX": S_MAX,
            "T_MAX": T_MAX,
            "cutoff_extended": CUTOFF_EXTEND,
        },
        "w24a02_baseline": {
            "stg_exact_ab_hi_S": str(w24_stg_ab_S),
            "dec12": fmt_dec_S(w24_stg_ab_S, S, 12),
            "scarf_mode_ab": w24_r["scarf_mode_ab"],
            "ball_qw_rho_hi_S": str(qw_mb_hi_S),
            "corr_d2d6_w23b01_lo_S": str(w23_corr_lo_S),
            "cut_d2_w23b01": int(w23_r["cut_d2"]),
            "cut_surv_w23b01": int(w23_r["cut_surv"]),
            "n_surv_w23b01": int(w23_r["stats"]["n_surv"]),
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
            "d2p_gain_over_w23b01_S": str(corr_pg_lo_S - w23_corr_lo_S),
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
        "delta_Ip_S": str(delta_Ip_S),
        "delta_Ip_pct": b_best["delta_vs_W24A02_pct"],
        "status_Ip": status_Ip,
        "new_wp_S": str(new_wp_S),
        "delta_wp_S": str(delta_wp_S),
        "delta_wp_pct": b_wp["delta_vs_W24A02_pct"],
        "status_wp": status_wp,
        "status": status_Ip,
    }
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    cache_path = CACHE_DIR / f"q{q}.json"
    cache_path.write_text(json.dumps(row, indent=2) + "\n", encoding="utf-8")
    return row


def write_merged(rows, total_ms):
    rows = sorted(rows, key=lambda r: r["q"])
    require([r["q"] for r in rows] == TARGET_QS, "Merged rows do not match TARGET_QS")

    tot_w24_S = 0
    tot_new_Ip_all_S = 0
    tot_new_wp_all_S = 0
    pass_w24_Ip_S = 0
    pass_new_Ip_S = 0
    pass_w24_wp_S = 0
    pass_new_wp_S = 0
    n_pass_Ip = 0
    n_nogo_Ip = 0
    n_pass_wp = 0
    n_nogo_wp = 0

    for r in rows:
        w24_S = int(r["w24a02_baseline"]["stg_exact_ab_hi_S"])
        nip_S = int(r["new_Ip_S"])
        nwp_S = int(r["new_wp_S"])
        tot_w24_S += w24_S
        tot_new_Ip_all_S += nip_S
        tot_new_wp_all_S += nwp_S
        if r["status_Ip"] == "PASS":
            n_pass_Ip += 1
            pass_w24_Ip_S += w24_S
            pass_new_Ip_S += nip_S
        else:
            n_nogo_Ip += 1
        if r["status_wp"] == "PASS":
            n_pass_wp += 1
            pass_w24_wp_S += w24_S
            pass_new_wp_S += nwp_S
        else:
            n_nogo_wp += 1

    pass_delta_Ip_S = pass_new_Ip_S - pass_w24_Ip_S
    pass_delta_wp_S = pass_new_wp_S - pass_w24_wp_S
    all_delta_Ip_S = tot_new_Ip_all_S - tot_w24_S
    all_delta_wp_S = tot_new_wp_all_S - tot_w24_S

    this_script = str(Path(__file__).resolve())
    payload = {
        "wave": "28C-03",
        "title": "Model B-Native 30M Weighted C_2 * E[e_2] on [373, 433]",
        "targets": TARGET_QS,
        "arithmetic": "Exact int / fractions.Fraction only (0 floats, python3 -O, 0 bare asserts)",
        "total_runtime_ms": total_ms,
        "baseline_note": "Primes [373, 433] lie in (250, 500], verified by W24A-02 and W23B-01 (W24A-01 covers [101, 250]; W24A-04 covers [11, 97]).",
        "dmax_note": "DMAX=2000 used instead of preferred 5000 due to sandbox runtime (>10min/prime at DMAX=5000 vs ~90s/prime D2+ DFT at DMAX=2000 with w22c fast solver).",
        "parameters": {
            "delta": frac_str(DELTA),
            "eta": frac_str(ETA),
            "D0": frac_str(D0),
            "D_prior_global": frac_str(D_PRIOR),
            "D_prior_SxS": "1",
            "joint_57_block": "D_{5,7}=20/17",
            "CHARGE_DEN": frac_str(CHARGE_DEN),
            "M_wheel": M_WHEEL,
            "dmax": DMAX,
            "S_MAX": S_MAX,
            "T_MAX": T_MAX,
            "S": str(S),
            "B": str(B),
            "cutoff_extended": CUTOFF_EXTEND,
            "primality_test": "Deterministic Miller-Rabin bases (2,3,5,7,11,13,17,19,23,29,31,37), exact < 3.317e24",
            "d2_solver": "w22c01_modelb_exact_101_250.compute_pos_gcd_correction_lo_fast_modelb (matching W27B-04)",
            "sxs_solver": "w25a02_q31_modelb_30m.compute_sxs_modelb_dp1_exact",
        },
        "summary": {
            "n_primes": len(TARGET_QS),
            "n_pass_Ip": n_pass_Ip,
            "n_nogo_Ip": n_nogo_Ip,
            "n_pass_wp": n_pass_wp,
            "n_nogo_wp": n_nogo_wp,
            "sum_w24a02_all_S": str(tot_w24_S),
            "sum_w24a02_all_dec12": fmt_dec_S(tot_w24_S, S, 12),
            "sum_new_Ip_all_S": str(tot_new_Ip_all_S),
            "sum_new_Ip_all_dec12": fmt_dec_S(tot_new_Ip_all_S, S, 12),
            "sum_delta_Ip_all_S": str(all_delta_Ip_S),
            "sum_delta_Ip_all_dec12": fmt_dec_S(all_delta_Ip_S, S, 12),
            "sum_delta_Ip_all_pct": w21.fmt_pct_num(all_delta_Ip_S, tot_w24_S, 4),
            "sum_new_wp_all_S": str(tot_new_wp_all_S),
            "sum_new_wp_all_dec12": fmt_dec_S(tot_new_wp_all_S, S, 12),
            "sum_delta_wp_all_S": str(all_delta_wp_S),
            "sum_delta_wp_all_dec12": fmt_dec_S(all_delta_wp_S, S, 12),
            "sum_delta_wp_all_pct": w21.fmt_pct_num(all_delta_wp_S, tot_w24_S, 4),
            "pass_only_Ip_w24a02_S": str(pass_w24_Ip_S),
            "pass_only_Ip_new_S": str(pass_new_Ip_S),
            "pass_only_Ip_delta_S": str(pass_delta_Ip_S),
            "pass_only_Ip_delta_dec12": fmt_dec_S(pass_delta_Ip_S, S, 12),
            "pass_only_Ip_delta_pct": w21.fmt_pct_num(pass_delta_Ip_S, pass_w24_Ip_S, 4) if pass_w24_Ip_S else "0.0000%",
            "pass_only_wp_w24a02_S": str(pass_w24_wp_S),
            "pass_only_wp_new_S": str(pass_new_wp_S),
            "pass_only_wp_delta_S": str(pass_delta_wp_S),
            "pass_only_wp_delta_dec12": fmt_dec_S(pass_delta_wp_S, S, 12),
            "pass_only_wp_delta_pct": w21.fmt_pct_num(pass_delta_wp_S, pass_w24_wp_S, 4) if pass_w24_wp_S else "0.0000%",
        },
        "rows": rows,
        "input_sha256": {
            "w28c03_script": sha256_file(this_script),
            "w25a02_script": sha256_file(str(Path(W25A02_DIR) / "w25a02_q31_modelb_30m.py")),
            "w22c01_script": sha256_file(str(Path(W22C01_DIR) / "w22c01_modelb_exact_101_250.py")),
            "W24A02_JSON": sha256_file(W24A02_JSON),
            "W23B01_JSON": sha256_file(W23B01_JSON),
            "rho_table": sha256_file(RHO_JSON),
        },
    }

    OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print("=" * 100)
    print(f"WROTE: {OUT_JSON}")
    print(f"Summary: PASS(Ip)={n_pass_Ip}/{len(TARGET_QS)}, PASS(wp)={n_pass_wp}/{len(TARGET_QS)}")
    print(f"Sum W24A-02 (11 primes): {fmt_dec_S(tot_w24_S, S, 12)} (S={tot_w24_S})")
    print(f"PASS-only Ip delta: {pass_delta_Ip_S:+d} ({fmt_dec_S(pass_delta_Ip_S, S, 12)}, {payload['summary']['pass_only_Ip_delta_pct']})")
    print(f"PASS-only wp delta: {pass_delta_wp_S:+d} ({fmt_dec_S(pass_delta_wp_S, S, 12)}, {payload['summary']['pass_only_wp_delta_pct']})")
    print(f"Total runtime (merged sum of primes): {total_ms} ms")
    print("=" * 100)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--q", type=int, nargs="*", default=None, help="Subset of primes to run")
    parser.add_argument("--merge", action="store_true", help="Merge cached per-prime JSONs")
    args = parser.parse_args()

    if args.merge:
        rows = [json.loads((CACHE_DIR / f"q{q}.json").read_text(encoding="utf-8")) for q in TARGET_QS]
        total_ms = sum(r["runtime_ms"] for r in rows)
        write_merged(rows, total_ms)
        return

    run_qs = args.q if args.q else TARGET_QS
    for q in run_qs:
        require(q in TARGET_QS, f"q={q} not in TARGET_QS")

    t_start = perf_counter()
    print("=" * 100)
    print(f"WAVE 28C-03: MODEL B-NATIVE 30M WEIGHTED C_2 * E[e_2] ON [373, 433]")
    print(f"Running primes: {run_qs} | DMAX={DMAX} | S_MAX={S_MAX} | T_MAX={T_MAX} | CUTOFF={CUTOFF_EXTEND:,d}")
    print("Guarantees: 0 floats | 0 bare asserts | python3 -O | deterministic MR < 3.317e24 | joint D_{5,7}=20/17")
    print("=" * 100, flush=True)

    rho_map, lam_fn, _n_tele = w21.verify_and_build_lambda(RHO_JSON)
    lam_mat = {(s, t): lam_fn(s, t) for s in range(S_MAX + 1) for t in range(T_MAX + 1)}

    w24_j = json.loads(Path(W24A02_JSON).read_text(encoding="utf-8"))
    w23_j = json.loads(Path(W23B01_JSON).read_text(encoding="utf-8"))
    w24_map = {r["q"]: r for r in w24_j["rows"] if r["q"] in run_qs}
    w23_map = {r["q"]: r for r in w23_j["rows"] if r["q"] in run_qs}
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

    rows = []
    for q in run_qs:
        row = run_single_prime(
            q, w24_map[q], w23_map[q], rho_map, lam_mat, psi, pref_vecs,
            f0_cache_ge11, fv_cache_ge11, f5_1_cache, f7_1_cache, f57_cache,
            alpha_cache, h2_cache, h3_cache,
        )
        rows.append(row)

    if not args.q:
        write_merged(rows, int((perf_counter() - t_start) * 1000))


if __name__ == "__main__":
    main()
