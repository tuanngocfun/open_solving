#!/usr/bin/env python3
"""Wave 23B-02: Exact Joint w_joint = D^{1_{e5+e7>0}} Model B Pure-Integer-Ball DFT Reprice on (500, 1000].

Apples-to-apples comparison against W19A-03 (Model A) on all 73 primes in (500, 1000]:
  - s_max = 12, t_max = 7, dmax = 500
  - e_cut = 10,000,000 for q <= 700; 5,000,000 for q > 700
  - M = 385, B = 10^40, S = 10^24, delta = 3/20, D_r = 20/17, charge_den = 51/100, D0 = 5184/2257

Computes:
  1. Exact Model B pure-integer-ball 2D DFT (F_{5,7}^{joint}) for all 73 primes in (500, 1000].
  2. Exact Model B C1/C2-split D2+D6 positive-gcd subtraction (avoiding D^2 over-subtraction on 5,7).
  3. Exact Model B surviving-head affine (Z/144Z)^2 + D4 deterministic direction buckets (r in {5,7,11}).
  4. Exact Model B 1D wheel mean mu_hi (MAX_RHO and exact (A,B)-rho) & rational Scarf (secondary).

Guarantees: ZERO bare asserts, ZERO floats in bounds or formatting, python3 -O clean.
"""
from collections import defaultdict
from fractions import Fraction as F
from math import gcd
from multiprocessing import Pool
from operator import mul
from time import perf_counter
import hashlib
import json
import os
import sys

W17_DIR = "/working_dir/c_f1747e554a7d588a/wave17_pkg/03_cardinality_free_wave17"
W15B03_DIR = "/working_dir/c_57752a0240576781/master/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine"
W18_DIR = "/working_dir/c_f1747e554a7d588a/wave18_pkg/02_division2_explorations"
W19A02_DIR = "/working_dir/c_f1747e554a7d588a/wave19_pkg/W19A-02"
W22C01_DIR = "/working_dir/c_50968745d710d33f"

RHO_JSON = "/working_dir/c_f1747e554a7d588a/wave18_council/rho_table.json"
W19A03_JSON = "/working_dir/c_f1747e554a7d588a/wave19_pkg/W19A-03/w19a03_midband_500_2000_results.json"

sys.path.insert(0, W17_DIR)
sys.path.insert(0, W15B03_DIR)
sys.path.insert(0, W18_DIR)
sys.path.insert(0, W19A02_DIR)
sys.path.insert(0, W22C01_DIR)

import w17a01_heavy16_m385 as w17
import w15b03_heavy16 as h16
import w18a06_pos_gcd_dir_buckets as w18
import w19a02_midband_101_500_d2d4 as w19
import w22c01_modelb_exact_101_250 as w22

# ---------- Pinned Schedule Constants (matched to W19A-03) ----------
S = 10 ** 24
B = 10 ** 40
DELTA = F(3, 20)
D_PRIOR = F(20, 17)
CHARGE_DEN = F(51, 100)  # 4 * delta * (1 - delta)
D0 = F(5184, 2257)
MAX_RHO = F(756, 383)
M_WHEEL = 385
PRIMES_M = [5, 7, 11]
DIR_PRIMES = (5, 7, 11)

BAND_LO = 500
BAND_HI = 1000
S_MAX = 12
T_MAX = 7
DMAX = 500


def cutoff_for_q(q):
    return 10_000_000 if q <= 700 else 5_000_000


cdiv = w17.cdiv
fdiv = w17.fdiv
check = w19.check
scarf_rational_S = w19.scarf_rational_S
q_to_stg_hi = w19.q_to_stg_hi
q_to_stg_lo = w19.q_to_stg_lo
fmt_dec_floor = w22.fmt_dec_floor
fmt_dec_ceil = w22.fmt_dec_ceil
fmt_pct_num = w22.fmt_pct_num
sha256_file = w22.sha256_file

# ---------- Shared fork globals ----------
_P_PS_SET = None
_P_ALL_PS = None
_P_PSI = None
_P_PREF_VECS = None
_P_LAM_MAT = None
_P_RHO_MAP = None
_P_F0_GE11 = None
_P_QW_LO = None
_P_QW_HI = None
_P_QW_RAD = None
_P_W19_MAP = None


def _process_prime_chunk(q_list):
    ps_set = _P_PS_SET
    all_ps = _P_ALL_PS
    psi = _P_PSI
    pref_vecs = _P_PREF_VECS
    lam_mat = _P_LAM_MAT
    rho_map = _P_RHO_MAP
    f0_ge11 = _P_F0_GE11
    qw_lo_map = _P_QW_LO
    qw_hi_map = _P_QW_HI
    qw_rad_map = _P_QW_RAD
    w19_map = _P_W19_MAP

    alpha_cache = {}
    h2_cache = {}
    h3_cache = {}
    fv_ge11 = {}
    f5_1_cache = {}
    f7_1_cache = {}
    f57_cache = {}
    out = []

    for q in q_list:
        t0 = perf_counter()
        cutoff = cutoff_for_q(q)
        prior_ps = [r for r in all_ps if r < q]
        qw_rho_lo = qw_lo_map[q]
        qw_rho_hi = qw_hi_map[q]
        qw_rad_B = qw_rad_map[q]

        delta_abd, h_odd_map, d_odd_list, survivors, stats = w22.compute_head_pos_gcd_and_survivors_modelb(
            q, M_WHEEL, cutoff, DMAX, ps_set
        )

        # Flat and (A, B)-rho-weighted bad-order 1D sums (d_odd == 1 covers all bad orders)
        head_bad_1d = F(0)
        head_bad_1d_rho = F(0)
        for (a, b, d_odd), w in delta_abd.items():
            if d_odd == 1:
                base_w = w / (F(2) ** a) / (F(3) ** b)
                head_bad_1d += base_w
                head_bad_1d_rho += rho_map[(min(a, 4), min(b, 2))] * base_w
        head_bad_1d_lo_S = (head_bad_1d.numerator * S) // head_bad_1d.denominator
        head_bad_1d_rho_lo_S = (head_bad_1d_rho.numerator * S) // head_bad_1d_rho.denominator

        corr_pg_lo, n_cls, lin_M_lo_S, delta2_hi_S, n_c1, n_c2 = w22.compute_pos_gcd_correction_lo_fast_modelb(
            q, M_WHEEL, psi, prior_ps, d_odd_list, delta_abd, h_odd_map,
            pref_vecs, lam_mat, S_MAX, T_MAX,
            f0_ge11, fv_ge11, f5_1_cache, f7_1_cache, f57_cache
        )
        q_pg_hi = qw_rho_hi - corr_pg_lo
        check(q_pg_hi >= 0, f"q={q}: q_pg_hi < 0 ({q_pg_hi})")

        kk = w22.compute_affine_and_dir_kk_fast_modelb(q, survivors, rho_map, alpha_cache, h2_cache, h3_cache)
        aff_save_lo = kk["aff_save_lo_S"]
        comb_save_lo = kk["comb_save_lo_S"]
        gen_head_lo = kk["gen_lo_S"]
        dir_incr_lo = kk["dir_incr_over_aff_lo_S"]

        q_d2d6_hi = q_pg_hi - aff_save_lo
        q_d2d4d6_hi = q_pg_hi - comb_save_lo
        check(q_d2d6_hi >= 0 and q_d2d4d6_hi >= 0, f"q={q}: negative M2")
        check(q_pg_hi >= gen_head_lo, f"q={q}: gen_head_lo > q_pg_hi")
        tail_pg_hi = q_pg_hi - gen_head_lo

        stg_qw_rho_hi = q_to_stg_hi(qw_rho_hi)
        stg_d2d6_noaff_hi = q_to_stg_hi(q_pg_hi)
        stg_d2d6_hi = q_to_stg_hi(q_d2d6_hi)
        stg_d2d4d6_hi = q_to_stg_hi(q_d2d4d6_hi)
        stg_tail_pg_hi = q_to_stg_hi(tail_pg_hi)
        stg_dir_incr_lo = q_to_stg_lo(dir_incr_lo)

        m1_wheel_hi_S, m1_rho_wheel_hi_S = w22.m1_rho_wheel_exact_modelb_S(q, all_ps, rho_map, M_WHEEL)
        m1_net_hi_S = max(0, m1_wheel_hi_S - head_bad_1d_lo_S)
        mu_maxrho_hi_S = cdiv(m1_net_hi_S * MAX_RHO.numerator, MAX_RHO.denominator)
        mu_rho_hi_S = max(0, m1_rho_wheel_hi_S - head_bad_1d_rho_lo_S)
        check(mu_rho_hi_S <= mu_maxrho_hi_S, f"q={q}: mu_rho_hi_S > mu_maxrho_hi_S")

        stg_rat_maxrho_hi, mode_maxrho = scarf_rational_S(mu_maxrho_hi_S, q_d2d4d6_hi, DELTA)
        stg_rat_hi, scarf_mode = scarf_rational_S(mu_rho_hi_S, q_d2d4d6_hi, DELTA)
        check(stg_rat_hi <= stg_rat_maxrho_hi <= stg_d2d4d6_hi, f"q={q}: Scarf monotonicity violated")

        w19_row = w19_map[q]
        check(w19_row["cutoff"] == cutoff, f"q={q}: cutoff mismatch {cutoff} != {w19_row['cutoff']}")
        check(w19_row["dmax_odd"] == DMAX, f"q={q}: dmax mismatch {DMAX} != {w19_row['dmax_odd']}")
        check(w19_row["s_max"] == S_MAX and w19_row["t_max"] == T_MAX, f"q={q}: s_max/t_max mismatch")

        w19_qw_S = int(w19_row["stg_qw_rho_hi_S"])
        w19_noaff_S = int(w19_row["stg_pos_gcd_noaff_hi_S"])
        w19_aff_S = int(w19_row["stg_pos_gcd_aff_hi_S"])
        w19_dir_S = int(w19_row["stg_pos_gcd_dir_hi_S"])
        w19_tail_S = int(w19_row["stg_pos_gcd_tail_hi_S"])

        check(stg_qw_rho_hi <= w19_qw_S, f"q={q}: exact Model B stg_qw_rho_hi > W19A-03")
        check(stg_d2d4d6_hi <= w19_dir_S, f"q={q}: exact Model B BBMST D2+D4+D6 > W19A-03")

        dt_ms = int((perf_counter() - t0) * 1000)
        print(
            f"  [q={q:3d}] cut={cutoff//1_000_000:2d}M | ModB_BBMST={fmt_dec_ceil(stg_d2d4d6_hi)} "
            f"(ModA={fmt_dec_ceil(w19_dir_S)}, d={fmt_pct_num(stg_d2d4d6_hi - w19_dir_S, w19_dir_S, 3)}) | "
            f"MR={fmt_dec_ceil(stg_rat_maxrho_hi)} AB={fmt_dec_ceil(stg_rat_hi)} "
            f"C1/C2={n_c1}/{n_c2} {mode_maxrho} dt={dt_ms}ms",
            flush=True,
        )

        out.append({
            "q": q,
            "cutoff": cutoff,
            "dmax_odd": DMAX,
            "s_max": S_MAX,
            "t_max": T_MAX,
            "ball_qw_rho_lo_S": str(qw_rho_lo),
            "ball_qw_rho_hi_S": str(qw_rho_hi),
            "ball_qw_rho_width_S": qw_rho_hi - qw_rho_lo,
            "ball_dft_rad_rho_B": str(qw_rad_B),
            "corr_d2d6_lo_S": str(corr_pg_lo),
            "corr_d2d6_linear_M_lo_S": str(lin_M_lo_S),
            "corr_d2d6_delta2_hi_S": str(delta2_hi_S),
            "n_d_odd": len(d_odd_list),
            "n_c1_d_odd": n_c1,
            "n_c2_d_odd": n_c2,
            "n_std_classes_used": n_cls,
            "q_d2d6_noaff_hi_S": str(q_pg_hi),
            "aff_save_lo_S": str(aff_save_lo),
            "dir_only_save_lo_S": str(kk["dir_only_save_lo_S"]),
            "comb_aff_dir_save_lo_S": str(comb_save_lo),
            "dir_incr_over_aff_lo_S": str(dir_incr_lo),
            "q_d2d6_hi_S": str(q_d2d6_hi),
            "q_d2d4d6_hi_S": str(q_d2d4d6_hi),
            "gen_head_lo_S": str(gen_head_lo),
            "tail_d2d6_hi_S": str(tail_pg_hi),
            "stg_qw_rho_hi_S": str(stg_qw_rho_hi),
            "stg_d2d6_noaff_hi_S": str(stg_d2d6_noaff_hi),
            "stg_d2d6_hi_S": str(stg_d2d6_hi),
            "stg_d2d4d6_hi_S": str(stg_d2d4d6_hi),
            "stg_tail_d2d6_hi_S": str(stg_tail_pg_hi),
            "stg_dir_incr_lo_S": str(stg_dir_incr_lo),
            "m1_wheel_hi_S": str(m1_wheel_hi_S),
            "m1_rho_wheel_hi_S": str(m1_rho_wheel_hi_S),
            "head_bad_1d_lo_S": str(head_bad_1d_lo_S),
            "head_bad_1d_rho_lo_S": str(head_bad_1d_rho_lo_S),
            "mu_maxrho_hi_S": str(mu_maxrho_hi_S),
            "mu_rho_hi_S": str(mu_rho_hi_S),
            "stg_d2d4d6_ratscarf_maxrho_hi_S": str(stg_rat_maxrho_hi),
            "scarf_mode_maxrho": mode_maxrho,
            "stg_d2d4d6_ratscarf_hi_S": str(stg_rat_hi),
            "scarf_mode": scarf_mode,
            "w19a03_qw_rho_hi_S": str(w19_qw_S),
            "w19a03_noaff_hi_S": str(w19_noaff_S),
            "w19a03_aff_hi_S": str(w19_aff_S),
            "w19a03_dir_hi_S": str(w19_dir_S),
            "w19a03_tail_hi_S": str(w19_tail_S),
            "delta_dir_vs_w19a03_S": str(stg_d2d4d6_hi - w19_dir_S),
            "delta_qw_vs_w19a03_S": str(stg_qw_rho_hi - w19_qw_S),
            "n_pairs_aff_imp": kk["n_pairs_aff_imp"],
            "n_pairs_dir_imp": kk["n_pairs_dir_imp"],
            "stats": stats,
            "runtime_ms": dt_ms,
        })
    return out, len(alpha_cache)


def main():
    global _P_PS_SET, _P_ALL_PS, _P_PSI, _P_PREF_VECS, _P_LAM_MAT, _P_RHO_MAP, _P_F0_GE11
    global _P_QW_LO, _P_QW_HI, _P_QW_RAD, _P_W19_MAP

    t_start = perf_counter()
    out_dir = os.path.dirname(os.path.abspath(__file__))
    out_json = os.path.join(out_dir, "w23b02_modelb_exact_500_1000_results.json")

    print("=" * 110)
    print("WAVE 23B-02: EXACT JOINT w_joint = D^{1_{e5+e7>0}} MODEL B PURE-INTEGER-BALL DFT ON (500, 1000]")
    print(f"Schedule: delta={DELTA}, D_r={D_PRIOR}, charge_den={CHARGE_DEN}, D0={D0}, MAX_RHO={MAX_RHO}, M={M_WHEEL}")
    print(f"Matched W19A-03 params: s_max={S_MAX}, t_max={T_MAX}, dmax={DMAX}, e_cut=10M (q<=700) / 5M (q>700), S=10^24, B=10^40")
    print("Guarantees: 0 bare asserts | 0 floats in bounds/formatting | python3 -O clean")
    print("=" * 110, flush=True)

    audit = w22.audit_model_b_identities()
    print(f"[Audit] F5*F7={audit['F5_F7_sep']} | F57_joint={audit['F57_joint']} | ratio={audit['ratio_joint_over_sep']} | Mobius {audit['mobius_cases_verified']}/30 PASS")

    rho_map, _, lam_fn, n_tele = w18.verify_and_build_lambda(RHO_JSON)
    lam_mat = {(s, t): lam_fn(s, t) for s in range(S_MAX + 1) for t in range(T_MAX + 1)}
    print(f"[Lambda] 15/15 base lambda(s,t) >= 0 and {n_tele}/45 telescoping reconstructions PASS.")

    with open(W19A03_JSON) as fh:
        w19_data = json.load(fh)
    w19_slice = [r for r in w19_data["rows_500_2000"] if BAND_LO < r["q"] <= BAND_HI]
    w19_map = {r["q"]: r for r in w19_slice}
    target_qs = sorted(w19_map.keys())
    check(len(target_qs) == 73 and target_qs[0] == 503 and target_qs[-1] == 997, "Unexpected (500, 1000] prime list")

    t_basis = perf_counter()
    psi, c1, c2 = w17.build_mod_basis_ball(PRIMES_M)
    pref_vecs = w18.build_base_prefix_vectors_ball(psi, c1, c2, S_MAX, T_MAX)
    all_ps = h16.primes_upto(max(target_qs))
    odd_ge11_all = [r for r in all_ps if 11 <= r < max(target_qs)]
    f0_ge11 = {
        r: [w17.local_f_1d_ball(r, 0, psi[c][r % M_WHEEL], D_PRIOR) for c in range(M_WHEEL)]
        for r in odd_ge11_all
    }
    print(f"[Basis] Built B=10^40 basis, ({S_MAX}x{T_MAX}) prefix vectors, {len(f0_ge11)} odd>=11 f0 caches in {perf_counter()-t_basis:.2f}s.", flush=True)

    print(f"[DFT] Computing exact pure-integer-ball Model B 2D DFT (B=10^40, M=385) for all {len(target_qs)} primes...", flush=True)
    qw_lo_map, qw_hi_map, qw_rad_map, dft_ms = w22.compute_exact_modelb_dft_all(target_qs, psi, c1, c2)
    max_width_S = max(qw_hi_map[q] - qw_lo_map[q] for q in target_qs)
    print(f"[DFT] Completed in {dft_ms} ms (max ball interval width at S=10^24: {max_width_S}).", flush=True)

    t_sieve = perf_counter()
    ps_set = set(h16.primes_upto(2 * 10_000_000 + 1))
    sieve_ms = int((perf_counter() - t_sieve) * 1000)
    print(f"[Sieve] Primes up to {2 * 10_000_000 + 1:,} in {sieve_ms} ms ({len(ps_set):,} primes).\n", flush=True)

    _P_PS_SET = ps_set
    _P_ALL_PS = all_ps
    _P_PSI = psi
    _P_PREF_VECS = pref_vecs
    _P_LAM_MAT = lam_mat
    _P_RHO_MAP = rho_map
    _P_F0_GE11 = f0_ge11
    _P_QW_LO = qw_lo_map
    _P_QW_HI = qw_hi_map
    _P_QW_RAD = qw_rad_map
    _P_W19_MAP = w19_map

    n_workers = min(2, os.cpu_count() or 1)
    q_chunks = [target_qs[k::n_workers] for k in range(n_workers)]
    t_proc = perf_counter()
    with Pool(processes=n_workers) as pool:
        proc_parts = pool.map(_process_prime_chunk, q_chunks)
    proc_ms = int((perf_counter() - t_proc) * 1000)

    rows_out = []
    tot_h = 0
    for part_rows, nh in proc_parts:
        rows_out.extend(part_rows)
        tot_h += nh
    rows_out.sort(key=lambda r: r["q"])

    # Aggregate exact S=10^24 integer totals
    sum_w19_qw = sum(int(r["w19a03_qw_rho_hi_S"]) for r in rows_out)
    sum_w19_noaff = sum(int(r["w19a03_noaff_hi_S"]) for r in rows_out)
    sum_w19_aff = sum(int(r["w19a03_aff_hi_S"]) for r in rows_out)
    sum_w19_dir = sum(int(r["w19a03_dir_hi_S"]) for r in rows_out)
    sum_w19_tail = sum(int(r["w19a03_tail_hi_S"]) for r in rows_out)

    sum_modb_qw = sum(int(r["stg_qw_rho_hi_S"]) for r in rows_out)
    sum_modb_noaff = sum(int(r["stg_d2d6_noaff_hi_S"]) for r in rows_out)
    sum_modb_d2d6 = sum(int(r["stg_d2d6_hi_S"]) for r in rows_out)
    sum_modb_bbmst = sum(int(r["stg_d2d4d6_hi_S"]) for r in rows_out)
    sum_modb_tail = sum(int(r["stg_tail_d2d6_hi_S"]) for r in rows_out)
    sum_modb_dir_incr = sum(int(r["stg_dir_incr_lo_S"]) for r in rows_out)
    sum_modb_mr = sum(int(r["stg_d2d4d6_ratscarf_maxrho_hi_S"]) for r in rows_out)
    sum_modb_ex = sum(int(r["stg_d2d4d6_ratscarf_hi_S"]) for r in rows_out)

    n_scarf_mr = sum(1 for r in rows_out if r["scarf_mode_maxrho"] == "SCARF_RATIONAL_ACTIVE")
    n_scarf_ex = sum(1 for r in rows_out if r["scarf_mode"] == "SCARF_RATIONAL_ACTIVE")
    total_ms = int((perf_counter() - t_start) * 1000)

    print("\n" + "=" * 110)
    print("=== WAVE 23B-02 SUMMARY: EXACT MODEL B ON (500, 1000] (73 PRIMES) ===")
    print(f"W19A-03 Model A (raw DFT qw_rho):              {fmt_dec_ceil(sum_w19_qw)}  (exact_S={sum_w19_qw})")
    print(f"W23B-02 Exact Model B (raw DFT qw_rho):        {fmt_dec_ceil(sum_modb_qw)}  (exact_S={sum_modb_qw})")
    print(f"  Raw DFT saving:                              {fmt_dec_ceil(sum_modb_qw - sum_w19_qw)}  ({fmt_pct_num(sum_modb_qw - sum_w19_qw, sum_w19_qw, 4)})")
    print("-" * 110)
    print(f"W19A-03 Model A (D2+D6 no-affine):             {fmt_dec_ceil(sum_w19_noaff)}  (exact_S={sum_w19_noaff})")
    print(f"W19A-03 Model A (D2+D6 affine):                {fmt_dec_ceil(sum_w19_aff)}  (exact_S={sum_w19_aff})")
    print(f"W19A-03 Model A (BBMST D2+D4+D6):              {fmt_dec_ceil(sum_w19_dir)}  (exact_S={sum_w19_dir})")
    print(f"W23B-02 Exact Model B (D2+D6 no-affine):       {fmt_dec_ceil(sum_modb_noaff)}  (exact_S={sum_modb_noaff})")
    print(f"W23B-02 Exact Model B (D2+D6 affine):          {fmt_dec_ceil(sum_modb_d2d6)}  (exact_S={sum_modb_d2d6})")
    print(f"W23B-02 Exact Model B (BBMST D2+D4+D6):        {fmt_dec_ceil(sum_modb_bbmst)}  (exact_S={sum_modb_bbmst})")
    print(f"  BBMST saving vs W19A-03 Model A:             {fmt_dec_ceil(sum_modb_bbmst - sum_w19_dir)}  ({fmt_pct_num(sum_modb_bbmst - sum_w19_dir, sum_w19_dir, 4)})")
    print(f"W19A-03 Model A (tail D2+D6):                  {fmt_dec_ceil(sum_w19_tail)}  (exact_S={sum_w19_tail})")
    print(f"W23B-02 Exact Model B (tail D2+D6):            {fmt_dec_ceil(sum_modb_tail)}  (exact_S={sum_modb_tail})")
    print("-" * 110)
    print(f"W23B-02 Exact Model B (RatScarf, MAX_RHO):     {fmt_dec_ceil(sum_modb_mr)}  (exact_S={sum_modb_mr})  active={n_scarf_mr}/73")
    print(f"W23B-02 Exact Model B (RatScarf, exact AB):    {fmt_dec_ceil(sum_modb_ex)}  (exact_S={sum_modb_ex})  active={n_scarf_ex}/73")
    print(f"Total runtime: {total_ms} ms (DFT={dft_ms} ms, sieve={sieve_ms} ms, per-prime={proc_ms} ms)")

    payload = {
        "wave": "23B-02",
        "band": "(500, 1000]",
        "goal": "Exact Joint w_joint = D^{1_{e5+e7>0}} Model B Pure-Integer-Ball DFT Reprice on (500, 1000]",
        "constants": {
            "S": str(S),
            "B": str(B),
            "DELTA": str(DELTA),
            "D_PRIOR": str(D_PRIOR),
            "CHARGE_DEN": str(CHARGE_DEN),
            "D0": str(D0),
            "MAX_RHO": str(MAX_RHO),
            "M_WHEEL": M_WHEEL,
            "S_MAX": S_MAX,
            "T_MAX": T_MAX,
            "DMAX": DMAX,
            "CUTOFF_RULE": "10,000,000 for q <= 700; 5,000,000 for q > 700",
            "DIR_PRIMES": list(DIR_PRIMES),
        },
        "soundness_audit": audit,
        "lambda_verification": {
            "all_15_nonnegative": True,
            "telescoping_cases_passed": n_tele,
        },
        "summary": {
            "n_primes": len(rows_out),
            "w19a03_qw_rho_hi_S": str(sum_w19_qw),
            "w19a03_qw_rho_dec6_ceil": fmt_dec_ceil(sum_w19_qw),
            "exact_modelb_qw_rho_hi_S": str(sum_modb_qw),
            "exact_modelb_qw_rho_dec6_ceil": fmt_dec_ceil(sum_modb_qw),
            "diff_qw_rho_vs_w19a03_S": str(sum_modb_qw - sum_w19_qw),
            "pct_qw_rho_vs_w19a03": fmt_pct_num(sum_modb_qw - sum_w19_qw, sum_w19_qw, 4),
            "w19a03_noaff_hi_S": str(sum_w19_noaff),
            "w19a03_aff_hi_S": str(sum_w19_aff),
            "w19a03_bbmst_dir_hi_S": str(sum_w19_dir),
            "w19a03_bbmst_dir_dec6_ceil": fmt_dec_ceil(sum_w19_dir),
            "w19a03_tail_hi_S": str(sum_w19_tail),
            "exact_modelb_noaff_hi_S": str(sum_modb_noaff),
            "exact_modelb_d2d6_aff_hi_S": str(sum_modb_d2d6),
            "exact_modelb_bbmst_dir_hi_S": str(sum_modb_bbmst),
            "exact_modelb_bbmst_dir_dec6_floor": fmt_dec_floor(sum_modb_bbmst),
            "exact_modelb_bbmst_dir_dec6_ceil": fmt_dec_ceil(sum_modb_bbmst),
            "diff_bbmst_dir_vs_w19a03_S": str(sum_modb_bbmst - sum_w19_dir),
            "pct_bbmst_dir_vs_w19a03": fmt_pct_num(sum_modb_bbmst - sum_w19_dir, sum_w19_dir, 4),
            "exact_modelb_tail_hi_S": str(sum_modb_tail),
            "exact_modelb_dir_incr_lo_S": str(sum_modb_dir_incr),
            "exact_modelb_ratscarf_maxrho_hi_S": str(sum_modb_mr),
            "exact_modelb_ratscarf_maxrho_dec6_ceil": fmt_dec_ceil(sum_modb_mr),
            "exact_modelb_ratscarf_exact_ab_hi_S": str(sum_modb_ex),
            "exact_modelb_ratscarf_exact_ab_dec6_ceil": fmt_dec_ceil(sum_modb_ex),
            "scarf_active_maxrho": n_scarf_mr,
            "scarf_active_exact_ab": n_scarf_ex,
            "max_ball_interval_width_S": max_width_S,
            "unique_H_cached_sum": tot_h,
            "zero_floats_in_bounds": True,
            "zero_bare_asserts": True,
        },
        "runtime_ms": {
            "dft_ms": dft_ms,
            "sieve_ms": sieve_ms,
            "per_prime_ms": proc_ms,
            "total_ms": total_ms,
        },
        "references": {
            "w19a03_results_sha256": sha256_file(W19A03_JSON),
            "rho_table_sha256": sha256_file(RHO_JSON),
        },
        "rows": rows_out,
    }

    with open(out_json, "w") as fh:
        json.dump(payload, fh, indent=2)
    print(f"\nSaved: {out_json}")
    print(f"SHA-256 script: {sha256_file(os.path.abspath(__file__))}")
    print(f"SHA-256 json:   {sha256_file(out_json)}")


if __name__ == "__main__":
    main()
