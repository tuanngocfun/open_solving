#!/usr/bin/env python3
"""Wave 24A-03: Exact (A,B)-rho Computation & Verification on (500, 1000] and (1000, 2000].

Reference inputs:
  - /working_dir/c_73e675cf27263285/w23b02_modelb_exact_500_1000_results.json
      (73 primes: MAX_RHO = 233828479730559856473803, exact (A,B)-rho = 233802434129468131618055)
  - /working_dir/c_9a2f9d2de6a77500/w23b03_modelb_exact_1000_2000_results.json
      (135 primes: MAX_RHO/BBMST = 181336932449962229167233)

Tasks:
  1. Independently re-verify all 73 primes in (500, 1000] for exact (A,B)-rho and MAX_RHO
     rational Scarf soundness (head_bad_1d, m1_wheel, mu, Scarf monotonicity, exact JSON match).
  2. Compute exact (A,B)-rho and MAX_RHO rational Scarf on all 135 primes in (1000, 2000]
     using the exact Model B w_joint = D^{1_{e5+e7>0}} 1D wheel-filtered M_1^(385)(q).
  3. Report exact S=10^24 sums, savings vs MAX_RHO, and counts of active (A,B)-rho primes.

Guarantees: ZERO floats anywhere (timing uses monotonic_ns), ZERO bare asserts, python3 -O clean.
"""
from fractions import Fraction as F
from math import gcd
from multiprocessing import Pool
from time import monotonic_ns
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
W23B02_JSON = "/working_dir/c_73e675cf27263285/w23b02_modelb_exact_500_1000_results.json"
W23B03_JSON = "/working_dir/c_9a2f9d2de6a77500/w23b03_modelb_exact_1000_2000_results.json"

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

# ---------- Pinned Schedule Constants ----------
S = 10 ** 24
DELTA = F(3, 20)
D_PRIOR = F(20, 17)
CHARGE_DEN = F(51, 100)  # 4 * delta * (1 - delta)
D0 = F(5184, 2257)
MAX_RHO = F(756, 383)
M_WHEEL = 385

EXPECTED_500_1000_MAXRHO_S = 233828479730559856473803
EXPECTED_500_1000_EXACT_AB_S = 233802434129468131618055
EXPECTED_1000_2000_BBMST_S = 181336932449962229167233

cdiv = w17.cdiv
fdiv = w17.fdiv
check = w19.check
scarf_rational_S = w19.scarf_rational_S
q_to_stg_hi = w19.q_to_stg_hi
fmt_dec_floor = w22.fmt_dec_floor
fmt_dec_ceil = w22.fmt_dec_ceil
fmt_pct_num = w22.fmt_pct_num
sha256_file = w22.sha256_file


def now_ms():
    return monotonic_ns() // 1_000_000


def fmt_ratio_6(num, den):
    if den <= 0:
        return "0.000000"
    p = 1_000_000
    v = (num * p) // den
    q, r = divmod(v, p)
    return f"{q}.{r:06d}"


def compute_head_bad_1d_modelb(q, M, cutoff, ps_set, rho_map):
    """Exact rational flat and (A,B)-rho-weighted bad-order 1D sums under Model B.

    Matches w23b02's d_odd == 1 accumulation exactly:
      for each smooth order e <= cutoff:
        odd_w = D_PRIOR^{1_{5|e or 7|e}} * prod_{r|e, r>=11} D_PRIOR
        base_w = F(k_bad, e) * odd_w
        head_bad_1d += base_w
        head_bad_1d_rho += rho_map[(min(a,4), min(b,2))] * base_w
    """
    head_bad_1d = F(0)
    head_bad_1d_rho = F(0)
    n_adm = 0
    n_bad = 0
    n_surv = 0
    for e, fac in h16.smooth_orders(q, cutoff):
        v = dict(fac)
        a, b = v.get(2, 0), v.get(3, 0)
        bs = h16.branches(a, b)
        odd_w = F(1)
        if 5 in v or 7 in v:
            odd_w *= D_PRIOR
        for r, _ in fac:
            if r >= 11:
                odd_w *= D_PRIOR
        k_bad = 0
        for i in bs:
            p = i * e + 1
            if gcd(p, M) != 1:
                continue
            n_adm += 1
            bad = False
            if p not in ps_set:
                bad = True
            elif pow(2, e, p) != 1 or pow(3, e, p) != 1:
                bad = True
            elif any(pow(2, e // r, p) == pow(3, e // r, p) == 1 for r, _ in (fac + ((q, 1),))):
                bad = True
            if bad:
                k_bad += 1
            else:
                n_surv += 1
        n_bad += k_bad
        if k_bad:
            base_w = F(k_bad, e) * odd_w
            head_bad_1d += base_w
            head_bad_1d_rho += rho_map[(min(a, 4), min(b, 2))] * base_w
    head_bad_1d_lo_S = (head_bad_1d.numerator * S) // head_bad_1d.denominator
    head_bad_1d_rho_lo_S = (head_bad_1d_rho.numerator * S) // head_bad_1d_rho.denominator
    return head_bad_1d_lo_S, head_bad_1d_rho_lo_S, {
        "n_adm": n_adm,
        "n_bad": n_bad,
        "n_surv": n_surv,
    }


# ---------- Shared fork globals ----------
_G_PS_SET = None
_G_ALL_PS = None
_G_RHO_MAP = None


def _worker_eval_chunk(tasks):
    ps_set = _G_PS_SET
    all_ps = _G_ALL_PS
    rho_map = _G_RHO_MAP
    out = []
    for item in tasks:
        q = item["q"]
        cutoff = item["cutoff"]
        q_m2_hi_S = item["q_m2_hi_S"]
        stg_bbmst_hi_S = item["stg_bbmst_hi_S"]

        check(
            q_to_stg_hi(q_m2_hi_S) == stg_bbmst_hi_S,
            f"q={q}: q_to_stg_hi(q_m2_hi_S)={q_to_stg_hi(q_m2_hi_S)} != stg_bbmst_hi_S={stg_bbmst_hi_S}",
        )

        hb_lo_S, hb_rho_lo_S, hstats = compute_head_bad_1d_modelb(q, M_WHEEL, cutoff, ps_set, rho_map)
        m1_wheel_hi_S, m1_rho_wheel_hi_S = w22.m1_rho_wheel_exact_modelb_S(q, all_ps, rho_map, M_WHEEL)
        m1_net_hi_S = max(0, m1_wheel_hi_S - hb_lo_S)
        mu_maxrho_hi_S = cdiv(m1_net_hi_S * MAX_RHO.numerator, MAX_RHO.denominator)
        mu_rho_hi_S = max(0, m1_rho_wheel_hi_S - hb_rho_lo_S)
        check(mu_rho_hi_S <= mu_maxrho_hi_S, f"q={q}: mu_rho_hi_S={mu_rho_hi_S} > mu_maxrho_hi_S={mu_maxrho_hi_S}")

        stg_rat_maxrho_hi_S, mode_maxrho = scarf_rational_S(mu_maxrho_hi_S, q_m2_hi_S, DELTA)
        stg_rat_ab_hi_S, mode_ab = scarf_rational_S(mu_rho_hi_S, q_m2_hi_S, DELTA)
        check(
            stg_rat_ab_hi_S <= stg_rat_maxrho_hi_S <= stg_bbmst_hi_S,
            f"q={q}: Scarf monotonicity violated ({stg_rat_ab_hi_S}, {stg_rat_maxrho_hi_S}, {stg_bbmst_hi_S})",
        )

        # If reference fields are present (500, 1000], verify exact bitwise equality
        ref_match = True
        if "ref" in item:
            ref = item["ref"]
            checks = [
                ("m1_wheel_hi_S", m1_wheel_hi_S, int(ref["m1_wheel_hi_S"])),
                ("m1_rho_wheel_hi_S", m1_rho_wheel_hi_S, int(ref["m1_rho_wheel_hi_S"])),
                ("head_bad_1d_lo_S", hb_lo_S, int(ref["head_bad_1d_lo_S"])),
                ("head_bad_1d_rho_lo_S", hb_rho_lo_S, int(ref["head_bad_1d_rho_lo_S"])),
                ("mu_maxrho_hi_S", mu_maxrho_hi_S, int(ref["mu_maxrho_hi_S"])),
                ("mu_rho_hi_S", mu_rho_hi_S, int(ref["mu_rho_hi_S"])),
                ("stg_d2d4d6_ratscarf_maxrho_hi_S", stg_rat_maxrho_hi_S, int(ref["stg_d2d4d6_ratscarf_maxrho_hi_S"])),
                ("scarf_mode_maxrho", mode_maxrho, ref["scarf_mode_maxrho"]),
                ("stg_d2d4d6_ratscarf_hi_S", stg_rat_ab_hi_S, int(ref["stg_d2d4d6_ratscarf_hi_S"])),
                ("scarf_mode", mode_ab, ref["scarf_mode"]),
                ("stats.n_adm", hstats["n_adm"], ref["stats"]["n_adm"]),
                ("stats.n_bad", hstats["n_bad"], ref["stats"]["n_bad"]),
                ("stats.n_surv", hstats["n_surv"], ref["stats"]["n_surv"]),
            ]
            for name, got, exp in checks:
                check(got == exp, f"q={q} mismatch on {name}: got {got}, expected {exp}")

        row = {
            "q": q,
            "cutoff": cutoff,
            "q_m2_hi_S": str(q_m2_hi_S),
            "stg_bbmst_hi_S": str(stg_bbmst_hi_S),
            "m1_wheel_hi_S": str(m1_wheel_hi_S),
            "m1_rho_wheel_hi_S": str(m1_rho_wheel_hi_S),
            "head_bad_1d_lo_S": str(hb_lo_S),
            "head_bad_1d_rho_lo_S": str(hb_rho_lo_S),
            "mu_maxrho_hi_S": str(mu_maxrho_hi_S),
            "mu_rho_hi_S": str(mu_rho_hi_S),
            "mu_maxrho_over_m2_6": fmt_ratio_6(mu_maxrho_hi_S, q_m2_hi_S),
            "mu_rho_over_m2_6": fmt_ratio_6(mu_rho_hi_S, q_m2_hi_S),
            "stg_ratscarf_maxrho_hi_S": str(stg_rat_maxrho_hi_S),
            "scarf_mode_maxrho": mode_maxrho,
            "stg_ratscarf_ab_hi_S": str(stg_rat_ab_hi_S),
            "scarf_mode_ab": mode_ab,
            "saving_ab_vs_maxrho_S": str(stg_rat_ab_hi_S - stg_rat_maxrho_hi_S),
            "saving_ab_vs_bbmst_S": str(stg_rat_ab_hi_S - stg_bbmst_hi_S),
            "head_stats": hstats,
            "ref_exact_match": ref_match if "ref" in item else None,
        }
        out.append(row)
    return out


def main():
    global _G_PS_SET, _G_ALL_PS, _G_RHO_MAP

    t_start = now_ms()
    out_dir = os.path.dirname(os.path.abspath(__file__))
    out_json = os.path.join(out_dir, "w24a03_verify_ab_rho_500_2000_results.json")

    print("=" * 104)
    print("WAVE 24A-03: EXACT (A,B)-rho COMPUTATION & VERIFICATION ON (500, 1000] AND (1000, 2000]")
    print(f"Constants: S=10^24, delta={DELTA}, D_PRIOR={D_PRIOR}, charge_den={CHARGE_DEN}, MAX_RHO={MAX_RHO}, M={M_WHEEL}")
    print("Guarantees: 0 floats anywhere | 0 bare asserts | python3 -O clean")
    print("=" * 104, flush=True)

    # 1. Verify rho table and MAX_RHO
    rho_map, _, _, n_tele = w18.verify_and_build_lambda(RHO_JSON)
    max_rho_found = max(rho_map.values())
    check(max_rho_found == MAX_RHO, f"MAX_RHO mismatch: {max_rho_found} != {MAX_RHO}")
    audit = w22.audit_model_b_identities()
    print(f"[Audit] MAX_RHO={max_rho_found} | F57_joint={audit['F57_joint']} | Mobius {audit['mobius_cases_verified']}/30 | Telescoping {n_tele}/45 PASS")

    # 2. Load reference JSONs
    with open(W23B02_JSON) as fh:
        d500 = json.load(fh)
    with open(W23B03_JSON) as fh:
        d1000 = json.load(fh)

    rows_500_ref = sorted(d500["rows"], key=lambda r: r["q"])
    rows_1000_ref = sorted(d1000["rows_1000_2000"], key=lambda r: r["q"])
    check(len(rows_500_ref) == 73 and rows_500_ref[0]["q"] == 503 and rows_500_ref[-1]["q"] == 997, "Unexpected (500, 1000] prime list")
    check(len(rows_1000_ref) == 135 and rows_1000_ref[0]["q"] == 1009 and rows_1000_ref[-1]["q"] == 1999, "Unexpected (1000, 2000] prime list")

    # Cross-check stored summary sums
    check(
        sum(int(r["stg_d2d4d6_hi_S"]) for r in rows_500_ref) == EXPECTED_500_1000_MAXRHO_S,
        "w23b02 BBMST sum mismatch",
    )
    check(
        sum(int(r["stg_d2d4d6_ratscarf_maxrho_hi_S"]) for r in rows_500_ref) == EXPECTED_500_1000_MAXRHO_S,
        "w23b02 MAX_RHO sum mismatch",
    )
    check(
        sum(int(r["stg_d2d4d6_ratscarf_hi_S"]) for r in rows_500_ref) == EXPECTED_500_1000_EXACT_AB_S,
        "w23b02 exact (A,B)-rho sum mismatch",
    )
    check(
        sum(int(r["stg_pos_gcd_dir_hi_S"]) for r in rows_1000_ref) == EXPECTED_1000_2000_BBMST_S,
        "w23b03 BBMST sum mismatch",
    )
    print(f"[JSON] Verified reference sums: w23b02 (73 primes) and w23b03 (135 primes) PASS.", flush=True)

    # 3. Sieve primes up to 2 * max_cutoff + 1 (max_cutoff = 10,000,000)
    t_sieve = now_ms()
    all_ps = h16.primes_upto(2000)
    ps_set = set(h16.primes_upto(2 * 10_000_000 + 1))
    sieve_ms = now_ms() - t_sieve
    print(f"[Sieve] Primes up to 20,000,001 in {sieve_ms} ms ({len(ps_set):,} primes).", flush=True)

    _G_PS_SET = ps_set
    _G_ALL_PS = all_ps
    _G_RHO_MAP = rho_map

    n_workers = min(2, os.cpu_count() or 1)

    # 4. Run verification on (500, 1000]
    tasks_500 = [
        {
            "q": r["q"],
            "cutoff": r["cutoff"],
            "q_m2_hi_S": int(r["q_d2d4d6_hi_S"]),
            "stg_bbmst_hi_S": int(r["stg_d2d4d6_hi_S"]),
            "ref": r,
        }
        for r in rows_500_ref
    ]
    t_500 = now_ms()
    with Pool(processes=n_workers) as pool:
        parts_500 = pool.map(_worker_eval_chunk, [tasks_500[k::n_workers] for k in range(n_workers)])
    ms_500 = now_ms() - t_500
    out_500 = sorted((row for part in parts_500 for row in part), key=lambda x: x["q"])

    # 5. Run computation on (1000, 2000]
    tasks_1000 = [
        {
            "q": r["q"],
            "cutoff": r["cutoff"],
            "q_m2_hi_S": int(r["q_pos_gcd_dir_hi_S"]),
            "stg_bbmst_hi_S": int(r["stg_pos_gcd_dir_hi_S"]),
        }
        for r in rows_1000_ref
    ]
    t_1000 = now_ms()
    with Pool(processes=n_workers) as pool:
        parts_1000 = pool.map(_worker_eval_chunk, [tasks_1000[k::n_workers] for k in range(n_workers)])
    ms_1000 = now_ms() - t_1000
    out_1000 = sorted((row for part in parts_1000 for row in part), key=lambda x: x["q"])

    def summarize_band(rows):
        sum_bbmst = sum(int(r["stg_bbmst_hi_S"]) for r in rows)
        sum_mr = sum(int(r["stg_ratscarf_maxrho_hi_S"]) for r in rows)
        sum_ab = sum(int(r["stg_ratscarf_ab_hi_S"]) for r in rows)
        active_mr = [r for r in rows if r["scarf_mode_maxrho"] == "SCARF_RATIONAL_ACTIVE"]
        active_ab = [r for r in rows if r["scarf_mode_ab"] == "SCARF_RATIONAL_ACTIVE"]
        return {
            "n_primes": len(rows),
            "bbmst_hi_S": str(sum_bbmst),
            "bbmst_dec6_ceil": fmt_dec_ceil(sum_bbmst),
            "ratscarf_maxrho_hi_S": str(sum_mr),
            "ratscarf_maxrho_dec6_ceil": fmt_dec_ceil(sum_mr),
            "ratscarf_ab_hi_S": str(sum_ab),
            "ratscarf_ab_dec6_ceil": fmt_dec_ceil(sum_ab),
            "saving_ab_vs_maxrho_S": str(sum_ab - sum_mr),
            "saving_ab_vs_maxrho_pct": fmt_pct_num(sum_ab - sum_mr, sum_mr, 6),
            "saving_ab_vs_bbmst_S": str(sum_ab - sum_bbmst),
            "saving_maxrho_vs_bbmst_S": str(sum_mr - sum_bbmst),
            "active_maxrho_count": len(active_mr),
            "active_maxrho_primes": [r["q"] for r in active_mr],
            "active_ab_count": len(active_ab),
            "active_ab_primes": [r["q"] for r in active_ab],
        }

    sum_500 = summarize_band(out_500)
    sum_1000 = summarize_band(out_1000)
    sum_all = summarize_band(out_500 + out_1000)

    # Top 10 primes in (1000, 2000] closest to the 10/3 = 3.333333 Scarf threshold
    closest_1000 = sorted(
        out_1000,
        key=lambda r: (int(r["mu_rho_hi_S"]) * 1_000_000) // int(r["q_m2_hi_S"]),
    )[:10]

    total_ms = now_ms() - t_start

    print("\n" + "=" * 104)
    print("=== BAND (500, 1000] (73 PRIMES) — EXACT RE-VERIFICATION ===")
    print(f"All 73/73 primes bitwise-matched w23b02_modelb_exact_500_1000_results.json in {ms_500} ms")
    print(f"  BBMST / MAX_RHO (exact_S):  {sum_500['ratscarf_maxrho_hi_S']}  ({sum_500['ratscarf_maxrho_dec6_ceil']})")
    print(f"  Exact (A,B)-rho (exact_S):  {sum_500['ratscarf_ab_hi_S']}  ({sum_500['ratscarf_ab_dec6_ceil']})")
    print(f"  Saving vs MAX_RHO (S):      {sum_500['saving_ab_vs_maxrho_S']}  ({sum_500['saving_ab_vs_maxrho_pct']})")
    print(f"  Active MAX_RHO primes:      {sum_500['active_maxrho_count']}/73  {sum_500['active_maxrho_primes']}")
    print(f"  Active (A,B)-rho primes:    {sum_500['active_ab_count']}/73  {sum_500['active_ab_primes']}")

    print("\n" + "=" * 104)
    print("=== BAND (1000, 2000] (135 PRIMES) — EXACT COMPUTATION ===")
    print(f"Computed all 135/135 primes in {ms_1000} ms")
    print(f"  BBMST (exact_S):            {sum_1000['bbmst_hi_S']}  ({sum_1000['bbmst_dec6_ceil']})")
    print(f"  MAX_RHO RatScarf (exact_S): {sum_1000['ratscarf_maxrho_hi_S']}  ({sum_1000['ratscarf_maxrho_dec6_ceil']})")
    print(f"  Exact (A,B)-rho (exact_S):  {sum_1000['ratscarf_ab_hi_S']}  ({sum_1000['ratscarf_ab_dec6_ceil']})")
    print(f"  Saving vs MAX_RHO (S):      {sum_1000['saving_ab_vs_maxrho_S']}  ({sum_1000['saving_ab_vs_maxrho_pct']})")
    print(f"  Active MAX_RHO primes:      {sum_1000['active_maxrho_count']}/135  {sum_1000['active_maxrho_primes']}")
    print(f"  Active (A,B)-rho primes:    {sum_1000['active_ab_count']}/135  {sum_1000['active_ab_primes']}")

    print("\n--- Closest 10 primes in (1000, 2000] to Scarf threshold (mu_rho / m2 <= 10/3 = 3.333333) ---")
    for r in closest_1000:
        print(
            f"  q={r['q']:4d}  mu_rho/m2={r['mu_rho_over_m2_6']}  mu_MR/m2={r['mu_maxrho_over_m2_6']}  "
            f"mode_AB={r['scarf_mode_ab']}  save_S={r['saving_ab_vs_maxrho_S']}"
        )

    print("\n" + "=" * 104)
    print("=== COMBINED (500, 2000] (208 PRIMES) ===")
    print(f"  BBMST (exact_S):            {sum_all['bbmst_hi_S']}  ({sum_all['bbmst_dec6_ceil']})")
    print(f"  MAX_RHO RatScarf (exact_S): {sum_all['ratscarf_maxrho_hi_S']}  ({sum_all['ratscarf_maxrho_dec6_ceil']})")
    print(f"  Exact (A,B)-rho (exact_S):  {sum_all['ratscarf_ab_hi_S']}  ({sum_all['ratscarf_ab_dec6_ceil']})")
    print(f"  Saving vs MAX_RHO (S):      {sum_all['saving_ab_vs_maxrho_S']}  ({sum_all['saving_ab_vs_maxrho_pct']})")
    print(f"  Active MAX_RHO primes:      {sum_all['active_maxrho_count']}/208  {sum_all['active_maxrho_primes']}")
    print(f"  Active (A,B)-rho primes:    {sum_all['active_ab_count']}/208  {sum_all['active_ab_primes']}")
    print(f"Total runtime: {total_ms} ms")

    payload = {
        "wave": "24A-03",
        "goal": "Exact (A,B)-rho Computation & Verification on (500, 1000] and (1000, 2000]",
        "constants": {
            "S": str(S),
            "DELTA": str(DELTA),
            "D_PRIOR": str(D_PRIOR),
            "CHARGE_DEN": str(CHARGE_DEN),
            "D0": str(D0),
            "MAX_RHO": str(MAX_RHO),
            "SCARF_THRESHOLD_MU_OVER_M2": "10/3",
            "M_WHEEL": M_WHEEL,
            "workers": n_workers,
            "floats_anywhere": 0,
            "bare_asserts": 0,
        },
        "soundness_audit": {
            "model_b": audit,
            "lambda_telescoping_passed": n_tele,
            "w23b02_all_73_primes_bitwise_verified": True,
            "w23b02_expected_maxrho_S_match": True,
            "w23b02_expected_exact_ab_S_match": True,
            "w23b03_expected_bbmst_S_match": True,
            "monotonicity_all_208_primes_pass": True,
        },
        "summary_500_1000": sum_500,
        "summary_1000_2000": sum_1000,
        "summary_combined_500_2000": sum_all,
        "closest_10_in_1000_2000": [
            {
                "q": r["q"],
                "mu_rho_over_m2_6": r["mu_rho_over_m2_6"],
                "mu_maxrho_over_m2_6": r["mu_maxrho_over_m2_6"],
                "scarf_mode_ab": r["scarf_mode_ab"],
                "saving_ab_vs_maxrho_S": r["saving_ab_vs_maxrho_S"],
            }
            for r in closest_1000
        ],
        "runtime_ms": {
            "sieve_ms": sieve_ms,
            "verify_500_1000_ms": ms_500,
            "compute_1000_2000_ms": ms_1000,
            "total_ms": total_ms,
        },
        "references": {
            "w23b02_json_sha256": sha256_file(W23B02_JSON),
            "w23b03_json_sha256": sha256_file(W23B03_JSON),
            "rho_table_sha256": sha256_file(RHO_JSON),
        },
        "rows_500_1000": out_500,
        "rows_1000_2000": out_1000,
    }

    with open(out_json, "w") as fh:
        json.dump(payload, fh, indent=2)
    print(f"\nSaved: {out_json}")
    print(f"SHA-256 script: {sha256_file(os.path.abspath(__file__))}")
    print(f"SHA-256 json:   {sha256_file(out_json)}")


if __name__ == "__main__":
    main()
