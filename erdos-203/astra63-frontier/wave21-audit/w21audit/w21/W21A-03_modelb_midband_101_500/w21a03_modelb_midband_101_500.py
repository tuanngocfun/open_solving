#!/usr/bin/env python3
"""Wave 21A-03 (Goal 1): Model B DFT Mid-Band [101, 500] at delta = 0.15.

Computes exact S = 10^24 pure-integer-ball Model B bounds using:
  F_5(20/17) = 69/34, F_7(20/17) = 253/153, F_5*F_7 = 5819/1734
  F_{5,7}^{joint}(20/17) = 1 + (23/12) * (20/17) = 166/51
  Phi_joint(0.15) = (166/51) / (5819/1734) = 5644/5819

Exact soundness checks across ALL 70 primes in [101, 500]:
  1. Verifies exact W20A-03 ([101, 250], 28 primes) and W20A-04 ((250, 500], 42 primes)
     baselines against w19a02_dft_cache.json (B = 10^40, S = 10^24, M = 385).
  2. Applies Phi_joint(0.15) = 5644/5819 componentwise with directed rounding on M_2:
       q_modelb_comp_hi_S = ceil(Phi * qw_rho_hi_S) - floor(Phi * corr_lo_S) - floor(Phi * comb_save_lo_S)
     and cross-checks against q_modelb_net_hi_S = ceil(Phi * q_final_hi_S).
  3. Keeps mu_hi_S UNSCALED (since Phi_joint is the M_2 second-moment distortion ratio,
     and RatScarf(mu, m2) is non-decreasing in mu for mu <= mu* = m2 / (2 * delta)).
     Records every prime where mu* / Scarf clamping mode flips vs W20A-03+04!
  4. Compares against naive homogeneous scaling ceil(Phi * baseline_ratscarf) to quantify
     the exact soundness cost of unscaled mu_hi (including clamping flips).
  5. Reports W20A-03's secondary exact (A, B)-rho mu_hi track separately so it is not
     conflated with the pinned MAX_RHO track (0.399520 + 0.272847 = 0.672367).

Guarantees: ZERO floats, ZERO bare assert statements, python3 -O safe.
"""
from fractions import Fraction as F
import hashlib
import json
import os

# ---------- Reference Paths ----------
W20A03_JSON = "/working_dir/c_f1747e554a7d588a/wave20_pkg/W20A-03_mid_101_250/w20a03_midband_101_250_results.json"
W20A04_JSON = "/working_dir/c_f1747e554a7d588a/wave20_pkg/W20A-04_mid_250_500/w20a04_midband_250_500_results.json"
W19A02_DFT_CACHE = "/working_dir/c_f1747e554a7d588a/wave19_pkg/W19A-02/w19a02_dft_cache.json"

OUT_DIR = "/working_dir/c_2e9d32df76bfade7"
OUT_JSON = os.path.join(OUT_DIR, "w21a03_modelb_midband_101_500_results.json")

# ---------- Exact Rational Constants ----------
S = 10 ** 24
B = 10 ** 40
M_WHEEL = 385
DELTA = F(3, 20)
D_PRIOR = F(20, 17)
CHARGE_DEN = F(51, 100)  # 4 * delta * (1 - delta)
MAX_RHO = F(756, 383)
L5 = F(15, 8)
L7 = F(14, 9)
JOINT_SLOPE = L5 * L7 - 1  # 23/12


def check(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def cdiv(a, b):
    check(b > 0, "cdiv denominator must be positive")
    return -((-a) // b)


def fdiv(a, b):
    check(b > 0, "fdiv denominator must be positive")
    return a // b


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def F_r(r, D_r):
    return 1 + D_r * F(3 * r - 1, (r - 1) ** 2)


def fmt_dec(scaled_int, scale=S, places=6):
    neg = scaled_int < 0
    v = -scaled_int if neg else scaled_int
    q, r = divmod(v, scale)
    frac_scaled = (r * (10 ** places)) // scale
    return f"{'-' if neg else ''}{q}.{frac_scaled:0{places}d}"


def fmt_dec_ceil(scaled_int, scale=S, places=6):
    neg = scaled_int < 0
    v = -scaled_int if neg else scaled_int
    mult = 10 ** places
    if neg:
        units = (v * mult) // scale
        q, r = divmod(units, mult)
        return f"-{q}.{r:0{places}d}"
    units = cdiv(v * mult, scale)
    q, r = divmod(units, mult)
    return f"{q}.{r:0{places}d}"


def fmt_pct_num(num, den, places=4):
    if den == 0:
        return "0." + "0" * places + "%"
    neg = (num < 0) ^ (den < 0)
    an = -num if num < 0 else num
    ad = -den if den < 0 else den
    scaled = (an * 100 * (10 ** places)) // ad
    q, r = divmod(scaled, 10 ** places)
    return f"{'-' if neg else ''}{q}.{r:0{places}d}%"


def q_to_stg_hi(q_S):
    return cdiv(q_S * CHARGE_DEN.denominator, CHARGE_DEN.numerator)


def scarf_rational_S(mu_hi_S, m2_hi_S, delta):
    if mu_hi_S <= 0 or m2_hi_S <= 0:
        return 0, "ZERO"
    dn, dd = delta.numerator, delta.denominator
    one_minus_num = dd - dn
    if 2 * dn * mu_hi_S <= dd * m2_hi_S:
        num = dd * mu_hi_S * m2_hi_S - dn * mu_hi_S * mu_hi_S
        den = one_minus_num * m2_hi_S
        return cdiv(num, den), "SCARF_RATIONAL_ACTIVE"
    num = m2_hi_S * dd * dd
    den = 4 * dn * one_minus_num
    return cdiv(num, den), "BBMST_CLAMP_MU_GE_STAR"


def mu_star_floor_S(m2_hi_S, delta):
    return fdiv(m2_hi_S * delta.denominator, 2 * delta.numerator)


def eval_row(r, band, dc_hi, dc_lo, mu_key, m2_key, corr_key, comb_key, base_bbmst_key, base_rat_key, phi):
    q = int(r["q"])
    pn, pd = phi.numerator, phi.denominator

    qw_hi_S = int(r["ball_qw_rho_hi_S"])
    qw_lo_S = int(r["ball_qw_rho_lo_S"])
    check(qw_hi_S == dc_hi[q] and qw_lo_S == dc_lo[q], f"q={q}: DFT cache mismatch")

    corr_lo_S = int(r[corr_key])
    comb_lo_S = int(r[comb_key])
    q_final_base_S = int(r[m2_key])
    mu_hi_S = int(r[mu_key])

    # Verify exact component identity in baseline: q_final_base_S = qw_hi_S - corr_lo_S - comb_lo_S
    check(
        qw_hi_S - corr_lo_S - comb_lo_S == q_final_base_S,
        f"q={q}: baseline identity mismatch ({qw_hi_S} - {corr_lo_S} - {comb_lo_S} != {q_final_base_S})",
    )

    # Verify exact baseline BBMST and RatScarf reproduction
    base_bbmst_S = int(r[base_bbmst_key])
    base_rat_S = int(r[base_rat_key])
    repro_bbmst_S = q_to_stg_hi(q_final_base_S)
    repro_rat_S, base_mode = scarf_rational_S(mu_hi_S, q_final_base_S, DELTA)
    check(repro_bbmst_S == base_bbmst_S, f"q={q}: BBMST repro mismatch")
    check(repro_rat_S == base_rat_S, f"q={q}: RatScarf repro mismatch ({repro_rat_S} vs {base_rat_S})")

    # Model B directed-rounding componentwise scaling of M_2 (pure-integer-ball sound)
    qw_hi_b_S = cdiv(qw_hi_S * pn, pd)
    corr_lo_b_S = fdiv(corr_lo_S * pn, pd)
    comb_lo_b_S = fdiv(comb_lo_S * pn, pd)
    q_b_comp_hi_S = qw_hi_b_S - corr_lo_b_S - comb_lo_b_S
    q_b_net_hi_S = cdiv(q_final_base_S * pn, pd)
    check(q_b_comp_hi_S >= q_b_net_hi_S >= 0, f"q={q}: componentwise rounding not >= net rounding")
    check(q_b_comp_hi_S - q_b_net_hi_S <= 2, f"q={q}: unexpected rounding gap {q_b_comp_hi_S - q_b_net_hi_S}")

    # Model B stage charges (sound: mu_hi UNSCALED, m2 scaled by Phi_joint)
    stg_b_bbmst_S = q_to_stg_hi(q_b_comp_hi_S)
    stg_b_rat_S, mode_b = scarf_rational_S(mu_hi_S, q_b_comp_hi_S, DELTA)
    check(stg_b_rat_S <= stg_b_bbmst_S, f"q={q}: Model B RatScarf > BBMST")
    check(stg_b_rat_S <= base_rat_S, f"q={q}: Model B RatScarf > baseline")

    # Compare against naive homogeneous scaling ceil(Phi * baseline_rat)
    stg_b_homog_S = cdiv(base_rat_S * pn, pd)
    check(stg_b_rat_S >= stg_b_homog_S, f"q={q}: unscaled-mu Model B unexpectedly < homogeneous")

    # Threshold tracking
    mu_star_base_S = mu_star_floor_S(q_final_base_S, DELTA)
    mu_star_b_S = mu_star_floor_S(q_b_comp_hi_S, DELTA)
    flipped = mode_b != base_mode

    return {
        "q": q,
        "band": band,
        "ball_qw_rho_hi_S": str(qw_hi_S),
        "ball_qw_rho_width_S": qw_hi_S - qw_lo_S,
        "corr_lo_base_S": str(corr_lo_S),
        "comb_save_lo_base_S": str(comb_lo_S),
        "q_final_base_hi_S": str(q_final_base_S),
        "mu_hi_S": str(mu_hi_S),
        "mu_star_base_S": str(mu_star_base_S),
        "mu_star_modelb_S": str(mu_star_b_S),
        "q_qw_modelb_hi_S": str(qw_hi_b_S),
        "corr_lo_modelb_S": str(corr_lo_b_S),
        "comb_save_lo_modelb_S": str(comb_lo_b_S),
        "q_final_modelb_comp_hi_S": str(q_b_comp_hi_S),
        "q_final_modelb_net_hi_S": str(q_b_net_hi_S),
        "comp_minus_net_ulp_S": q_b_comp_hi_S - q_b_net_hi_S,
        "stg_base_bbmst_hi_S": str(base_bbmst_S),
        "stg_base_ratscarf_hi_S": str(base_rat_S),
        "scarf_mode_base": base_mode,
        "stg_modelb_bbmst_hi_S": str(stg_b_bbmst_S),
        "stg_modelb_ratscarf_hi_S": str(stg_b_rat_S),
        "scarf_mode_modelb": mode_b,
        "scarf_mode_flipped": flipped,
        "stg_modelb_homog_hi_S": str(stg_b_homog_S),
        "soundness_gap_vs_homog_S": str(stg_b_rat_S - stg_b_homog_S),
        "delta_modelb_vs_base_S": str(stg_b_rat_S - base_rat_S),
    }


def summarize_rows(rows, label):
    sum_base_bbmst = sum(int(r["stg_base_bbmst_hi_S"]) for r in rows)
    sum_base_rat = sum(int(r["stg_base_ratscarf_hi_S"]) for r in rows)
    sum_b_bbmst = sum(int(r["stg_modelb_bbmst_hi_S"]) for r in rows)
    sum_b_rat = sum(int(r["stg_modelb_ratscarf_hi_S"]) for r in rows)
    sum_b_homog = sum(int(r["stg_modelb_homog_hi_S"]) for r in rows)
    flips = [r["q"] for r in rows if r["scarf_mode_flipped"]]
    n_active_base = sum(1 for r in rows if r["scarf_mode_base"] == "SCARF_RATIONAL_ACTIVE")
    n_active_b = sum(1 for r in rows if r["scarf_mode_modelb"] == "SCARF_RATIONAL_ACTIVE")
    max_comp_gap = max(r["comp_minus_net_ulp_S"] for r in rows)
    return {
        "label": label,
        "n_primes": len(rows),
        "base_bbmst_hi_S": str(sum_base_bbmst),
        "base_bbmst_hi_dec6_ceil": fmt_dec_ceil(sum_base_bbmst, S, 6),
        "base_ratscarf_hi_S": str(sum_base_rat),
        "base_ratscarf_hi_dec6_floor": fmt_dec(sum_base_rat, S, 6),
        "base_ratscarf_hi_dec6_ceil": fmt_dec_ceil(sum_base_rat, S, 6),
        "modelb_bbmst_hi_S": str(sum_b_bbmst),
        "modelb_bbmst_hi_dec6_ceil": fmt_dec_ceil(sum_b_bbmst, S, 6),
        "modelb_ratscarf_hi_S": str(sum_b_rat),
        "modelb_ratscarf_hi_dec6_floor": fmt_dec(sum_b_rat, S, 6),
        "modelb_ratscarf_hi_dec6_ceil": fmt_dec_ceil(sum_b_rat, S, 6),
        "modelb_homog_hi_S": str(sum_b_homog),
        "modelb_homog_hi_dec6_ceil": fmt_dec_ceil(sum_b_homog, S, 6),
        "delta_modelb_vs_base_S": str(sum_b_rat - sum_base_rat),
        "delta_modelb_vs_base_dec6": fmt_dec(sum_b_rat - sum_base_rat, S, 6),
        "pct_modelb_vs_base": fmt_pct_num(sum_b_rat - sum_base_rat, sum_base_rat, 4),
        "soundness_gap_vs_homog_S": str(sum_b_rat - sum_b_homog),
        "soundness_gap_vs_homog_dec6": fmt_dec(sum_b_rat - sum_b_homog, S, 6),
        "scarf_active_base": n_active_base,
        "scarf_active_modelb": n_active_b,
        "bbmst_clamp_base": len(rows) - n_active_base,
        "bbmst_clamp_modelb": len(rows) - n_active_b,
        "flipped_primes": flips,
        "n_flipped": len(flips),
        "max_comp_minus_net_ulp_S": max_comp_gap,
    }


def main():
    # 1. Verify exact Model B factor Phi_joint(0.15)
    f5 = F_r(5, D_PRIOR)
    f7 = F_r(7, D_PRIOR)
    f5_f7 = f5 * f7
    f57_joint = 1 + JOINT_SLOPE * D_PRIOR
    phi_joint = f57_joint / f5_f7
    check(f5_f7 == F(5819, 1734), f"Unexpected F5*F7: {f5_f7}")
    check(f57_joint == F(166, 51), f"Unexpected F57_joint: {f57_joint}")
    check(phi_joint == F(5644, 5819), f"Unexpected Phi_joint: {phi_joint}")

    # 2. Load reference artifacts and record SHA-256s
    sha_03 = sha256_file(W20A03_JSON)
    sha_04 = sha256_file(W20A04_JSON)
    sha_dc = sha256_file(W19A02_DFT_CACHE)
    with open(W20A03_JSON, "r", encoding="utf-8") as fh:
        d03 = json.load(fh)
    with open(W20A04_JSON, "r", encoding="utf-8") as fh:
        d04 = json.load(fh)
    with open(W19A02_DFT_CACHE, "r", encoding="utf-8") as fh:
        dc = json.load(fh)

    check(dc["S"] == str(S) and dc["B"] == str(B) and dc["M_WHEEL"] == M_WHEEL, "DFT cache constants mismatch")
    dc_hi = {int(k): int(v) for k, v in dc["qw_rho_hi_S"].items()}
    dc_lo = {int(k): int(v) for k, v in dc["qw_rho_lo_S"].items()}

    # 3. Primary MAX_RHO track: W20A-03 (28 primes, 0.399520) + W20A-04 (42 primes, 0.272847)
    rows_101_250 = [
        eval_row(
            r, "[101, 250]", dc_hi, dc_lo,
            mu_key="mu_maxrho_hi_S",
            m2_key="q_d2d4d6_hi_S",
            corr_key="corr_d2d6_lo_S",
            comb_key="comb_aff_dir_save_lo_S",
            base_bbmst_key="stg_d2d4d6_hi_S",
            base_rat_key="stg_d2d4d6_ratscarf_maxrho_hi_S",
            phi=phi_joint,
        )
        for r in sorted(d03["rows"], key=lambda x: int(x["q"]))
    ]
    rows_251_500 = [
        eval_row(
            r, "(250, 500]", dc_hi, dc_lo,
            mu_key="mu_hi_S",
            m2_key="q_d2d4_hi_S",
            corr_key="corr_d2_lo_S",
            comb_key="comb_aff_dir_save_lo_S",
            base_bbmst_key="stg_d2d4_hi_S",
            base_rat_key="stg_d2d4_ratscarf_hi_S",
            phi=phi_joint,
        )
        for r in sorted(d04["rows"], key=lambda x: int(x["q"]))
    ]
    check(len(rows_101_250) == 28, "Expected 28 primes in [101, 250]")
    check(len(rows_251_500) == 42, "Expected 42 primes in (250, 500]")
    qs_all = [r["q"] for r in rows_101_250] + [r["q"] for r in rows_251_500]
    check(len(set(qs_all)) == 70 and qs_all[0] == 101 and qs_all[-1] == 499, "Prime coverage mismatch")

    rows_combined = rows_101_250 + rows_251_500
    sum_101_250 = summarize_rows(rows_101_250, "[101, 250] (28 primes, MAX_RHO)")
    sum_251_500 = summarize_rows(rows_251_500, "(250, 500] (42 primes, MAX_RHO)")
    sum_combined = summarize_rows(rows_combined, "[101, 500] (70 primes, MAX_RHO)")

    # Cross-check exact baseline totals against W20A-03 and W20A-04 summary fields
    check(
        sum_101_250["base_ratscarf_hi_S"] == d03["summary"]["d2d4d6_ratscarf_maxrho_hi_S"],
        "W20A-03 MAX_RHO summary total mismatch",
    )
    check(
        sum_251_500["base_ratscarf_hi_S"] == d04["summary"]["d2d4_ratscarf_hi_S"],
        "W20A-04 MAX_RHO summary total mismatch",
    )

    # 4. Secondary exact (A, B)-rho track on [101, 250] from W20A-03 (for completeness)
    rows_101_250_abrho = [
        eval_row(
            r, "[101, 250]_ABrho", dc_hi, dc_lo,
            mu_key="mu_rho_hi_S",
            m2_key="q_d2d4d6_hi_S",
            corr_key="corr_d2d6_lo_S",
            comb_key="comb_aff_dir_save_lo_S",
            base_bbmst_key="stg_d2d4d6_hi_S",
            base_rat_key="stg_d2d4d6_ratscarf_hi_S",
            phi=phi_joint,
        )
        for r in sorted(d03["rows"], key=lambda x: int(x["q"]))
    ]
    sum_101_250_abrho = summarize_rows(rows_101_250_abrho, "[101, 250] (28 primes, exact (A,B)-rho)")
    check(
        sum_101_250_abrho["base_ratscarf_hi_S"] == d03["summary"]["d2d4d6_ratscarf_hi_S"],
        "W20A-03 exact (A,B)-rho summary total mismatch",
    )

    # 5. Print concise exact report
    print("=== WAVE 21A-03: MODEL B DFT MID-BAND [101, 500] AT DELTA = 0.15 ===")
    print(f"F_5(20/17)={f5}, F_7(20/17)={f7}, F_5*F_7={f5_f7}")
    print(f"F_57_joint(20/17)={f57_joint}, Phi_joint(0.15)={phi_joint}")
    print(f"Soundness: M_2 scaled componentwise by {phi_joint} (directed ceil/floor); mu_hi UNSCALED.\n")
    for s in (sum_101_250, sum_251_500, sum_combined, sum_101_250_abrho):
        print(f"--- {s['label']} ---")
        print(f"  Base RatScarf:    {s['base_ratscarf_hi_S']}  (ceil6={s['base_ratscarf_hi_dec6_ceil']})")
        print(f"  Model B RatScarf: {s['modelb_ratscarf_hi_S']}  (ceil6={s['modelb_ratscarf_hi_dec6_ceil']})")
        print(f"  Model B Homog:    {s['modelb_homog_hi_S']}  (ceil6={s['modelb_homog_hi_dec6_ceil']})")
        print(f"  Delta vs Base:    {s['delta_modelb_vs_base_S']}  ({s['delta_modelb_vs_base_dec6']}, {s['pct_modelb_vs_base']})")
        print(f"  Soundness vs Hom: +{s['soundness_gap_vs_homog_S']}  ({s['soundness_gap_vs_homog_dec6']})")
        print(f"  Scarf active:     {s['scarf_active_base']}/{s['n_primes']} -> {s['scarf_active_modelb']}/{s['n_primes']} | flips={s['flipped_primes']}")
        print(f"  Max comp-net ulp: {s['max_comp_minus_net_ulp_S']} (at S=10^24)")

    out = {
        "wave": "21A-03",
        "goal": "Model B DFT Mid-Band [101, 500] at delta = 0.15",
        "constants": {
            "S": str(S),
            "B": str(B),
            "M_WHEEL": M_WHEEL,
            "DELTA": str(DELTA),
            "D_PRIOR": str(D_PRIOR),
            "CHARGE_DEN": str(CHARGE_DEN),
            "MAX_RHO": str(MAX_RHO),
            "F5_20_17": str(f5),
            "F7_20_17": str(f7),
            "F5_F7_base": str(f5_f7),
            "F57_joint_20_17": str(f57_joint),
            "Phi_joint_015": str(phi_joint),
        },
        "references": {
            "w20a03_results_path": W20A03_JSON,
            "w20a03_results_sha256": sha_03,
            "w20a04_results_path": W20A04_JSON,
            "w20a04_results_sha256": sha_04,
            "w19a02_dft_cache_path": W19A02_DFT_CACHE,
            "w19a02_dft_cache_sha256": sha_dc,
        },
        "soundness_checks": {
            "all_70_dft_cache_matched": True,
            "all_70_component_identities_matched": True,
            "all_70_baseline_ratscarf_reproduced": True,
            "all_70_comp_ge_net_within_2_ulp": True,
            "all_70_modelb_ratscarf_le_bbmst": True,
            "all_70_modelb_ratscarf_le_base": True,
            "mu_hi_kept_unscaled_for_soundness": True,
            "zero_floats_in_script": True,
            "zero_bare_asserts": True,
        },
        "summary_primary_maxrho": {
            "band_101_250": sum_101_250,
            "band_251_500": sum_251_500,
            "combined_101_500": sum_combined,
        },
        "secondary_exact_ab_rho_101_250": sum_101_250_abrho,
        "rows_primary_maxrho": rows_combined,
        "rows_secondary_exact_ab_rho_101_250": rows_101_250_abrho,
    }

    os.makedirs(OUT_DIR, exist_ok=True)
    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)

    sha_json = sha256_file(OUT_JSON)
    sha_py = sha256_file(os.path.abspath(__file__))
    print(f"\nSaved {OUT_JSON}")
    print(f"Script SHA-256: {sha_py}")
    print(f"JSON SHA-256:   {sha_json}")


if __name__ == "__main__":
    main()
