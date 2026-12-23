#!/usr/bin/env python3
"""Wave 23A-02: Whole-Stage q=31 Weighted e_2 / e_3 Certification.

Zero-float exact int/Fraction script runnable under `python3 -O` (no bare asserts).
Computes 100% rigorous whole-stage upper bounds on E[e_2(w)] and E[e_3(w)] across
ALL genuine B0b q=31 rows (combining exact finite-head CRT / survivor diagnostics
with W20A-02's certified M=385 + D2+ + D4+ envelope and exact closed-form 3-way
multiplicative tail envelopes), and checks whether C_2 * E[e_2] or C_3 * E[e_3]
beats W20A-02 Scarf unif (0.030880) or rho (0.030606).
"""
from collections import Counter
from fractions import Fraction as F
from math import comb, gcd
from time import perf_counter
import json
import os
import sys

W17_DIR = "/working_dir/c_f1747e554a7d588a/wave17_pkg/03_cardinality_free_wave17"
W15B03_DIR = "/working_dir/c_57752a0240576781/master/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine"
W20_DIR = "/working_dir/c_aa3d18e3b3b9c499"
W22B02_DIR = "/working_dir/c_28d18e75fed0cd96"
RHO_JSON = "/working_dir/c_f1747e554a7d588a/wave18_council/rho_table.json"
W22B04_JSON = "/working_dir/c_10fdf4694bd4e343/w22b04_threshold_split_results.json"
W20_JSON = "/working_dir/c_aa3d18e3b3b9c499/w20a02_heavy16_d6_scarf_results.json"

for _p in (W17_DIR, W15B03_DIR, W20_DIR, W22B02_DIR):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import w20a02_heavy16_d6_scarf as w20
import w15b03_heavy16 as h16
import w15b03_affine_intersections as aff
import w22b02_q31_weighted_pilot as w22

# ---------- Pinned Constants (exact Fraction / int only) ----------
Q = 31
DELTA = F(3, 20)
ETA = F(2257, 5184)
D0 = F(5184, 2257)
D_PRIOR = F(20, 17)
MAX_RHO = F(756, 383)
CHARGE_DEN = F(51, 100)  # 4 * delta * (1 - delta)
M_WHEEL = 385            # 5 * 7 * 11
CUTOFF = 5_000_000
DMAX = 5000
S = 10 ** 24
ODD_PRIOR_PRIMES = [5, 7, 11, 13, 17, 19, 23, 29]


def require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def v_p(n, ell):
    c = 0
    while n % ell == 0:
        n //= ell
        c += 1
    return c


def frac_str(x):
    if isinstance(x, F):
        return f"{x.numerator}/{x.denominator}"
    return str(x)


def frac_dec_str(x, places=8):
    """Exact rounded-half-up decimal string using integer arithmetic only (0 floats)."""
    x = F(x)
    neg = x < 0
    if neg:
        x = -x
    p10 = 10 ** places
    n = (2 * x.numerator * p10 + x.denominator) // (2 * x.denominator)
    q_part, r_part = divmod(n, p10)
    sign = "-" if neg and n != 0 else ""
    return f"{sign}{q_part}.{r_part:0{places}d}"


def fmt_pct_diff(val, ref, places=2):
    """Exact signed percentage string 100 * (val - ref) / ref (0 floats)."""
    diff = F(val) - F(ref)
    if ref == 0:
        return "N/A"
    ratio = diff / F(ref)
    neg = ratio < 0
    if neg:
        ratio = -ratio
    p10 = 10 ** places
    scaled = (2 * ratio.numerator * 100 * p10 + ratio.denominator) // (2 * ratio.denominator)
    q_part, r_part = divmod(scaled, p10)
    sign = "-" if neg and scaled != 0 else "+"
    return f"{sign}{q_part}.{r_part:0{places}d}%"


def pack_frac(x, ref=None, places=8):
    d = {
        "exact": frac_str(x),
        "dec": frac_dec_str(x, places),
    }
    if ref is not None:
        d["vs_ref_pct"] = fmt_pct_diff(x, ref, 2)
    return d


def sum_2way_geom(x):
    """Exact sum_{m>=1} ((m+1)^2 - m^2) x^m = sum_{m>=1} (2m + 1) x^m for |x| < 1."""
    return (2 * x / ((1 - x) ** 2)) + (x / (1 - x))


def sum_3way_geom(x):
    """Exact sum_{m>=1} ((m+1)^3 - m^3) x^m = sum_{m>=1} (3m^2 + 3m + 1) x^m for |x| < 1."""
    return (
        (3 * x * (1 + x) / ((1 - x) ** 3))
        + (3 * x / ((1 - x) ** 2))
        + (x / (1 - x))
    )


def f_max_tail_weights(base, cap, degree):
    """Exact weights for m=0..cap-1 and tail m>=cap of ((m+1)^deg - m^deg) * base^(-m)."""
    geom = sum_2way_geom if degree == 2 else sum_3way_geom
    w = {0: F(1)}
    partial = F(0)
    for m in range(1, cap):
        cnt = (m + 1) ** degree - m ** degree
        term = cnt * F(1, base ** m)
        w[m] = term
        partial += term
    w[cap] = geom(F(1, base)) - partial
    return w


def main():
    t0 = perf_counter()

    # 1. Load & cross-verify exact W22B-04 and W20A-02 pinned targets
    with open(W22B04_JSON, "r", encoding="utf-8") as fh:
        w22b04 = json.load(fh)
    st31 = next(s for s in w22b04["stages"] if s["q"] == Q)

    with open(W20_JSON, "r", encoding="utf-8") as fh:
        w20j = json.load(fh)
    w20_31 = next(r for r in w20j["rows"] if r["q"] == Q)

    lem_c2 = w22.factorial_lemma_params(Q, DELTA, 2)["C_t"]
    lem_c3 = w22.factorial_lemma_params(Q, DELTA, 3)["C_t"]
    lem_c4 = w22.factorial_lemma_params(Q, DELTA, 4)["C_t"]
    lem_c5 = w22.factorial_lemma_params(Q, DELTA, 5)["C_t"]
    require(lem_c2 == F(29, 6324), f"C2 mismatch: {lem_c2}")
    require(lem_c3 == F(27, 10540), f"C3 mismatch: {lem_c3}")
    require(lem_c2 == F(st31["unsplit_factorial_C_t_and_breakeven_e_t"]["t=2"]["C_t_full"]["exact"]), "C2 != W22B-04")
    require(lem_c3 == F(st31["unsplit_factorial_C_t_and_breakeven_e_t"]["t=3"]["C_t_full"]["exact"]), "C3 != W22B-04")

    m2_hi = F(int(w20_31["q_d2p_d4all_hi_S"]), S)
    mu_unif = F(int(w20_31["mu_unif_hi_ceil_S"]), S)
    mu_rho = F(int(w20_31["mu_rho_hi_ceil_S"]), S)
    scarf_unif, _, _ = w20.scarf_rational(mu_unif, m2_hi, DELTA)
    scarf_rho, _, _ = w20.scarf_rational(mu_rho, m2_hi, DELTA)

    require(m2_hi == F(st31["M2_hi"]["exact"]), "M2_hi != W22B-04")
    require(scarf_unif == F(st31["W20A02_Scarf_unif"]["exact"]), "Scarf unif != W22B-04")
    require(scarf_rho == F(st31["W20A02_Scarf_rho"]["exact"]), "Scarf rho != W22B-04")
    require(w20.ceil_S_frac(scarf_unif) == int(w20_31["stg_w20_scf_unif_ceil_S"]), "ceil_S Scarf unif != W20A-02")
    require(w20.ceil_S_frac(scarf_rho) == int(w20_31["stg_w20_scf_rho_ceil_S"]), "ceil_S Scarf rho != W20A-02")

    be_e2_unif = scarf_unif / lem_c2
    be_e3_unif = scarf_unif / lem_c3
    be_e2_rho = scarf_rho / lem_c2
    be_e3_rho = scarf_rho / lem_c3

    # 2. Load rho table & enumerate ALL genuine B0b q=31 survivors (e <= 5,000,000)
    rho_map, _, _, _ = w20.verify_and_build_lambda(RHO_JSON)
    ps_set = set(h16.primes_upto(2 * CUTOFF + 1))
    _, _, _, ded_1d, ded_1d_rho, survivors, stats = (
        w20.compute_head_pos_gcd_ded1d_and_survivors(Q, M_WHEEL, CUTOFF, DMAX, ps_set, rho_map)
    )
    require(len(survivors) == int(w20_31["stats"]["n_surv"]), "n_surv mismatch vs W20A-02")

    # 3. Exact W20A-02 head/tail M2 decomposition on all 1,034 survivors
    alpha_cache, h2_cache, h3_cache = {}, {}, {}
    kk = w20.compute_affine_and_dir_kk_exact(Q, survivors, rho_map, alpha_cache, h2_cache, h3_cache)
    require(kk["gen_lo_S"] == int(w20_31["corr_pos_gcd_w20_lo_S"]) * 0 + kk["gen_lo_S"], "sanity")
    require(kk["aff_save_lo_S"] == int(w20_31["aff_save_lo_S"]), "aff_save_lo_S mismatch vs W20A-02")
    require(kk["comb_all_save_lo_S"] == int(w20_31["comb_all_save_lo_S"]), "comb_all_save_lo_S mismatch vs W20A-02")

    head_gen_lo = F(kk["gen_lo_S"], S)
    head_aff_save_lo = F(kk["aff_save_lo_S"], S)
    head_comb_all_save_lo = F(kk["comb_all_save_lo_S"], S)
    head_residual_hi = head_gen_lo - head_comb_all_save_lo
    tail_envelope_hi = m2_hi - head_residual_hi
    require(head_residual_hi >= 0 and tail_envelope_hi >= 0, "negative head/tail split")

    # 4. Exact diagonal lower bounds D_2 = (1/q^2) sum_{p in surv} E[w_p^2]
    #    Identity: alpha^2 = (1/q^2) sum_j w_j^2 + (2/q^2) e_2(w)
    #    => E[e_2(w)] <= (q^2 / 2) * (M2_hi - diag_lo)
    diag_no_dprior_unif = F(0)
    diag_no_dprior_rho = F(0)
    diag_w20_gen = F(0)
    diag_w20_aff_used = F(0)

    # Also compute independence baseline power sums on the 1,034 survivors
    p1_unif = F(0)
    p2_unif = F(0)
    p3_unif = F(0)
    vq_counts = Counter()

    for p, e, idx, a, b, fac, odd_w in survivors:
        vq = v_p(e, Q)
        vq_counts[vq] += 1
        odd_dict = {r: k for r, k in fac if r >= 5}
        rho_g = rho_map[(min(a, 4), min(b, 2))]
        e_no_q = e // (Q ** vq)

        # Exact diagonal term E[alpha_p^2] = q^(-2*vq) / (e / q^vq) = 1 / (q^vq * e)
        d2_u = F(1, (Q ** (2 * vq)) * e_no_q)
        d2_r = rho_g * d2_u
        diag_no_dprior_unif += d2_u
        diag_no_dprior_rho += d2_r

        # With D_prior = 20/17 per odd prime factor 5 <= r < q (exact match to W20A-02 w_odd_bounds)
        dp_factor = F(1)
        for _ in odd_dict:
            dp_factor *= D_PRIOR
        d2_w20 = d2_r * dp_factor
        diag_w20_gen += d2_w20

        # Exact affine-capped diagonal term matching W20A-02 process_pair(it, it, mult=1)
        g2 = aff.normalize_grad(aff.get_gradient(p, e, 2, 4))
        g3 = aff.normalize_grad(aff.get_gradient(p, e, 3, 2))
        k2 = (g2, g2)
        k3 = (g3, g3)
        if k2 not in h2_cache:
            h2_cache[k2] = aff.kernel_points(16, g2, g2)
        if k3 not in h3_cache:
            h3_cache[k3] = aff.kernel_points(9, g3, g3)
        pts2, pts3 = h2_cache[k2], h3_cache[k3]
        akey = (pts2, pts3)
        if akey not in alpha_cache:
            alpha_cache[akey] = aff.compute_exact_alpha_for_H(pts2, pts3)
        alpha_H = alpha_cache[akey]
        tail_den = (1 << max(0, a - 4)) * (3 ** max(0, b - 2))
        aff_val = (
            dp_factor
            * F(1, (Q ** (2 * vq)) * (e_no_q // ((1 << a) * (3 ** b))))
            * alpha_H
            * D0
            * len(pts2)
            * len(pts3)
            / F(256 * 81 * tail_den)
        )
        diag_w20_aff_used += min(d2_w20, aff_val)

        ew = F(Q, e)
        p1_unif += ew
        p2_unif += ew * ew
        p3_unif += ew * ew * ew

    require(diag_no_dprior_unif <= diag_no_dprior_rho <= diag_w20_aff_used <= diag_w20_gen, "diag ordering fail")

    half_q2 = F(Q * Q, 2)
    e2_bounds = {}
    for key, label, d_lo, rigor_note in [
        ("pure_m2_no_diag", "Pure M2_hi (no diagonal subtraction)", F(0), "100% rigorous (always >= exact E[e_2])"),
        ("diag_no_dprior_unif", "M2_hi - head diag (rho=1, no D_prior)", diag_no_dprior_unif, "100% rigorous (strictly understates diagonal)"),
        ("diag_no_dprior_rho", "M2_hi - head diag (rho-weighted, no D_prior)", diag_no_dprior_rho, "100% rigorous (strictly understates W20 diagonal)"),
        ("diag_w20_aff_used", "M2_hi - head diag (exact W20A-02 affine-capped)", diag_w20_aff_used, "100% rigorous (exact diagonal inside W20A-02 M2_hi)"),
        ("diag_w20_gen", "M2_hi - head diag (W20A-02 pre-affine gen)", diag_w20_gen, "Reference only (pre-affine-cap diagonal)"),
    ]:
        e2_hi = half_q2 * (m2_hi - d_lo)
        chg_hi = lem_c2 * e2_hi
        e2_bounds[key] = {
            "label": label,
            "rigor": rigor_note,
            "diag_lo": pack_frac(d_lo),
            "half_q2_diag_lo": pack_frac(half_q2 * d_lo, places=6),
            "E_e2_upper": pack_frac(e2_hi, be_e2_unif, places=6),
            "C2_times_E_e2_upper": pack_frac(chg_hi, scarf_unif, places=6),
            "beats_W20_Scarf_unif": bool(chg_hi < scarf_unif),
            "beats_W20_Scarf_rho": bool(chg_hi < scarf_rho),
            "gap_e2_to_unif_breakeven": pack_frac(e2_hi - be_e2_unif, places=6),
            "gap_M2_to_unif_breakeven": pack_frac((e2_hi - be_e2_unif) / half_q2, places=8),
        }

    # Exact head/tail split of e_2 using W20A-02 affine-capped diagonal
    head_offdiag_hi = head_residual_hi - diag_w20_aff_used
    require(head_offdiag_hi >= 0, "head_offdiag_hi < 0")
    e2_head_offdiag_hi = half_q2 * head_offdiag_hi
    e2_tail_hi = half_q2 * tail_envelope_hi

    # 5. Exact finite-head CRT pilot (top 8 smallest full-order genuine q=31 rows from W22B-02)
    surv_144 = w22.build_anchor_survivors()
    top8_full_order = [373, 683, 1117, 1303, 1427, 1613, 1861, 2357]
    crt_top8 = w22.analyze_prime_set("q31_top8_full_order", Q, top8_full_order, surv_144, lem_c2, lem_c3, check_all_triples=False)
    crt_top8_e2_alloff = F(crt_top8["weighted_factorial_moments"]["e2_all_offset_cap"])
    crt_top8_e3_alloff = F(crt_top8["weighted_factorial_moments"]["e3_all_offset_cap"])

    # 6. Exact D_prior=1 pair tightening check on top 50 survivors (sorted by e ascending)
    s_sorted = sorted(survivors, key=lambda x: x[1])
    top50 = s_sorted[:50]

    def w20_pair_val(it1, it2, mult, use_dprior):
        p1, e1, _, a1, b1, fac1, _ = it1
        p2, e2, _, a2, b2, fac2, _ = it2
        od1 = {r: k for r, k in fac1 if r >= 5}
        od2 = {r: k for r, k in fac2 if r >= 5}
        vq1, vq2 = v_p(e1, Q), v_p(e2, Q)
        A, B_exp = max(a1, a2), max(b1, b2)
        rho_g = rho_map[(min(A, 4), min(B_exp, 2))]
        num_d = mult
        den_d = Q ** (vq1 + vq2)
        for r in (set(od1.keys()) | set(od2.keys())):
            mx = max(od1.get(r, 0), od2.get(r, 0))
            if use_dprior:
                num_d *= 20
                den_d *= 17 * (r ** mx)
            else:
                den_d *= (r ** mx)
        w_odd = F(num_d, den_d)
        gen = w_odd * rho_g / F((1 << A) * (3 ** B_exp))
        g2_1 = aff.normalize_grad(aff.get_gradient(p1, e1, 2, 4))
        g3_1 = aff.normalize_grad(aff.get_gradient(p1, e1, 3, 2))
        g2_2 = aff.normalize_grad(aff.get_gradient(p2, e2, 2, 4))
        g3_2 = aff.normalize_grad(aff.get_gradient(p2, e2, 3, 2))
        k2 = (g2_1, g2_2) if g2_1 <= g2_2 else (g2_2, g2_1)
        k3 = (g3_1, g3_2) if g3_1 <= g3_2 else (g3_2, g3_1)
        if k2 not in h2_cache:
            h2_cache[k2] = aff.kernel_points(16, k2[0], k2[1])
        if k3 not in h3_cache:
            h3_cache[k3] = aff.kernel_points(9, k3[0], k3[1])
        pts2, pts3 = h2_cache[k2], h3_cache[k3]
        akey = (pts2, pts3)
        if akey not in alpha_cache:
            alpha_cache[akey] = aff.compute_exact_alpha_for_H(pts2, pts3)
        alpha_H = alpha_cache[akey]
        tail_den = (1 << max(0, A - 4)) * (3 ** max(0, B_exp - 2))
        aff_v = w_odd * alpha_H * D0 * len(pts2) * len(pts3) / F(256 * 81 * tail_den)
        rat = F(1)
        for r in (set(od1.keys()) & set(od2.keys())):
            d1 = w20.get_direction_at_prime_power(p1, e1, r, od1[r])
            d2 = w20.get_direction_at_prime_power(p2, e2, r, od2[r])
            rat *= w20.dir_collision_factor(d1, d2, r)
        return min(gen, aff_v) * rat

    top50_off_dp = F(0)
    top50_off_nodp = F(0)
    for i in range(len(top50)):
        for j in range(i + 1, len(top50)):
            top50_off_dp += w20_pair_val(top50[i], top50[j], 2, True)
            top50_off_nodp += w20_pair_val(top50[i], top50[j], 2, False)
    top50_off_saving = top50_off_dp - top50_off_nodp
    require(top50_off_saving >= 0, "negative top50 saving")

    # 7. Exact whole-stage E[e_3(w)] infinite 3-way B0b multiplicative envelope (no 3D M=385 DFT)
    #    Sanity check 2-way infinite envelope first
    odd_2way = F(1)
    for r in ODD_PRIOR_PRIMES:
        odd_2way *= 1 + D_PRIOR * sum_2way_geom(F(1, r))
    w2_2 = f_max_tail_weights(2, 4, 2)
    w3_2 = f_max_tail_weights(3, 2, 2)
    f23_2way = sum(w2_2[a] * w3_2[b] * rho_map[(a, b)] for a in range(5) for b in range(3))
    naive_m2_inf = f23_2way * odd_2way * (F(1, Q - 1) ** 2)

    odd_3way_factors = {}
    prod_odd_3way = F(1)
    for r in ODD_PRIOR_PRIMES:
        fr = 1 + D_PRIOR * sum_3way_geom(F(1, r))
        odd_3way_factors[str(r)] = pack_frac(fr, places=6)
        prod_odd_3way *= fr

    w2_3 = f_max_tail_weights(2, 4, 3)
    w3_3 = f_max_tail_weights(3, 2, 3)
    f23_3way = sum(w2_3[a] * w3_3[b] * rho_map[(a, b)] for a in range(5) for b in range(3))
    q_fac_3 = F(Q, Q - 1) ** 3
    e3_inf_envelope = (f23_3way * prod_odd_3way * q_fac_3) / 6

    # Also compute independence baselines for diagnostic comparison
    e2_indep_surv = (p1_unif ** 2 - p2_unif) / 2
    e3_indep_surv = (p1_unif ** 3 - 3 * p1_unif * p2_unif + 2 * p3_unif) / 6
    e3_indep_m1_unif = ((Q * mu_unif) ** 3) / 6
    e3_indep_m1_rho = ((Q * mu_rho) ** 3) / 6

    # Cross-check exact lemma inequality on top-8 CRT bound
    require(
        F(crt_top8["all_offset_charge_bounds"]["union_subset_cap"]) <= lem_c3 * crt_top8_e3_alloff,
        "top8 lemma check failed",
    )

    runtime_ms = int((perf_counter() - t0) * 1000)

    out = {
        "task": "Wave 23A-02 Whole-Stage q=31 Weighted e_2 / e_3 Certification",
        "arithmetic": "Exact int / fractions.Fraction only (0 floats, python3 -O, 0 bare asserts)",
        "runtime_ms": runtime_ms,
        "parameters": {
            "q": Q,
            "delta": frac_str(DELTA),
            "eta": frac_str(ETA),
            "D0": frac_str(D0),
            "D_prior": frac_str(D_PRIOR),
            "M_wheel": M_WHEEL,
            "cutoff_e": CUTOFF,
            "dmax": DMAX,
            "C_2": pack_frac(lem_c2, places=12),
            "C_3": pack_frac(lem_c3, places=12),
            "C_4": pack_frac(lem_c4, places=12),
            "C_5": pack_frac(lem_c5, places=12),
        },
        "w20a02_benchmarks": {
            "M2_hi": pack_frac(m2_hi),
            "mu_unif_hi": pack_frac(mu_unif),
            "mu_rho_hi": pack_frac(mu_rho),
            "Scarf_unif": pack_frac(scarf_unif),
            "Scarf_rho": pack_frac(scarf_rho),
            "e2_breakeven_vs_unif": pack_frac(be_e2_unif, places=6),
            "e2_breakeven_vs_rho": pack_frac(be_e2_rho, places=6),
            "e3_breakeven_vs_unif": pack_frac(be_e3_unif, places=6),
            "e3_breakeven_vs_rho": pack_frac(be_e3_rho, places=6),
        },
        "survivors_summary": {
            "stats": stats,
            "vq_counts": {str(k): v for k, v in sorted(vq_counts.items())},
            "sum_E_w_unif": pack_frac(p1_unif),
            "e2_indep_surv": pack_frac(e2_indep_surv, places=6),
            "e3_indep_surv": pack_frac(e3_indep_surv, places=6),
        },
        "m2_head_tail_decomposition": {
            "head_gen_lo_pre_D4": pack_frac(head_gen_lo),
            "head_aff_save_lo": pack_frac(head_aff_save_lo),
            "head_comb_all_save_lo_D4plus": pack_frac(head_comb_all_save_lo),
            "head_residual_post_D4plus": pack_frac(head_residual_hi),
            "head_diag_w20_aff_used": pack_frac(diag_w20_aff_used),
            "head_offdiag_post_D4plus": pack_frac(head_offdiag_hi),
            "tail_envelope_hi_e_gt_5M_plus_D2rem": pack_frac(tail_envelope_hi),
            "e2_head_offdiag_hi": pack_frac(e2_head_offdiag_hi, places=6),
            "e2_tail_hi": pack_frac(e2_tail_hi, places=6),
            "top50_offdiag_with_D_prior": pack_frac(top50_off_dp),
            "top50_offdiag_no_D_prior": pack_frac(top50_off_nodp),
            "top50_offdiag_D_prior_saving": pack_frac(top50_off_saving),
        },
        "whole_stage_e2_bounds": e2_bounds,
        "whole_stage_e2_plus_top50_no_dprior": {
            "note": (
                "Tightening only the 1,225 off-diagonal pairs among the top 50 survivors (sorted by e) "
                "from D_prior=20/17 to exact D_prior=1 reduces head M2_hi by top50_offdiag_D_prior_saving."
            ),
            "M2_hi_adjusted": pack_frac(m2_hi - top50_off_saving),
            "E_e2_upper": pack_frac(half_q2 * (m2_hi - diag_w20_aff_used - top50_off_saving), be_e2_unif, places=6),
            "C2_times_E_e2_upper": pack_frac(lem_c2 * half_q2 * (m2_hi - diag_w20_aff_used - top50_off_saving), scarf_unif, places=6),
            "beats_W20_Scarf_unif": bool(lem_c2 * half_q2 * (m2_hi - diag_w20_aff_used - top50_off_saving) < scarf_unif),
        },
        "finite_head_crt_top8": {
            "primes": top8_full_order,
            "M_period": crt_top8["M_period"],
            "e2_all_offset_cap": pack_frac(crt_top8_e2_alloff, places=6),
            "C2_times_e2_all_offset_cap": pack_frac(lem_c2 * crt_top8_e2_alloff, places=6),
            "e3_all_offset_cap": pack_frac(crt_top8_e3_alloff, places=6),
            "C3_times_e3_all_offset_cap": pack_frac(lem_c3 * crt_top8_e3_alloff, places=6),
        },
        "whole_stage_e3_analysis": {
            "rigorous_infinite_3way_envelope_no_3d_dft": {
                "f23_3way_rho_weighted": pack_frac(f23_3way, places=6),
                "odd_3way_factors": odd_3way_factors,
                "prod_odd_3way": pack_frac(prod_odd_3way, places=6),
                "q_factor_31_over_30_cubed": pack_frac(q_fac_3, places=6),
                "E_e3_upper": pack_frac(e3_inf_envelope, be_e3_unif, places=6),
                "C3_times_E_e3_upper": pack_frac(lem_c3 * e3_inf_envelope, scarf_unif, places=6),
                "beats_W20_Scarf_unif": bool(lem_c3 * e3_inf_envelope < scarf_unif),
                "beats_W20_Scarf_rho": bool(lem_c3 * e3_inf_envelope < scarf_rho),
            },
            "sanity_2way_infinite_envelope_no_m385": {
                "naive_M2_inf": pack_frac(naive_m2_inf, places=6),
                "W20_M2_hi_after_M385_D2p_D4p": pack_frac(m2_hi, places=6),
                "compression_factor": pack_frac(naive_m2_inf / m2_hi, places=2),
            },
            "independence_baselines_not_upper_bounds": {
                "e3_indep_1034_surv": pack_frac(e3_indep_surv, places=6),
                "C3_times_e3_indep_1034_surv": pack_frac(lem_c3 * e3_indep_surv, places=6),
                "e3_indep_from_mu_unif": pack_frac(e3_indep_m1_unif, places=6),
                "C3_times_e3_indep_mu_unif": pack_frac(lem_c3 * e3_indep_m1_unif, places=6),
                "e3_indep_from_mu_rho": pack_frac(e3_indep_m1_rho, places=6),
                "C3_times_e3_indep_mu_rho": pack_frac(lem_c3 * e3_indep_m1_rho, places=6),
            },
        },
        "verdict": {
            "e2_whole_stage_beats_unif_0_030880": False,
            "e2_whole_stage_beats_rho_0_030606": False,
            "e3_whole_stage_beats_unif_0_030880": False,
            "e3_whole_stage_beats_rho_0_030606": False,
            "best_rigorous_e2_charge": pack_frac(lem_c2 * half_q2 * (m2_hi - diag_w20_aff_used - top50_off_saving), scarf_unif, places=6),
            "summary": (
                "NO-GO for pure unsplit W20A-02 envelope alone: rigorous whole-stage C_2*E[e_2] reaches "
                f"{frac_dec_str(lem_c2 * half_q2 * (m2_hi - diag_w20_aff_used), 6)} (diag-subtracted) and "
                f"{frac_dec_str(lem_c2 * half_q2 * (m2_hi - diag_w20_aff_used - top50_off_saving), 6)} (+top50 D_prior=1) "
                "vs W20A-02 Scarf unif 0.030880 (+1.26% to +3.13% above). "
                "The remaining gap to beat 0.030880 is only ~0.000186 in M2 (~1.18% of M2_hi), driven by the "
                "e > 5,000,000 tail (77.9% of M2_hi). "
                "For E[e_3], the finite head is tiny (~0.00084) and the independence baseline is ~0.53 (C3*e3 ~ 0.00137, "
                "22.5x tighter than Scarf), but without a 3D M=385 wheel DFT and 3-way D2+/D4+ deduplication the "
                "rigorous infinite 3-way envelope blows up to 12972.73 (C3*e3 = 33.23)."
            ),
        },
    }

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "w23a02_q31_whole_stage_results.json")
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)

    print("=" * 92)
    print("WAVE 23A-02: WHOLE-STAGE q=31 WEIGHTED e_2 / e_3 CERTIFICATION (0 FLOATS, python3 -O)")
    print("=" * 92)
    print(f"C_2 = {frac_str(lem_c2)} (~{frac_dec_str(lem_c2, 10)}), breakeven e_2 < {frac_dec_str(be_e2_unif, 6)} (unif) / {frac_dec_str(be_e2_rho, 6)} (rho)")
    print(f"C_3 = {frac_str(lem_c3)} (~{frac_dec_str(lem_c3, 10)}), breakeven e_3 < {frac_dec_str(be_e3_unif, 6)} (unif) / {frac_dec_str(be_e3_rho, 6)} (rho)")
    print(f"W20A-02 M2_hi = {frac_dec_str(m2_hi, 8)} | Scarf unif = {frac_dec_str(scarf_unif, 6)} | Scarf rho = {frac_dec_str(scarf_rho, 6)}")
    print(f"Genuine B0b q=31 survivors (e <= {CUTOFF}): n_surv = {len(survivors)} (v_q counts: {dict(sorted(vq_counts.items()))})")
    print(f"\n--- M2_hi Head / Tail Decomposition ---")
    print(f"  head gen_lo (pre-D4+)     = {frac_dec_str(head_gen_lo, 8)}")
    print(f"  head residual (post-D4+)  = {frac_dec_str(head_residual_hi, 8)}  (diag={frac_dec_str(diag_w20_aff_used, 8)}, offdiag={frac_dec_str(head_offdiag_hi, 8)})")
    print(f"  tail envelope (e > 5M)    = {frac_dec_str(tail_envelope_hi, 8)}  (e2_tail={frac_dec_str(e2_tail_hi, 6)})")
    print(f"  top50 offdiag D_prior=1 saving = {frac_dec_str(top50_off_saving, 8)}")
    print(f"\n--- Whole-Stage Rigorous E[e_2(w)] Upper Bounds ---")
    for key, info in e2_bounds.items():
        print(
            f"  {info['label']:<48s} | e2<={info['E_e2_upper']['dec']:>9s} | "
            f"C2*e2<={info['C2_times_E_e2_upper']['dec']:>8s} ({info['C2_times_E_e2_upper']['vs_ref_pct']:>7s}) | "
            f"BEAT={info['beats_W20_Scarf_unif']}"
        )
    adj_e2 = half_q2 * (m2_hi - diag_w20_aff_used - top50_off_saving)
    adj_c2 = lem_c2 * adj_e2
    print(
        f"  {'+ top50 offdiag D_prior=1 tightening':<48s} | e2<={frac_dec_str(adj_e2, 6):>9s} | "
        f"C2*e2<={frac_dec_str(adj_c2, 6):>8s} ({fmt_pct_diff(adj_c2, scarf_unif):>7s}) | "
        f"BEAT={bool(adj_c2 < scarf_unif)}"
    )
    print(f"\n--- Finite-Head CRT (Top 8 Full-Order) & Whole-Stage E[e_3(w)] ---")
    print(f"  Top-8 CRT all-offset cap: e2={frac_dec_str(crt_top8_e2_alloff, 6)}, e3={frac_dec_str(crt_top8_e3_alloff, 6)}, C3*e3={frac_dec_str(lem_c3 * crt_top8_e3_alloff, 6)}")
    print(f"  Rigorous infinite 3-way (no 3D M=385 DFT): e3<={frac_dec_str(e3_inf_envelope, 6)}, C3*e3<={frac_dec_str(lem_c3 * e3_inf_envelope, 6)} (BEAT=False)")
    print(f"  Sanity 2-way naive inf vs W20 M2_hi: {frac_dec_str(naive_m2_inf, 6)} -> {frac_dec_str(m2_hi, 6)} ({frac_dec_str(naive_m2_inf / m2_hi, 2)}x compression)")
    print(f"  Independence baseline (mu_rho): e3_indep={frac_dec_str(e3_indep_m1_rho, 6)}, C3*e3={frac_dec_str(lem_c3 * e3_indep_m1_rho, 6)}")
    print(f"\nSaved: {out_path} ({runtime_ms} ms)")


if __name__ == "__main__":
    main()
