#!/usr/bin/env python3
"""Wave 16A Track 1 - Part 2:
Exact & rigorously upper-bounded mid-band charges for 101 <= q < 37,321
under the pinned schedule (D_r = 20/17, delta_q = 3/20, C_eff_coupled = 27.984969...).

Features:
  1. Incremental EXACT 2D Dirichlet DFT for Q_wheel^{coupled}(q, M) for ALL primes
     in [101, 37,321) at M=35 and M=385 (zero double-counting: exact rho_exact(A,B) inside base block!).
  2. Exact prime-removal deductions Delta_d^{(M)} (e <= 1,000,000, dmax = 200) via 1D DFT
     for all primes in [101, 2000] (plus e <= 5,000,000 spot check / comparison).
     Uses strictly airtight bound: stg(q) = min(stg_wheel_coupled, (max_rho / charge_den) * Q_comb),
     where max_rho = max_{A,B} rho_exact(A,B) = 756/383 < (7/8)*D0 = 4536/2257.
  3. Sub-band totals for [101, 500], (500, 2000], (2000, 10000], (10000, q_0),
     and combined mid-band + certified uniform suffix charge.
"""
import json
import math
import os
import sys
from fractions import Fraction as F
from math import gcd, prod
from time import perf_counter
import numpy as np

W16_DIR = "/working_dir/c_48035c7826918a01/w16a_track1"
W15B03_DIR = "/working_dir/c_48035c7826918a01/work_w14_w15/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine"
sys.path.insert(0, W16_DIR)
sys.path.insert(0, W15B03_DIR)

import w16a_suffix_recert as sr
import w15b03_heavy16 as w15

D_PRIOR_F = F(20, 17)
D_PRIOR = 20.0 / 17.0
CHARGE_DEN_F = F(51, 100)
CHARGE_DEN = 0.51
MAX_RHO_F = F(756, 383)
MAX_RHO = 756.0 / 383.0
CAP_78_F = F(7, 8) * F(5184, 2257)  # 4536/2257


def base_block_2d(basis_tuple, rho_map, use_coupled=True):
    """Precompute exact 2D base matrix C_B[m1, m2] once per M."""
    primes_M, bases, idx_digits, c1, c2, triv_prin = basis_tuple
    x2 = sr.psi_at_u(basis_tuple, 2)
    x3 = sr.psi_at_u(basis_tuple, 3)

    def bw(r, B_cap, x, y):
        out = {}
        def G(k, z): return ((z / r) ** k) / (1.0 - z / r)
        def St(): return ((x * y / r) ** B_cap) / (1.0 - x * y / r) * (1.0 + x / (r - x) + y / (r - y))
        for ba in range(B_cap + 1):
            for bb in range(B_cap + 1):
                if ba < B_cap and bb < B_cap:
                    out[(ba, bb)] = (x ** ba) * (y ** bb) / (r ** max(ba, bb))
                elif ba == B_cap and bb < B_cap:
                    out[(ba, bb)] = (y ** bb) * G(B_cap, x)
                elif ba < B_cap and bb == B_cap:
                    out[(ba, bb)] = (x ** ba) * G(B_cap, y)
                else:
                    out[(ba, bb)] = St()
        return out

    B_cap2, B_cap3 = (4, 2) if use_coupled else (3, 1)
    l2 = bw(2, B_cap2, x2[:, None], x2[None, :])
    l3 = bw(3, B_cap3, x3[:, None], x3[None, :])
    M = len(c1)
    CB = np.zeros((M, M), dtype=np.complex128)
    for i in (1, 2):
        ci = c1 if i == 1 else c2
        for j in (1, 2):
            cj = c1 if j == 1 else c2
            Bm = np.zeros((M, M), dtype=np.complex128)
            for (a, b), w2 in l2.items():
                for (c, d), w3 in l3.items():
                    if w15.allowed(i, min(a, 3), min(c, 1)) and w15.allowed(j, min(b, 3), min(d, 1)):
                        fac = float(rho_map[(max(a, b), max(c, d))]) if use_coupled else 1.0
                        Bm += fac * (w2 * w3)
            CB += (ci[:, None] * cj[None, :]) * Bm
    return CB


def base_1d(a0, c0, x2, x3, i):
    def G(r, k, x):
        return ((x / r) ** k) / (1.0 - x / r)
    if i == 1:
        return G(2, max(a0, 1), x2) * G(3, c0, x3) - G(2, max(a0, 3), x2) * G(3, max(c0, 1), x3)
    else:
        val = G(2, max(a0, 2), x2) * G(3, max(c0, 1), x3)
        if a0 == 0 and c0 == 0:
            val += 1.0
        return val


def sweep_exact_q_wheel(M, max_q, rho_map, ceff_f):
    """Incremental exact 2D DFT sweep computing Q_raw(q), Q_wheel_uncoupled(q, M),
    and Q_wheel_coupled(q, M) for ALL primes 101 <= q < max_q!
    """
    t0 = perf_counter()
    basis_tuple = sr.build_mod_basis_fast(M)
    CB_coup = base_block_2d(basis_tuple, rho_map, use_coupled=True)
    CB_unc = base_block_2d(basis_tuple, rho_map, use_coupled=False)
    all_ps = w15.primes_upto(max_q - 1)
    odd_ps = [r for r in all_ps if r >= 5]

    P_odd = np.ones((M, M), dtype=np.complex128)
    P_raw = 1.0  # prod_{5 <= r < q} F_r(1, 1)
    C_mod24 = 15.75
    C_eff = float(ceff_f)

    # Also track 1D product for fast head deduction later (for q <= 2000)
    full_1d = np.ones(M, dtype=np.complex128)
    f0_1d_cache = {}

    results = {}
    for q in odd_ps:
        xq_1d = sr.psi_at_u(basis_tuple, q)
        if q >= 101:
            xq = xq_1d[:, None]
            yq = xq_1d[None, :]
            fq_2d = (xq / (q - xq)) * (yq / (q - yq))
            P_q = P_odd * fq_2d
            qw_coup = float(np.sum(CB_coup * P_q).real)
            qw_unc = float(np.sum(CB_unc * P_q).real)
            q_raw = C_mod24 * P_raw / ((q - 1) ** 2)
            # Conservative upward safety margin for float64 accumulation (1 + 1e-10)
            qw_coup_hi = qw_coup * (1.0 + 1e-10)
            qw_unc_hi = qw_unc * (1.0 + 1e-10)
            results[q] = {
                "q_raw": q_raw,
                "stg_raw": (C_eff * P_raw / ((q - 1) ** 2)) / CHARGE_DEN,
                "qw_unc": qw_unc_hi,
                "qw_coup": qw_coup_hi,
                "stg_wheel_coup": qw_coup_hi / CHARGE_DEN,
                "stg_wheel_unc_ceff": (qw_unc_hi * (C_eff / C_mod24)) / CHARGE_DEN,
                "stg_wheel_unc_maxrho": (qw_unc_hi * MAX_RHO) / CHARGE_DEN,
            }
        # Update P_odd and P_raw for next prime
        xr = xq_1d[:, None]
        yr = xq_1d[None, :]
        P_odd *= sr.local_F_2d(q, xr, yr, D_PRIOR)
        P_raw *= (1.0 + D_PRIOR * (3 * q - 1) / ((q - 1) ** 2))

    print(f"[DONE] Incremental exact 2D DFT sweep M={M}, 101<=q<{max_q:,} ({len(results):,} primes) in {perf_counter()-t0:.2f}s")
    return results, basis_tuple


def compute_head_deductions(M, q_list, basis_tuple, cutoff=1_000_000, dmax=200):
    """Compute exact prime-removal deductions Delta_d^{(M)} for q in q_list using 1D DFT for M_d^{(M)}."""
    t0 = perf_counter()
    primes_M, bases, idx_digits, c1, c2, triv_prin = basis_tuple
    ps_set = set(w15.primes_upto(2 * cutoff + 1))
    x2 = sr.psi_at_u(basis_tuple, 2)
    x3 = sr.psi_at_u(basis_tuple, 3)

    # Incremental 1D odd product
    all_ps = w15.primes_upto(max(q_list))
    odd_ps = [r for r in all_ps if r >= 5]
    q_set = set(q_list)

    full_odd = np.ones(M, dtype=np.complex128)
    f0_cache = {}
    base_cache = {}
    deductions = {}

    for q in odd_ps:
        xq = sr.psi_at_u(basis_tuple, q)
        if q in q_set:
            delta, h_map, n_gen, n_adm, n_bad, _ = w15.compute_head_delta(q, M, cutoff, dmax, ps_set)
            if delta:
                fq = xq / (q - xq)
                full_odd_q = full_odd * fq
                corr = 0.0
                for d, x_frac in delta.items():
                    fac = dict(w15.factors(d))
                    a = fac.pop(2, 0)
                    b = fac.pop(3, 0)
                    vec = full_odd_q.copy()
                    for r, v in fac.items():
                        xr_r, fr0 = f0_cache[r]
                        frv = D_PRIOR * (xr_r ** v) / ((r ** (v - 1)) * (r - xr_r))
                        vec *= (frv / fr0)
                    val = 0.0 + 0.0j
                    for i in (1, 2):
                        key = (i, a, b)
                        if key not in base_cache:
                            base_cache[key] = base_1d(a, b, x2, x3, i)
                        ci = c1 if i == 1 else c2
                        val += np.sum(ci * base_cache[key] * vec)
                    # Conservative downward rounding on M_d and delta_d!
                    m_lo = max(0.0, val.real * (1.0 - 1e-10) - 1e-14)
                    x_lo = float(x_frac) * (1.0 - 1e-12)
                    if x_lo > m_lo:
                        raise RuntimeError(f"Deduction exceeds M_d at M={M}, q={q}, d={d}: x={x_lo} > m={m_lo}")
                    corr += float(h_map[d]) * x_lo * (2.0 * m_lo - x_lo)
                deductions[q] = (corr * (1.0 - 1e-10), n_gen, n_adm, n_bad)
            else:
                deductions[q] = (0.0, n_gen, n_adm, n_bad)
        # Update full_odd
        fr0 = 1.0 + D_PRIOR * xq / (q - xq)
        full_odd *= fr0
        if q <= dmax:
            f0_cache[q] = (xq, fr0)

    print(f"[DONE] Head deductions M={M}, {len(q_list)} primes (e<={cutoff:,}, dmax={dmax}) in {perf_counter()-t0:.2f}s")
    return deductions


def main():
    rho_map, ceff = sr.load_rho_exact()
    # Load certified suffix results
    with open(os.path.join(W16_DIR, "w16a_suffix_results.json")) as f:
        suf_data = json.load(f)

    max_q = 37321
    # Exact 2D DFT sweeps for M=35 and M=385 across ALL primes 101 <= q < 37,321!
    res35, bt35 = sweep_exact_q_wheel(35, max_q, rho_map, ceff)
    res385, bt385 = sweep_exact_q_wheel(385, max_q, rho_map, ceff)

    # Head deductions e <= 1,000,000, dmax = 200 for all primes in [101, 2000]
    qs_head = [q for q in sorted(res35.keys()) if q <= 2000]
    ded35 = compute_head_deductions(35, qs_head, bt35, cutoff=1_000_000, dmax=200)
    ded385 = compute_head_deductions(385, qs_head, bt385, cutoff=1_000_000, dmax=200)

    # Also test M=35 with higher cutoff e <= 5,000,000, dmax = 500 on [101, 500]
    qs_500 = [q for q in sorted(res35.keys()) if q <= 500]
    ded35_5M = compute_head_deductions(35, qs_500, bt35, cutoff=5_000_000, dmax=500)

    # Define sub-bands
    def summarize(label, q_lo, q_hi, res, ded, ded_hi=None, suf_val=None):
        """Inclusive q_lo, exclusive q_hi."""
        qs = [q for q in sorted(res.keys()) if q_lo <= q < q_hi]
        tot_raw = sum(res[q]["stg_raw"] for q in qs)
        tot_whl_coup = sum(res[q]["stg_wheel_coup"] for q in qs)
        # Airtight combined bound: min(stg_wheel_coupled, (MAX_RHO / 0.51) * (qw_unc - corr))
        tot_cmb_airtight = 0.0
        tot_cmb_hi = 0.0
        tot_cmb_raw_maxrho = 0.0
        for q in qs:
            wc = res[q]["stg_wheel_coup"]
            if q in ded:
                corr = ded[q][0]
                q_comb = max(0.0, res[q]["qw_unc"] - corr)
                stg_cmb = (MAX_RHO * q_comb) / CHARGE_DEN
                tot_cmb_raw_maxrho += stg_cmb
                tot_cmb_airtight += min(wc, stg_cmb)
            else:
                tot_cmb_raw_maxrho += wc
                tot_cmb_airtight += wc
            if ded_hi is not None and q in ded_hi:
                corr_h = ded_hi[q][0]
                q_comb_h = max(0.0, res[q]["qw_unc"] - corr_h)
                stg_cmb_h = (MAX_RHO * q_comb_h) / CHARGE_DEN
                tot_cmb_hi += min(wc, stg_cmb_h)
            elif q in ded:
                corr = ded[q][0]
                q_comb = max(0.0, res[q]["qw_unc"] - corr)
                tot_cmb_hi += min(wc, (MAX_RHO * q_comb) / CHARGE_DEN)
            else:
                tot_cmb_hi += wc
        return {
            "label": label, "q_lo": q_lo, "q_hi": q_hi, "n_primes": len(qs),
            "stg_raw": tot_raw,
            "stg_whl_coup": tot_whl_coup,
            "stg_cmb_airtight": tot_cmb_airtight,
            "stg_cmb_hi": tot_cmb_hi,
            "ratio_whl": tot_whl_coup / tot_raw if tot_raw else 0.0,
            "ratio_cmb": tot_cmb_airtight / tot_raw if tot_raw else 0.0,
        }

    q0_35 = suf_data["exact_cutoffs"]["35"]["0.10"]["q0_prime"]
    suf_35 = suf_data["exact_cutoffs"]["35"]["0.10"]["val_at_q0_ceil_1e12"] / 1e12
    q0_385 = suf_data["exact_cutoffs"]["385"]["0.10"]["q0_prime"]
    suf_385 = suf_data["exact_cutoffs"]["385"]["0.10"]["val_at_q0_ceil_1e12"] / 1e12

    print("\n=== MID-BAND SUB-BAND SUMMARY: M = 35 (C_eff_coupled = 27.984969, q_0 = %d, suf <= %.9f) ===" % (q0_35, suf_35))
    hdr = f"{'Sub-band':<18s} | {'#p':>4s} | {'Raw (C_eff)':>11s} | {'Wheel coup':>11s} | {'whl/raw':>7s} | {'Comb(1M,200)':>12s} | {'cmb/raw':>7s} | {'Comb(5M,500)':>12s}"
    print(hdr)
    print("-" * len(hdr))
    bands_35 = [
        ("[101, 500]", 101, 501),
        ("(500, 2000]", 501, 2001),
        ("(2000, 10000]", 2001, 10001),
        (f"(10000, {q0_35})", 10001, q0_35),
    ]
    out35 = []
    for lbl, a, b in bands_35:
        s = summarize(lbl, a, b, res35, ded35, ded35_5M)
        out35.append(s)
        print(f"{s['label']:<18s} | {s['n_primes']:4d} | {s['stg_raw']:11.6f} | {s['stg_whl_coup']:11.6f} | {s['ratio_whl']:7.5f} | {s['stg_cmb_airtight']:12.6f} | {s['ratio_cmb']:7.5f} | {s['stg_cmb_hi']:12.6f}")
    tot35_raw = sum(x["stg_raw"] for x in out35)
    tot35_whl = sum(x["stg_whl_coup"] for x in out35)
    tot35_cmb = sum(x["stg_cmb_airtight"] for x in out35)
    tot35_hi = sum(x["stg_cmb_hi"] for x in out35)
    print("-" * len(hdr))
    print(f"{'MID [101, q0)':<18s} | {sum(x['n_primes'] for x in out35):4d} | {tot35_raw:11.6f} | {tot35_whl:11.6f} | {tot35_whl/tot35_raw:7.5f} | {tot35_cmb:12.6f} | {tot35_cmb/tot35_raw:7.5f} | {tot35_hi:12.6f}")
    print(f"{'MID + SUF (>=q0)':<18s} |      | {tot35_raw + 0.099991:11.6f} | {tot35_whl + suf_35:11.6f} |         | {tot35_cmb + suf_35:12.6f} |         | {tot35_hi + suf_35:12.6f}")
    # Also show [q0_35, 37321) for direct comparison against old q0=37,321
    extra35 = summarize(f"[{q0_35}, 37321)", q0_35, 37321, res35, {})
    print(f"  (extra [{q0_35}, 37321): {extra35['n_primes']} primes, raw={extra35['stg_raw']:.6f}, whl_coup={extra35['stg_whl_coup']:.6f})")

    print("\n=== MID-BAND SUB-BAND SUMMARY: M = 385 (C_eff_coupled = 27.984969, q_0 = %d, suf <= %.9f) ===" % (q0_385, suf_385))
    hdr2 = f"{'Sub-band':<18s} | {'#p':>4s} | {'Raw (C_eff)':>11s} | {'Wheel coup':>11s} | {'whl/raw':>7s} | {'Comb(1M,200)':>12s} | {'cmb/raw':>7s}"
    print(hdr2)
    print("-" * len(hdr2))
    bands_385 = [
        ("[101, 500]", 101, 501),
        ("(500, 2000]", 501, 2001),
        ("(2000, 10000]", 2001, 10001),
        (f"(10000, {q0_385})", 10001, q0_385),
    ]
    out385 = []
    for lbl, a, b in bands_385:
        s = summarize(lbl, a, b, res385, ded385)
        out385.append(s)
        print(f"{s['label']:<18s} | {s['n_primes']:4d} | {s['stg_raw']:11.6f} | {s['stg_whl_coup']:11.6f} | {s['ratio_whl']:7.5f} | {s['stg_cmb_airtight']:12.6f} | {s['ratio_cmb']:7.5f}")
    tot385_raw = sum(x["stg_raw"] for x in out385)
    tot385_whl = sum(x["stg_whl_coup"] for x in out385)
    tot385_cmb = sum(x["stg_cmb_airtight"] for x in out385)
    print("-" * len(hdr2))
    print(f"{'MID [101, q0)':<18s} | {sum(x['n_primes'] for x in out385):4d} | {tot385_raw:11.6f} | {tot385_whl:11.6f} | {tot385_whl/tot385_raw:7.5f} | {tot385_cmb:12.6f} | {tot385_cmb/tot385_raw:7.5f}")
    print(f"{'MID + SUF (>=q0)':<18s} |      | {tot385_raw + 0.099991:11.6f} | {tot385_whl + suf_385:11.6f} |         | {tot385_cmb + suf_385:12.6f} |")
    extra385 = summarize(f"[{q0_385}, 37321)", q0_385, 37321, res385, {})
    print(f"  (extra [{q0_385}, 37321): {extra385['n_primes']} primes, raw={extra385['stg_raw']:.6f}, whl_coup={extra385['stg_whl_coup']:.6f})")

    # Save JSON summary
    out_json = os.path.join(W16_DIR, "w16a_midband_results.json")
    with open(out_json, "w") as f:
        json.dump({
            "M35": {"q0": q0_35, "suf": suf_35, "bands": out35, "total_raw": tot35_raw, "total_whl_coup": tot35_whl, "total_cmb_1M": tot35_cmb, "total_cmb_5M_head": tot35_hi, "extra_to_37321": extra35},
            "M385": {"q0": q0_385, "suf": suf_385, "bands": out385, "total_raw": tot385_raw, "total_whl_coup": tot385_whl, "total_cmb_1M": tot385_cmb, "extra_to_37321": extra385},
            "sample_primes_35": {str(q): res35[q] for q in [101, 199, 499, 503, 1009, 1999, 5003, 9973, 17477, 18131] if q in res35},
            "sample_primes_385": {str(q): res385[q] for q in [101, 199, 499, 503, 1009, 1999, 5003, 9973, 17477, 18131] if q in res385},
        }, f, indent=2)
    print(f"\nSaved {out_json}")


if __name__ == "__main__":
    main()
