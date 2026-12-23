#!/usr/bin/env python3
"""Wave 25C-04: Heavy-16 q=53 30M Cutoff Extension & Multiset v_q Audit.

Zero-float exact int / fractions.Fraction script runnable under `python3 -O` (0 bare asserts).
1. Cross-checks exact bit-for-bit reproduction of W20A-02 at CUTOFF = 5,000,000 (q=53).
2. Extends genuine q=53 survivor enumeration to CUTOFF = 30,000,000 using deterministic
   Miller-Rabin (proven exact for all n < 3.317 * 10^24, bases 2..37) + Section D2+
   (M=385, DMAX=5000, S_MAX=16, T_MAX=10).
3. Computes rigorous S = 10^24 upper bounds under `dp1_all_sxs_exact_full_diag_sub`
   and `w20_rule_no_diag` (plus intermediate variants) for BOTH:
     - Indicator weighting I_p
     - Full multiset weighting w_p = v_q * I_p (absorbing exact v_q(v_q-1) diagonal excess
       and exact (v_q1 * v_q2 - 1) off-diagonal excess among S x S survivors).
4. Compares directly against W20A-02 Model A Scarf benchmarks AND W24A-04 clean Model B
   q=53 contribution (`SCARF_RATIONAL_ACTIVE`, 0.026735713618), strictly labeled with
   ZERO cross-model double-counting.
5. Records exact SHA-256 digests and PASS/NO-GO verdict.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import gcd
from time import perf_counter
import hashlib
import json
import os
import sys

W17_DIR = "/working_dir/c_f1747e554a7d588a/wave17_pkg/03_cardinality_free_wave17"
W15B03_DIR = "/working_dir/c_57752a0240576781/master/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine"
W20_DIR = "/working_dir/c_aa3d18e3b3b9c499"
W22B02_DIR = "/working_dir/c_28d18e75fed0cd96"
RHO_JSON = "/working_dir/c_f1747e554a7d588a/wave18_council/rho_table.json"
W20_JSON = "/working_dir/c_aa3d18e3b3b9c499/w20a02_heavy16_d6_scarf_results.json"
W24A04_JSON = "/working_dir/c_e756a40856895973/w24a04_full_ledger_compatibility_results.json"
W24B03_PY = "/working_dir/c_446ead0f80c85f25/w24b03_q31_tail_extend.py"

for _p in (W17_DIR, W15B03_DIR, W20_DIR, W22B02_DIR):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import w17a01_heavy16_m385 as w17
import w15b03_heavy16 as h16
import w15b03_affine_intersections as aff
import w20a02_heavy16_d6_scarf as w20
import w22b02_q31_weighted_pilot as w22

# ---------- Pinned Schedule Constants (exact int / Fraction only) ----------
Q = 53
DELTA = F(3, 20)
ETA = F(2257, 5184)
D0 = F(5184, 2257)
D_PRIOR = F(20, 17)
CHARGE_DEN = F(51, 100)  # 4 * delta * (1 - delta)
M_WHEEL = 385            # 5 * 7 * 11
DMAX = 5000
S_MAX = 16
T_MAX = 10
S = 10 ** 24
B = 10 ** 40

CUTOFF_BASELINE = 5_000_000
CUTOFF_EXTEND = 30_000_000

SMALL_PRIMES = tuple(h16.primes_upto(1000))
# Deterministic for all n < 3,317,044,064,679,887,385,961,981 (~3.317e24)
MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
MR_LIMIT = 3_317_044_064_679_887_385_961_981


def require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def v_p(n, ell):
    c = 0
    while n % ell == 0:
        n //= ell
        c += 1
    return c


def is_prime_det(n):
    """Exact deterministic primality test for n < 3.317 * 10^24 (0 floats)."""
    if n < 2:
        return False
    require(n < MR_LIMIT, f"n={n} exceeds deterministic Miller-Rabin limit")
    for p in SMALL_PRIMES:
        if n == p:
            return True
        if n % p == 0:
            return False
    if n < 1_000_000:
        return True
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    for a in MR_BASES:
        if a >= n:
            break
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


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


def fmt_pct_diff(val, ref, places=4):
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
        d["vs_ref_pct"] = fmt_pct_diff(x, ref, 4)
    return d


def pack_S(scaled_int, ref_S=None, places=8):
    d = {
        "exact_S": str(scaled_int),
        "dec": w20.fmt_dec_S(scaled_int, S, places),
    }
    if ref_S is not None:
        d["vs_ref_pct"] = w20.fmt_pct_num(scaled_int - ref_S, ref_S, 4)
    return d


def compute_head_pos_gcd_mr(q, M, cutoff, d_max, rho_map):
    """Compute exact Delta(a,b,d_odd), h_odd_map, ded_1d, ded_1d_rho, and survivors using deterministic MR."""
    delta_abd = defaultdict(F)
    h_odd_map = {1: F(1)}
    survivors = []
    ded_1d = F(0)
    ded_1d_rho = F(0)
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
        for r, _ in fac:
            if r >= 5:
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
        w_1d = F(k_bad, e) * odd_w
        ded_1d += w_1d
        ded_1d_rho += w_1d * rho_map[(min(a, 4), min(b, 2))]
        if a > max_a_bad:
            max_a_bad = a
        if b > max_b_bad:
            max_b_bad = b
        u_odd = e // ((1 << a) * (3 ** b))
        w = F(k_bad, u_odd) * odd_w
        dlist = w20.odd_divisor_weights(fac, d_max)
        if u_odd > d_max:
            tail_d_odd_orders += 1
        for d_odd, hd in dlist:
            delta_abd[(a, b, d_odd)] += w
            h_odd_map[d_odd] = hd
            d_odd_set.add(d_odd)

    return delta_abd, h_odd_map, sorted(d_odd_set), ded_1d, ded_1d_rho, survivors, {
        "n_gen": n_gen,
        "n_adm": n_adm,
        "n_bad": n_bad,
        "n_surv": len(survivors),
        "tail_d_odd_orders": tail_d_odd_orders,
        "max_a_bad": max_a_bad,
        "max_b_bad": max_b_bad,
    }


def compute_sxs_affine_dp1_exact(q, survivors, rho_map, alpha_cache, h2_cache, h3_cache):
    """Exact S=10^24 computation on ALL S x S pairs (diagonal + off-diagonal),
    tracking both indicator I_p and multiset w_p = v_q * I_p excess.
    """
    rho_int = {k: (v.numerator, v.denominator) for k, v in rho_map.items()}
    d0_num, d0_den = D0.numerator, D0.denominator
    q_pows = [q ** v for v in range(30)]
    p2_pows = [1 << k for k in range(40)]
    p3_pows = [3 ** k for k in range(30)]

    items = []
    vq_counts = Counter()
    for p, e, i, a, b, fac, odd_w in survivors:
        g2 = aff.normalize_grad(aff.get_gradient(p, e, 2, 4))
        g3 = aff.normalize_grad(aff.get_gradient(p, e, 3, 2))
        odd_dict = {r: k for r, k in fac if r >= 5}
        vq = v_p(e, q)
        vq_counts[vq] += 1
        dirs = {}
        for r, vr in odd_dict.items():
            dirs[r] = w20.get_direction_at_prime_power(p, e, r, vr)
        items.append((g2, g3, a, b, odd_dict, vq, dirs))

    by_grad = defaultdict(list)
    for it in items:
        by_grad[(it[0], it[1])].append(it)
    grad_keys = list(by_grad.keys())

    def get_alpha_H(g2, g2p, g3, g3p):
        k2 = (g2, g2p) if g2 <= g2p else (g2p, g2)
        k3 = (g3, g3p) if g3 <= g3p else (g3p, g3)
        if k2 not in h2_cache:
            h2_cache[k2] = aff.kernel_points(16, k2[0], k2[1])
        if k3 not in h3_cache:
            h3_cache[k3] = aff.kernel_points(9, k3[0], k3[1])
        pts2 = h2_cache[k2]
        pts3 = h3_cache[k3]
        akey = (pts2, pts3)
        if akey not in alpha_cache:
            alpha_cache[akey] = aff.compute_exact_alpha_for_H(pts2, pts3)
        return len(pts2), len(pts3), alpha_cache[akey]

    tot_gen_all_lo = 0
    tot_comb_w20_all_save_lo = 0
    tot_comb_dp1_all_save_lo = 0

    tot_diag_gen_w20_lo = 0
    tot_diag_gen_w20_hi = 0
    tot_diag_w20_aff_hi = 0
    tot_diag_dp1_aff_hi = 0
    tot_diag_dp1_rho_lo = 0
    tot_diag_dp1_unif_lo = 0

    tot_off_gen_w20_lo = 0
    tot_off_w20_hi = 0
    tot_off_dp1_hi = 0
    tot_off_dp1_save_over_w20_lo = 0
    tot_off_dp1_gen_only_hi = 0
    tot_off_dp1_aff_only_hi = 0

    # Multiset off-diagonal excess: sum_{p1 != p2} (vq1*vq2 - 1) * P(p1, p2)
    tot_off_vq_exc_w20_hi = 0
    tot_off_vq_exc_dp1_hi = 0
    n_off_pairs_vq_gt_1 = 0

    n_off_pairs_dp1_aff_wins = 0
    n_off_pairs_dp1_rho_wins = 0
    n_off_pairs_dir_imp = 0

    for idx1, gk1 in enumerate(grad_keys):
        g2, g3 = gk1
        lst1 = by_grad[gk1]
        for idx2 in range(idx1, len(grad_keys)):
            gk2 = grad_keys[idx2]
            g2p, g3p = gk2
            lst2 = by_grad[gk2]
            sz2, sz3, alpha_H = get_alpha_H(g2, g2p, g3, g3p)
            num_n = sz2 * sz3
            an = alpha_H.numerator * d0_num
            ad = alpha_H.denominator * d0_den
            aff_base_den = ad * 20736  # 256 * 81

            same_grp = (idx1 == idx2)
            n1 = len(lst1)
            for ii in range(n1):
                it1 = lst1[ii]
                _, _, a1, b1, od1, vq1, d1 = it1
                j_start = ii if same_grp else 0
                j_end = n1 if same_grp else len(lst2)
                lst_other = lst1 if same_grp else lst2
                for jj in range(j_start, j_end):
                    it2 = lst_other[jj]
                    is_diag = same_grp and (ii == jj)
                    mult = 1 if is_diag else 2
                    _, _, a2, b2, od2, vq2, d2 = it2

                    A = a1 if a1 >= a2 else a2
                    B_exp = b1 if b1 >= b2 else b2
                    rn, rd = rho_int[(A if A < 4 else 4, B_exp if B_exp < 2 else 2)]
                    den23 = p2_pows[A] * p3_pows[B_exp]
                    tail_den = p2_pows[A - 4 if A > 4 else 0] * p3_pows[B_exp - 2 if B_exp > 2 else 0]
                    aff_den = aff_base_den * tail_den

                    # Exact odd weight denominator (without D_prior) and D_prior power
                    den_odd = q_pows[vq1 + vq2]
                    n_odd = 0
                    rat_num = 1
                    rat_den = 1
                    if od1 or od2:
                        if od1:
                            for r, vx in od1.items():
                                vy = od2.get(r, 0)
                                mx = vx if vx >= vy else vy
                                den_odd *= r ** mx
                                n_odd += 1
                                if vy:
                                    g_a, g_b, m_a = d1[r]
                                    h_a, h_b, m_b = d2[r]
                                    mt = m_a if m_a <= m_b else m_b
                                    det = (g_a * h_b - h_a * g_b) % mt
                                    g_det = gcd(det, mt)
                                    rat_num *= g_det
                                    rat_den *= mt
                        if od2:
                            for r, vy in od2.items():
                                if r not in od1:
                                    den_odd *= r ** vy
                                    n_odd += 1

                    if n_odd == 0:
                        w20_lo = mult * (S // den_odd)
                        w20_hi = mult * ((S + den_odd - 1) // den_odd)
                        dp1_lo = w20_lo
                        dp1_hi = w20_hi
                    else:
                        dp_num = 20 ** n_odd
                        dp_den = 17 ** n_odd
                        w20_num_S = mult * dp_num * S
                        w20_den = dp_den * den_odd
                        w20_lo = w20_num_S // w20_den
                        w20_hi = (w20_num_S + w20_den - 1) // w20_den
                        dp1_num_S = mult * S
                        dp1_lo = dp1_num_S // den_odd
                        dp1_hi = (dp1_num_S + den_odd - 1) // den_odd

                    gen_w20_lo = (w20_lo * rn) // (rd * den23)
                    gen_w20_hi = (w20_hi * rn + rd * den23 - 1) // (rd * den23)
                    aff_w20_hi = (w20_hi * an * num_n + aff_den - 1) // aff_den
                    aff_used_w20_hi = aff_w20_hi if aff_w20_hi < gen_w20_lo else gen_w20_hi
                    if rat_num < rat_den:
                        comb_w20_hi = (aff_used_w20_hi * rat_num + rat_den - 1) // rat_den
                        if not is_diag:
                            n_off_pairs_dir_imp += mult
                    else:
                        comb_w20_hi = aff_w20_hi if aff_w20_hi < gen_w20_lo else gen_w20_hi

                    gen_dp1_lo = (dp1_lo * rn) // (rd * den23)
                    gen_dp1_hi = (dp1_hi * rn + rd * den23 - 1) // (rd * den23)
                    aff_dp1_hi = (dp1_hi * an * num_n + aff_den - 1) // aff_den
                    if aff_dp1_hi < gen_dp1_hi:
                        raw_dp1_hi = aff_dp1_hi
                        if not is_diag:
                            n_off_pairs_dp1_aff_wins += mult
                    else:
                        raw_dp1_hi = gen_dp1_hi
                        if not is_diag:
                            n_off_pairs_dp1_rho_wins += mult

                    if rat_num < rat_den:
                        comb_dp1_hi = (raw_dp1_hi * rat_num + rat_den - 1) // rat_den
                        gen_dp1_dir_hi = (gen_dp1_hi * rat_num + rat_den - 1) // rat_den
                        aff_dp1_dir_hi = (aff_dp1_hi * rat_num + rat_den - 1) // rat_den
                    else:
                        comb_dp1_hi = raw_dp1_hi
                        gen_dp1_dir_hi = gen_dp1_hi
                        aff_dp1_dir_hi = aff_dp1_hi

                    if comb_dp1_hi > comb_w20_hi:
                        comb_dp1_hi = comb_w20_hi

                    tot_gen_all_lo += gen_w20_lo
                    if comb_w20_hi < gen_w20_lo:
                        tot_comb_w20_all_save_lo += (gen_w20_lo - comb_w20_hi)
                    if comb_dp1_hi < gen_w20_lo:
                        tot_comb_dp1_all_save_lo += (gen_w20_lo - comb_dp1_hi)

                    if is_diag:
                        tot_diag_gen_w20_lo += gen_w20_lo
                        tot_diag_gen_w20_hi += gen_w20_hi
                        tot_diag_w20_aff_hi += comb_w20_hi
                        tot_diag_dp1_aff_hi += comb_dp1_hi
                        tot_diag_dp1_rho_lo += gen_dp1_lo
                        tot_diag_dp1_unif_lo += dp1_lo // den23
                    else:
                        tot_off_gen_w20_lo += gen_w20_lo
                        tot_off_w20_hi += comb_w20_hi
                        tot_off_dp1_hi += comb_dp1_hi
                        tot_off_dp1_gen_only_hi += gen_dp1_dir_hi
                        tot_off_dp1_aff_only_hi += aff_dp1_dir_hi
                        if comb_dp1_hi < comb_w20_hi:
                            tot_off_dp1_save_over_w20_lo += (comb_w20_hi - comb_dp1_hi)
                        vq_prod_exc = vq1 * vq2 - 1
                        if vq_prod_exc > 0:
                            n_off_pairs_vq_gt_1 += mult
                            tot_off_vq_exc_w20_hi += vq_prod_exc * comb_w20_hi
                            tot_off_vq_exc_dp1_hi += vq_prod_exc * comb_dp1_hi

    return {
        "vq_counts": {str(k): v for k, v in sorted(vq_counts.items())},
        "gen_all_lo_S": tot_gen_all_lo,
        "comb_w20_all_save_lo_S": tot_comb_w20_all_save_lo,
        "comb_dp1_all_save_lo_S": tot_comb_dp1_all_save_lo,
        "diag_gen_w20_lo_S": tot_diag_gen_w20_lo,
        "diag_gen_w20_hi_S": tot_diag_gen_w20_hi,
        "diag_w20_aff_hi_S": tot_diag_w20_aff_hi,
        "diag_dp1_aff_hi_S": tot_diag_dp1_aff_hi,
        "diag_dp1_rho_lo_S": tot_diag_dp1_rho_lo,
        "diag_dp1_unif_lo_S": tot_diag_dp1_unif_lo,
        "off_gen_w20_lo_S": tot_off_gen_w20_lo,
        "off_w20_hi_S": tot_off_w20_hi,
        "off_dp1_hi_S": tot_off_dp1_hi,
        "off_dp1_gen_only_hi_S": tot_off_dp1_gen_only_hi,
        "off_dp1_aff_only_hi_S": tot_off_dp1_aff_only_hi,
        "off_dp1_save_over_w20_lo_S": tot_off_dp1_save_over_w20_lo,
        "off_vq_exc_w20_hi_S": tot_off_vq_exc_w20_hi,
        "off_vq_exc_dp1_hi_S": tot_off_vq_exc_dp1_hi,
        "n_off_pairs_vq_gt_1": n_off_pairs_vq_gt_1,
        "n_off_pairs_dp1_aff_wins": n_off_pairs_dp1_aff_wins,
        "n_off_pairs_dp1_rho_wins": n_off_pairs_dp1_rho_wins,
        "n_off_pairs_dir_imp": n_off_pairs_dir_imp,
    }


def compute_vq_excess(survivors, rho_map):
    """Exact check of v_q >= 2 multiset excess: w_p = v_q * I_p vs I_p.

    Returns exact counts and diagonal excess sums (1/q^2) * sum_{p: v_q >= 2} v_q(v_q-1) * P(p).
    Note: P(p) = 1/(e_no_q * q^{2 v_q}) carries the 1/q^{v_q} factor for the q-power inside e
    and 1/q^{v_q} for the second factor in M2's q^2-normalized scaling.
    """
    n_surv = len(survivors)
    vq_counts = Counter()
    exc_unif = F(0)
    exc_rho = F(0)
    exc_w20 = F(0)
    vq_ge_2_primes = []
    for p, e, i, a, b, fac, odd_w in survivors:
        vq = v_p(e, Q)
        vq_counts[vq] += 1
        if vq >= 2:
            mult = vq * (vq - 1)
            e_no_q = e // (Q ** vq)
            p_unif = F(1, e_no_q * (Q ** (2 * vq)))
            rho_g = rho_map[(min(a, 4), min(b, 2))]
            exc_unif += mult * p_unif
            exc_rho += mult * rho_g * p_unif
            exc_w20 += mult * rho_g * odd_w * p_unif
            vq_ge_2_primes.append({"p": p, "e": e, "vq": vq, "mult": mult})
    n_ge_2 = sum(v for k, v in vq_counts.items() if k >= 2)
    return {
        "n_surv": n_surv,
        "vq_counts": {str(k): v for k, v in sorted(vq_counts.items())},
        "n_vq_ge_2": n_ge_2,
        "vq_ge_2_primes": vq_ge_2_primes,
        "frac_vq_ge_2": pack_frac(F(n_ge_2, n_surv), places=6) if n_surv else None,
        "diag_excess_unif": pack_frac(exc_unif, places=10),
        "diag_excess_rho": pack_frac(exc_rho, places=10),
        "diag_excess_w20": pack_frac(exc_w20, places=10),
        "diag_excess_unif_ceil_S": str(w20.ceil_S_frac(exc_unif)),
        "diag_excess_rho_ceil_S": str(w20.ceil_S_frac(exc_rho)),
        "diag_excess_w20_ceil_S": str(w20.ceil_S_frac(exc_w20)),
    }


def main():
    t_start = perf_counter()
    print("=" * 100)
    print("WAVE 25C-04: HEAVY-16 q=53 CUTOFF EXTENSION (5M -> 30M) & MULTISET v_q AUDIT")
    print("Guarantees: 0 floats | 0 bare asserts | python3 -O | exact S = 10^24 integers & Fractions")
    print("=" * 100, flush=True)

    # 1. Load rho_table, W20A-02 baseline, and W24A-04 clean Model B ledger
    rho_map, _, lam_fn, _ = w20.verify_and_build_lambda(RHO_JSON)
    lam_mat = {
        (s, t): (lam_fn(s, t).numerator, lam_fn(s, t).denominator)
        for s in range(S_MAX + 1)
        for t in range(T_MAX + 1)
    }

    with open(W20_JSON, "r", encoding="utf-8") as fh:
        w20_j = json.load(fh)
    w20_53 = next(r for r in w20_j["rows"] if r["q"] == Q)

    with open(W24A04_JSON, "r", encoding="utf-8") as fh:
        w24a04_j = json.load(fh)
    mb_53 = next(
        r for r in w24a04_j["audit_q11_97_exact_ab_rho"]["rows_q29_97"] if r["q"] == Q
    )
    mb_53_S = int(mb_53["new_stg_S"])
    mb_53_fr = F(mb_53_S, S)
    mb_53_old_S = int(mb_53["old_stg_S"])
    mb_53_old_fr = F(mb_53_old_S, S)

    qw_rho_hi_S = int(w20_53["exact_ball_qw_rho_hi_S"])
    w20_corr_pg_lo_S = int(w20_53["corr_pos_gcd_w20_lo_S"])
    w20_comb_all_save_lo_S = int(w20_53["comb_all_save_lo_S"])
    w20_m2_hi_S = int(w20_53["q_d2p_d4all_hi_S"])
    require(qw_rho_hi_S - w20_corr_pg_lo_S - w20_comb_all_save_lo_S == w20_m2_hi_S, "W20A-02 M2 identity mismatch")

    lem_c2 = w22.factorial_lemma_params(Q, DELTA, 2)["C_t"]
    half_q2 = F(Q * Q, 2)
    mu_unif = F(int(w20_53["mu_unif_hi_ceil_S"]), S)
    mu_rho = F(int(w20_53["mu_rho_hi_ceil_S"]), S)
    m2_w20_fr = F(w20_m2_hi_S, S)
    scarf_unif, _, _ = w20.scarf_rational(mu_unif, m2_w20_fr, DELTA)
    scarf_rho, _, _ = w20.scarf_rational(mu_rho, m2_w20_fr, DELTA)
    scarf_unif_S = int(w20_53["stg_w20_scf_unif_ceil_S"])
    scarf_rho_S = int(w20_53["stg_w20_scf_rho_ceil_S"])
    require(w20.ceil_S_frac(scarf_unif) == scarf_unif_S, "Scarf unif mismatch")
    require(w20.ceil_S_frac(scarf_rho) == scarf_rho_S, "Scarf rho mismatch")

    be_e2_unif = scarf_unif / lem_c2
    be_e2_rho = scarf_rho / lem_c2
    be_e2_mb = mb_53_fr / lem_c2
    be_m2_unif_S = w20.floor_S_frac(be_e2_unif / half_q2)
    be_m2_rho_S = w20.floor_S_frac(be_e2_rho / half_q2)
    be_m2_mb_S = w20.floor_S_frac(be_e2_mb / half_q2)

    print(
        f"Pinned W20A-02 q=53 (Model A): M2_hi = {w20.fmt_dec_S(w20_m2_hi_S, S, 8)} | "
        f"Scarf unif = {w20.fmt_dec_S(scarf_unif_S, S, 6)} ({w20_53['mode_unif']}) | "
        f"Scarf rho = {w20.fmt_dec_S(scarf_rho_S, S, 6)} ({w20_53['mode_rho']})"
    )
    print(
        f"Pinned W24A-04 q=53 (Model B): old_stg = {w20.fmt_dec_S(mb_53_old_S, S, 6)} ({mb_53['old_mode']}) -> "
        f"new_stg = {w20.fmt_dec_S(mb_53_S, S, 6)} ({mb_53['new_mode']})"
    )
    print(
        f"C_2 = {frac_str(lem_c2)} ({frac_dec_str(lem_c2, 10)}) | "
        f"Breakeven M2_eff < {w20.fmt_dec_S(be_m2_unif_S, S, 8)} (Model A unif) / "
        f"{w20.fmt_dec_S(be_m2_rho_S, S, 8)} (Model A rho) / "
        f"{w20.fmt_dec_S(be_m2_mb_S, S, 8)} (Model B W24A-04)\n",
        flush=True,
    )

    # 2. Build exact B=10^40 DFT basis + prefix vectors for Section D2+
    t_dft = perf_counter()
    psi, c1, c2 = w17.build_mod_basis_ball([5, 7, 11])
    pref_vecs = w20.build_base_prefix_vectors_ball(psi, c1, c2, S_MAX, T_MAX)
    pref_unpacked = {
        key: (
            [z[0] for z in vec],
            [z[1] for z in vec],
            [z[2] for z in vec],
            [(r if r >= 0 else -r) + (im if im >= 0 else -im) for r, im, _ in vec],
        )
        for key, vec in pref_vecs.items()
    }
    prior_ps = [r for r in h16.primes_upto(Q - 1) if r < Q]
    print(f"[DFT] Built exact B=10^40 basis & prefix vectors in {int((perf_counter() - t_dft)*1000)} ms", flush=True)

    alpha_cache = {}
    h2_cache = {}
    h3_cache = {}

    def eval_e2_bound(m2_eff_S):
        """Given scaled M2_eff_S, return exact E[e_2] and C_2 * E[e_2] stats vs Model A & Model B."""
        m2_fr = F(m2_eff_S, S)
        e2_fr = half_q2 * m2_fr
        chg_fr = lem_c2 * e2_fr
        chg_ceil_S = w20.ceil_S_frac(chg_fr)
        return {
            "M2_eff": pack_S(m2_eff_S, None, 8),
            "E_e2_upper": pack_frac(e2_fr, be_e2_unif, 6),
            "C2_times_E_e2_upper": pack_frac(chg_fr, scarf_unif, 6),
            "C2_times_E_e2_ceil_S": str(chg_ceil_S),
            "vs_W20_Scarf_rho_pct": fmt_pct_diff(chg_fr, scarf_rho, 4),
            "vs_W24A04_ModelB_q53_pct": fmt_pct_diff(chg_fr, mb_53_fr, 4),
            "delta_vs_W24A04_ModelB_q53_S": str(chg_ceil_S - mb_53_S),
            "delta_vs_W24A04_ModelB_q53_dec8": w20.fmt_dec_S(chg_ceil_S - mb_53_S, S, 8),
            "beats_W20_Scarf_unif": bool(chg_fr < scarf_unif),
            "beats_W20_Scarf_rho": bool(chg_fr < scarf_rho),
            "beats_W24A04_ModelB_q53": bool(chg_fr < mb_53_fr),
        }

    def run_cutoff(cutoff, verify_w20=False):
        t0 = perf_counter()
        print(f"\n--- Running CUTOFF = {cutoff:,d} (DMAX={DMAX}, M={M_WHEEL}) ---", flush=True)
        delta_abd, h_odd_map, d_odd_list, ded_1d, ded_1d_rho, survivors, stats = (
            compute_head_pos_gcd_mr(Q, M_WHEEL, cutoff, DMAX, rho_map)
        )
        t_enum = perf_counter()
        print(
            f"  [Enum] n_gen={stats['n_gen']:,d}, n_adm={stats['n_adm']:,d}, "
            f"n_bad={stats['n_bad']:,d}, n_surv={stats['n_surv']:,d}, "
            f"n_d_odd={len(d_odd_list)} ({t_enum - t0:.2f}s)",
            flush=True,
        )

        corr_pg_lo_S, n_cls = w20.compute_pos_gcd_correction_lo(
            Q, M_WHEEL, psi, prior_ps, d_odd_list, delta_abd, h_odd_map,
            pref_unpacked, lam_mat, S_MAX, T_MAX
        )
        t_d2 = perf_counter()
        print(
            f"  [D2+]  corr_pg_lo={w20.fmt_dec_S(corr_pg_lo_S, S, 8)} "
            f"(+{w20.fmt_dec_S(corr_pg_lo_S - w20_corr_pg_lo_S, S, 8)} vs W20 5M, "
            f"n_cls={n_cls:,d}, {t_d2 - t_enum:.2f}s)",
            flush=True,
        )

        sxs = compute_sxs_affine_dp1_exact(Q, survivors, rho_map, alpha_cache, h2_cache, h3_cache)
        t_sxs = perf_counter()
        print(
            f"  [SxS]  comb_w20_save_lo={w20.fmt_dec_S(sxs['comb_w20_all_save_lo_S'], S, 8)} | "
            f"comb_dp1_save_lo={w20.fmt_dec_S(sxs['comb_dp1_all_save_lo_S'], S, 8)} "
            f"({t_sxs - t_d2:.2f}s)",
            flush=True,
        )

        if verify_w20:
            require(stats["n_surv"] == int(w20_53["stats"]["n_surv"]), "5M n_surv mismatch vs W20A-02")
            require(corr_pg_lo_S == w20_corr_pg_lo_S, f"5M corr_pg_lo_S mismatch: {corr_pg_lo_S} != {w20_corr_pg_lo_S}")
            require(sxs["comb_w20_all_save_lo_S"] == w20_comb_all_save_lo_S, "5M comb_w20_all_save_lo_S mismatch")
            require(sxs["gen_all_lo_S"] == sxs["diag_gen_w20_lo_S"] + sxs["off_gen_w20_lo_S"], "gen split mismatch")
            print("  [VERIFY] EXACT BIT-FOR-BIT MATCH WITH W20A-02 AT 5,000,000!", flush=True)

        q_pg_hi_S = qw_rho_hi_S - corr_pg_lo_S
        require(q_pg_hi_S >= 0, "q_pg_hi_S < 0")

        m2_w20_rule_S = q_pg_hi_S - sxs["comb_w20_all_save_lo_S"]
        m2_dp1_rule_S = q_pg_hi_S - sxs["comb_dp1_all_save_lo_S"]
        require(0 <= m2_dp1_rule_S <= m2_w20_rule_S, "M2 monotonicity violation")

        m2_exact_full_diag_sub_S = (
            q_pg_hi_S - sxs["diag_gen_w20_lo_S"] - (sxs["off_gen_w20_lo_S"] - sxs["off_dp1_hi_S"])
        )
        require(m2_exact_full_diag_sub_S >= 0, "m2_exact_full_diag_sub_S < 0")
        m2_w20_minus_diag_aff_S = m2_w20_rule_S - sxs["diag_w20_aff_hi_S"]
        m2_dp1_minus_diag_unif_S = m2_dp1_rule_S - sxs["diag_dp1_unif_lo_S"]
        m2_dp1_minus_diag_rho_S = m2_dp1_rule_S - sxs["diag_dp1_rho_lo_S"]

        tail_rem_S = m2_exact_full_diag_sub_S - sxs["off_dp1_hi_S"]
        require(tail_rem_S >= 0, "tail_rem_S < 0")

        vq_info = compute_vq_excess(survivors, rho_map)
        diag_exc_w20_S = int(vq_info["diag_excess_w20_ceil_S"])
        off_exc_w20_S = sxs["off_vq_exc_w20_hi_S"]
        off_exc_dp1_S = sxs["off_vq_exc_dp1_hi_S"]

        # Multiset w_p = v_q * I_p effective M2 bounds (absorbing exact v_q(v_q-1) diagonal excess
        # and exact (v_q1*v_q2 - 1) off-diagonal excess among S x S survivors).
        wp_w20_rule_no_diag_S = m2_w20_rule_S + diag_exc_w20_S + off_exc_w20_S
        wp_dp1_full_diag_sub_S = m2_exact_full_diag_sub_S + diag_exc_w20_S + off_exc_dp1_S
        # Also report diagonal-excess-only variant (matching W24B-03 convention directly)
        wp_dp1_full_diag_sub_diag_only_S = m2_exact_full_diag_sub_S + diag_exc_w20_S

        bounds_Ip = {
            "w20_rule_no_diag": eval_e2_bound(m2_w20_rule_S),
            "dp1_all_sxs_no_diag": eval_e2_bound(m2_dp1_rule_S),
            "w20_rule_minus_diag_w20_aff": eval_e2_bound(m2_w20_minus_diag_aff_S),
            "dp1_all_sxs_minus_diag_unif": eval_e2_bound(m2_dp1_minus_diag_unif_S),
            "dp1_all_sxs_minus_diag_rho": eval_e2_bound(m2_dp1_minus_diag_rho_S),
            "dp1_all_sxs_exact_full_diag_sub": eval_e2_bound(m2_exact_full_diag_sub_S),
        }
        bounds_wp = {
            "w20_rule_no_diag_plus_diag_and_off_vq_exc": eval_e2_bound(wp_w20_rule_no_diag_S),
            "dp1_all_sxs_exact_full_diag_sub_plus_diag_vq_exc_only": eval_e2_bound(wp_dp1_full_diag_sub_diag_only_S),
            "dp1_all_sxs_exact_full_diag_sub_plus_diag_and_off_vq_exc": eval_e2_bound(wp_dp1_full_diag_sub_S),
        }

        b_best_Ip = bounds_Ip["dp1_all_sxs_exact_full_diag_sub"]
        b_best_wp = bounds_wp["dp1_all_sxs_exact_full_diag_sub_plus_diag_and_off_vq_exc"]
        print(
            f"  [M2]   w20_rule={w20.fmt_dec_S(m2_w20_rule_S, S, 8)} | "
            f"dp1_all={w20.fmt_dec_S(m2_dp1_rule_S, S, 8)} | "
            f"dp1_full_diag_sub={w20.fmt_dec_S(m2_exact_full_diag_sub_S, S, 8)} "
            f"(tail={w20.fmt_dec_S(tail_rem_S, S, 8)})"
        )
        print(
            f"  [vq]   n_vq>=2={vq_info['n_vq_ge_2']} | diag_exc_w20={vq_info['diag_excess_w20']['dec']} | "
            f"off_exc_dp1={w20.fmt_dec_S(off_exc_dp1_S, S, 10)} (n_off_pairs_vq>1={sxs['n_off_pairs_vq_gt_1']})"
        )
        print(
            f"  [BEST I_p] C2*E[e2] <= {b_best_Ip['C2_times_E_e2_upper']['dec']} "
            f"(vs W20 unif: {b_best_Ip['C2_times_E_e2_upper']['vs_ref_pct']}, "
            f"vs W20 rho: {b_best_Ip['vs_W20_Scarf_rho_pct']}, "
            f"vs ModelB W24A-04: {b_best_Ip['vs_W24A04_ModelB_q53_pct']})"
        )
        print(
            f"  [BEST w_p] C2*E[e2] <= {b_best_wp['C2_times_E_e2_upper']['dec']} "
            f"(vs W20 unif: {b_best_wp['C2_times_E_e2_upper']['vs_ref_pct']}, "
            f"vs W20 rho: {b_best_wp['vs_W20_Scarf_rho_pct']}, "
            f"vs ModelB W24A-04: {b_best_wp['vs_W24A04_ModelB_q53_pct']})",
            flush=True,
        )

        dt_ms = int((perf_counter() - t0) * 1000)
        return {
            "cutoff_e": cutoff,
            "runtime_ms": dt_ms,
            "stats": stats,
            "n_d_odd": len(d_odd_list),
            "n_std_classes_used": n_cls,
            "ded_1d_floor": pack_S(w20.floor_S_frac(ded_1d), None, 8),
            "ded_1d_rho_floor": pack_S(w20.floor_S_frac(ded_1d_rho), None, 8),
            "vq_analysis": {
                **vq_info,
                "off_vq_exc_w20_hi": pack_S(off_exc_w20_S, None, 10),
                "off_vq_exc_dp1_hi": pack_S(off_exc_dp1_S, None, 10),
                "n_off_pairs_vq_gt_1": sxs["n_off_pairs_vq_gt_1"],
            },
            "m2_decomposition": {
                "qw_rho_hi": pack_S(qw_rho_hi_S),
                "corr_pg_lo": pack_S(corr_pg_lo_S),
                "d2p_gain_over_w20_5M": pack_S(corr_pg_lo_S - w20_corr_pg_lo_S),
                "q_pg_hi_pre_sxs": pack_S(q_pg_hi_S),
                "comb_w20_all_save_lo": pack_S(sxs["comb_w20_all_save_lo_S"]),
                "comb_dp1_all_save_lo": pack_S(sxs["comb_dp1_all_save_lo_S"]),
                "diag_gen_w20_lo": pack_S(sxs["diag_gen_w20_lo_S"]),
                "diag_w20_aff_hi": pack_S(sxs["diag_w20_aff_hi_S"]),
                "diag_dp1_aff_hi": pack_S(sxs["diag_dp1_aff_hi_S"]),
                "diag_dp1_rho_lo": pack_S(sxs["diag_dp1_rho_lo_S"]),
                "diag_dp1_unif_lo": pack_S(sxs["diag_dp1_unif_lo_S"]),
                "off_gen_w20_lo": pack_S(sxs["off_gen_w20_lo_S"]),
                "off_w20_hi": pack_S(sxs["off_w20_hi_S"]),
                "off_dp1_hi": pack_S(sxs["off_dp1_hi_S"]),
                "off_dp1_gen_only_hi": pack_S(sxs["off_dp1_gen_only_hi_S"]),
                "off_dp1_aff_only_hi": pack_S(sxs["off_dp1_aff_only_hi_S"]),
                "off_dp1_save_over_w20_lo": pack_S(sxs["off_dp1_save_over_w20_lo_S"]),
                "tail_rem_e_gt_cutoff_plus_d2rem": pack_S(tail_rem_S),
                "n_off_pairs_dp1_aff_wins": sxs["n_off_pairs_dp1_aff_wins"],
                "n_off_pairs_dp1_rho_wins": sxs["n_off_pairs_dp1_rho_wins"],
                "n_off_pairs_dir_imp": sxs["n_off_pairs_dir_imp"],
            },
            "e2_bounds_Ip": bounds_Ip,
            "e2_bounds_wp_multiset": bounds_wp,
        }

    res_5m = run_cutoff(CUTOFF_BASELINE, verify_w20=True)
    res_30m = run_cutoff(CUTOFF_EXTEND, verify_w20=False)

    total_ms = int((perf_counter() - t_start) * 1000)

    best_5m_Ip = res_5m["e2_bounds_Ip"]["dp1_all_sxs_exact_full_diag_sub"]
    best_30m_Ip = res_30m["e2_bounds_Ip"]["dp1_all_sxs_exact_full_diag_sub"]
    best_30m_wp = res_30m["e2_bounds_wp_multiset"]["dp1_all_sxs_exact_full_diag_sub_plus_diag_and_off_vq_exc"]

    if best_30m_wp["beats_W24A04_ModelB_q53"]:
        overall_verdict = "PASS_BEATS_MODEL_B_AND_MODEL_A_BOTH_WEIGHTINGS"
    elif best_30m_wp["beats_W20_Scarf_rho"]:
        overall_verdict = "PASS_BEATS_MODEL_A_SCARF_BOTH_WEIGHTINGS_NOT_MODEL_B"
    elif best_30m_Ip["beats_W20_Scarf_rho"]:
        overall_verdict = "PASS_IP_ONLY_NO_GO_WP"
    else:
        overall_verdict = "NO_GO"

    script_path = os.path.abspath(__file__)
    input_sha256 = {
        "w25c04_q53_30m_audit.py": sha256_file(script_path),
        "w24b03_q31_tail_extend.py": sha256_file(W24B03_PY),
        "w24a04_full_ledger_compatibility_results.json": sha256_file(W24A04_JSON),
        "w20a02_heavy16_d6_scarf_results.json": sha256_file(W20_JSON),
        "rho_table.json": sha256_file(RHO_JSON),
    }

    payload = {
        "task": "Wave 25C-04: Heavy-16 q=53 30M Cutoff Extension & Multiset v_q Audit",
        "model_isolation": {
            "this_run_model": "Model A (pure C_2 * E[e_2] factorial lemma bound, isolated)",
            "comparison_model": "Model B (W24A-04 clean ledger q=53, SCARF_RATIONAL_ACTIVE)",
            "zero_cross_model_double_counting": True,
            "note": "Model A bounds are strictly separated from Model B W24A-04 total; NEVER subtract Model A deltas from Model B without recomputing under Model B weights.",
        },
        "arithmetic": "Exact int / fractions.Fraction only (0 floats, python3 -O, 0 bare asserts)",
        "total_runtime_ms": total_ms,
        "parameters": {
            "q": Q,
            "delta": frac_str(DELTA),
            "eta": frac_str(ETA),
            "D0": frac_str(D0),
            "D_prior_global": frac_str(D_PRIOR),
            "D_prior_SxS": "1",
            "M_wheel": M_WHEEL,
            "dmax": DMAX,
            "S_MAX": S_MAX,
            "T_MAX": T_MAX,
            "S": str(S),
            "B": str(B),
            "C_2": pack_frac(lem_c2, places=12),
            "half_q2": frac_str(half_q2),
            "cutoff_baseline": CUTOFF_BASELINE,
            "cutoff_extended": CUTOFF_EXTEND,
            "primality_test": "Deterministic Miller-Rabin bases (2,3,5,7,11,13,17,19,23,29,31,37), exact < 3.317e24",
            "unique_H_cached": len(alpha_cache),
        },
        "benchmarks": {
            "model_a_w20a02": {
                "M2_hi": pack_S(w20_m2_hi_S),
                "mu_unif_hi": pack_S(int(w20_53["mu_unif_hi_ceil_S"])),
                "mu_rho_hi": pack_S(int(w20_53["mu_rho_hi_ceil_S"])),
                "Scarf_unif": pack_S(scarf_unif_S, None, 6),
                "mode_unif": w20_53["mode_unif"],
                "Scarf_rho": pack_S(scarf_rho_S, None, 6),
                "mode_rho": w20_53["mode_rho"],
                "be_M2_unif": pack_S(be_m2_unif_S),
                "be_M2_rho": pack_S(be_m2_rho_S),
                "be_e2_unif": pack_frac(be_e2_unif, None, 6),
                "be_e2_rho": pack_frac(be_e2_rho, None, 6),
            },
            "model_b_w24a04_clean": {
                "old_stg_S": str(mb_53_old_S),
                "old_stg_dec6": w20.fmt_dec_S(mb_53_old_S, S, 6),
                "old_mode": mb_53["old_mode"],
                "new_stg_S": str(mb_53_S),
                "new_stg_dec6": w20.fmt_dec_S(mb_53_S, S, 6),
                "new_mode": mb_53["new_mode"],
                "saving_S": str(mb_53["saving_S"]),
                "saving_pct": mb_53["saving_pct"],
                "be_M2_mb": pack_S(be_m2_mb_S),
                "be_e2_mb": pack_frac(be_e2_mb, None, 6),
            },
        },
        "baseline_5M_verified": res_5m,
        "extended_30M": res_30m,
        "verdict": {
            "status": overall_verdict,
            "beats_W20_Scarf_unif_Ip": bool(best_30m_Ip["beats_W20_Scarf_unif"]),
            "beats_W20_Scarf_rho_Ip": bool(best_30m_Ip["beats_W20_Scarf_rho"]),
            "beats_W24A04_ModelB_q53_Ip": bool(best_30m_Ip["beats_W24A04_ModelB_q53"]),
            "beats_W20_Scarf_unif_wp": bool(best_30m_wp["beats_W20_Scarf_unif"]),
            "beats_W20_Scarf_rho_wp": bool(best_30m_wp["beats_W20_Scarf_rho"]),
            "beats_W24A04_ModelB_q53_wp": bool(best_30m_wp["beats_W24A04_ModelB_q53"]),
            "best_5M_Ip_C2_e2": best_5m_Ip["C2_times_E_e2_upper"],
            "best_30M_Ip_C2_e2": best_30m_Ip["C2_times_E_e2_upper"],
            "best_30M_wp_C2_e2": best_30m_wp["C2_times_E_e2_upper"],
            "best_30M_Ip_vs_W24A04_ModelB_pct": best_30m_Ip["vs_W24A04_ModelB_q53_pct"],
            "best_30M_wp_vs_W24A04_ModelB_pct": best_30m_wp["vs_W24A04_ModelB_q53_pct"],
            "delta_Ip_C2_e2_5M_to_30M": pack_frac(
                F(best_30m_Ip["C2_times_E_e2_upper"]["exact"]) - F(best_5m_Ip["C2_times_E_e2_upper"]["exact"]),
                None,
                6,
            ),
            "summary": (
                f"q=53 at CUTOFF=30,000,000 (n_surv={res_30m['stats']['n_surv']:,d}, "
                f"n_vq>=2={res_30m['vq_analysis']['n_vq_ge_2']}): "
                f"under dp1_all_sxs_exact_full_diag_sub, "
                f"I_p gives C_2*E[e_2] <= {best_30m_Ip['C2_times_E_e2_upper']['dec']} "
                f"({best_30m_Ip['C2_times_E_e2_upper']['vs_ref_pct']} vs Model A unif, "
                f"{best_30m_Ip['vs_W20_Scarf_rho_pct']} vs Model A rho, "
                f"{best_30m_Ip['vs_W24A04_ModelB_q53_pct']} vs Model B W24A-04 q=53); "
                f"multiset w_p=v_q*I_p (absorbing exact diag v_q(v_q-1) + off-diag (vq1*vq2-1) excess) "
                f"gives C_2*E[e_2] <= {best_30m_wp['C2_times_E_e2_upper']['dec']} "
                f"({best_30m_wp['vs_W20_Scarf_rho_pct']} vs Model A rho, "
                f"{best_30m_wp['vs_W24A04_ModelB_q53_pct']} vs Model B W24A-04 q=53). "
                f"Verdict: {overall_verdict}."
            ),
        },
        "sha256": input_sha256,
    }

    out_dir = os.path.dirname(script_path)
    out_json = os.path.join(out_dir, "w25c04_q53_30m_audit_results.json")
    with open(out_json, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)
    out_json_sha = sha256_file(out_json)

    print("\n" + "=" * 100)
    print(f"FINAL VERDICT (total runtime: {total_ms} ms)")
    print(payload["verdict"]["summary"])
    print(f"Wrote: {out_json}")
    print(f"SHA-256 w25c04_q53_30m_audit.py:           {input_sha256['w25c04_q53_30m_audit.py']}")
    print(f"SHA-256 w25c04_q53_30m_audit_results.json: {out_json_sha}")
    print("=" * 100, flush=True)


if __name__ == "__main__":
    main()
