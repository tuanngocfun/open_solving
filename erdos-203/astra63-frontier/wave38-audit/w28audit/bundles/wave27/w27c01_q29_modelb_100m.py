#!/usr/bin/env python3
"""Wave 27C-01: Model B-Native 100M Cutoff Extension for q = 29.

Pure exact integer / fractions.Fraction arithmetic (0 floats, 0 bare asserts, python3 -O ready).

References:
  - W25A-01 q=29 30M Model B-native:
      /working_dir/c_2679981ff44254c3/w25a01_q29_modelb_30m.py
      /working_dir/c_2679981ff44254c3/w25a01_q29_modelb_30m_results.json
  - W21A-02 Model B Heavy-16: /working_dir/c_c546c160d1747f12/w21a02_modelb_heavy16.py
  - W24A-04 Clean Model B ledger: /working_dir/c_e756a40856895973/w24a04_full_ledger_compatibility_results.json

Steps:
  1. Load W25A-01 30M reference results (exact S=10^24 integers) and W24A-04 Model B q=29 baseline.
  2. Enumerate q=29 survivors up to CUTOFF = 100,000,000 using deterministic Miller-Rabin
     (bases 2..37, exact for n < 3.317 * 10^24).
  3. Compute rigorous Model B-native upper bounds under `dp1_all_sxs_exact_full_diag_sub`
     with joint D_{5,7} = 20/17, D_prior = 1 on genuine survivors:
       - Indicator weighting I_p in {0, 1}
       - Multiset weighting w_p = v_q * I_p (whole-stage Model B M_{1,no-q,rho}^(385) geometric series
         under both 2D q^{-2v} and strictest conservative 1D q^{-v} weights).
  4. Report exact marginal saving vs W25A-01 30M for I_p, w_p (2D & 1D wholetail strictest),
     n_surv, tail_rem reduction, D2+ gain, SxS gain, and runtime.
  5. Save w27c01_q29_modelb_100m_results.json with SHA-256 hashes.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from math import comb, gcd
from time import perf_counter
import hashlib
import json
import os
import sys

W17_DIR = "/working_dir/c_f1747e554a7d588a/wave17_pkg/03_cardinality_free_wave17"
W15B03_DIR = "/working_dir/c_57752a0240576781/master/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine"
W21A02_DIR = "/working_dir/c_c546c160d1747f12"
W21A02_JSON = "/working_dir/c_c546c160d1747f12/w21a02_modelb_heavy16_results.json"
W24A04_JSON = "/working_dir/c_e756a40856895973/w24a04_full_ledger_compatibility_results.json"
W25A01_JSON = "/working_dir/c_2679981ff44254c3/w25a01_q29_modelb_30m_results.json"

for _p in (W17_DIR, W15B03_DIR, W21A02_DIR):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import w17a01_heavy16_m385 as w17
import w15b03_heavy16 as h16
import w15b03_affine_intersections as aff
import w21a02_modelb_heavy16 as mb

# ---------- Pinned Schedule Constants (exact int / Fraction only) ----------
Q = 29
S = 10 ** 24
B = 10 ** 40
DELTA = F(3, 20)
ETA = F(2257, 5184)
D0 = F(5184, 2257)
D_PRIOR = F(20, 17)
M_WHEEL = 385            # 5 * 7 * 11
DMAX = 5000
S_MAX = 16
T_MAX = 10

CUTOFF_PREV = 30_000_000
CUTOFF_EXTEND = 100_000_000

SMALL_PRIMES = tuple(h16.primes_upto(1000))
# Deterministic for all n < 3,317,044,064,679,887,385,961,981 (~3.317e24)
MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
MR_LIMIT = 3_317_044_064_679_887_385_961_981

cdiv = mb.cdiv
fdiv = mb.fdiv


def require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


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
    return f"{x.numerator}/{x.denominator}"


def dec_str(x, places=12):
    """Exact rounded-half-up decimal string from Fraction — zero floats."""
    x = F(x)
    neg = x < 0
    num = abs(x.numerator)
    den = x.denominator
    scale = 10 ** places
    scaled = (2 * num * scale + den) // (2 * den)
    whole, frac = divmod(scaled, scale)
    sign = "-" if neg and scaled != 0 else ""
    return f"{sign}{whole}.{frac:0{places}d}"


def dec_S(scaled_int, places=12):
    return dec_str(F(scaled_int, S), places)


def fmt_pct_num(num, den, places=4):
    if den == 0:
        return "0." + "0" * places + "%"
    neg = (num < 0) ^ (den < 0)
    an = abs(num)
    ad = abs(den)
    p10 = 10 ** places
    scaled = (2 * an * 100 * p10 + ad) // (2 * ad)
    q_part, r_part = divmod(scaled, p10)
    sign = "-" if neg and scaled != 0 else "+"
    return f"{sign}{q_part}.{r_part:0{places}d}%"


def lemma_C(q, delta, t):
    a = q * delta
    k = a.numerator // a.denominator + 1
    require(2 <= t <= k, f"t={t} out of range [2, {k}]")
    v = t * a / (t - 1)
    n_star = max(k, v.numerator // v.denominator)
    C_t = (n_star - a) / (q * (1 - delta) * comb(n_star, t))
    return C_t, n_star, k, a


def compute_head_modelb_mr(q, M, cutoff, d_max, rho_map):
    """Model B head enumeration using deterministic Miller-Rabin (mirrors W25A-01 / W21A-02 exactly)."""
    delta_c1 = defaultdict(F)
    delta_c2 = defaultdict(F)
    h_c1 = {1: F(1)}
    h_c2 = {1: F(1)}
    d_c1 = set()
    d_c2 = set()
    bad_c1_by_um = defaultdict(lambda: defaultdict(F))
    bad_c2_by_um = defaultdict(lambda: defaultdict(F))
    survivors = []
    ded_1d = F(0)
    ded_1d_rho = F(0)
    n_gen = 0
    n_adm = 0
    n_bad = 0
    n_bad_c1 = 0
    n_bad_c2 = 0
    tail_d_odd_orders = 0

    for e, fac in h16.smooth_orders(q, cutoff):
        v = dict(fac)
        a, b = v.get(2, 0), v.get(3, 0)
        v5, v7 = v.get(5, 0), v.get(7, 0)
        bs = h16.branches(a, b)
        n_gen += len(bs)
        k_bad = 0
        has_57 = (v5 > 0) or (v7 > 0)
        odd_w_ge11 = F(1)
        mask_ge11 = 0
        for r, _ in fac:
            if r >= 11:
                odd_w_ge11 *= D_PRIOR
                mask_ge11 |= (1 << r)
        odd_w = D_PRIOR * odd_w_ge11 if has_57 else odd_w_ge11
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
        u_odd = e // ((1 << a) * (3 ** b))
        vq = 0
        tmp = u_odd
        while tmp % q == 0:
            tmp //= q
            vq += 1
        q_pow = q ** vq
        u_ge11_no_q = u_odd // ((5 ** v5) * (7 ** v7) * q_pow)
        if has_57:
            n_bad_c2 += k_bad
            bad_c2_by_um[(u_ge11_no_q, mask_ge11)][(a, b)] += F(k_bad, (5 ** v5) * (7 ** v7) * q_pow)
        else:
            n_bad_c1 += k_bad
            bad_c1_by_um[(u_ge11_no_q, mask_ge11)][(a, b)] += F(k_bad, q_pow)
        w_1d = F(k_bad, e) * odd_w
        ded_1d += w_1d
        ded_1d_rho += w_1d * rho_map[(min(a, 4), min(b, 2))]
        w = F(k_bad, u_odd) * odd_w_ge11
        dlist = mb.odd_divisor_weights_modelb(fac, d_max, is_case2=has_57)
        if u_odd > d_max:
            tail_d_odd_orders += 1
        if has_57:
            for d_odd, hd in dlist:
                delta_c2[(a, b, d_odd)] += w
                h_c2[d_odd] = hd
                d_c2.add(d_odd)
        else:
            for d_odd, hd in dlist:
                delta_c1[(a, b, d_odd)] += w
                h_c1[d_odd] = hd
                d_c1.add(d_odd)

    return (
        delta_c1, h_c1, sorted(d_c1),
        delta_c2, h_c2, sorted(d_c2),
        bad_c1_by_um, bad_c2_by_um,
        ded_1d, ded_1d_rho, survivors,
        {
            "n_gen": n_gen,
            "n_adm": n_adm,
            "n_bad": n_bad,
            "n_bad_c1_coprime35": n_bad_c1,
            "n_bad_c2_div5or7": n_bad_c2,
            "n_surv": len(survivors),
            "tail_d_odd_orders": tail_d_odd_orders,
        },
    )


def m1_wheel_no_q_exact_modelb(q, M, rho_map=None):
    """Exact scaled-integer (S=10^24) upper bound on Model B 1D wheel-filtered M_1^(M)(q) WITHOUT q-adic factor."""
    primes_ge11 = [r for r in h16.primes_upto(q - 1) if r >= 11]

    def loc_1d_S(r, D, vmin):
        raw = {}
        if vmin == 0:
            raw[1] = F(1)
            for n, w in h16.progressions(r, M, 1):
                k = pow(r, n, M)
                raw[k] = raw.get(k, F(0)) + D * w
        else:
            for n, w in h16.progressions(r, M, vmin):
                k = pow(r, n, M)
                raw[k] = raw.get(k, F(0)) + D * w
        return {k: mb.ceil_S_frac(v) for k, v in raw.items()}

    def loc_1d_57_joint_S(D):
        g5 = {1: F(1)}
        for n, w in h16.progressions(5, M, 1):
            k = pow(5, n, M)
            g5[k] = g5.get(k, F(0)) + w
        g7 = {1: F(1)}
        for n, w in h16.progressions(7, M, 1):
            k = pow(7, n, M)
            g7[k] = g7.get(k, F(0)) + w
        raw = {1: F(1) - D}
        for u, wu in g5.items():
            for s, ws in g7.items():
                k = (u * s) % M
                raw[k] = raw.get(k, F(0)) + D * wu * ws
        return {k: mb.ceil_S_frac(v) for k, v in raw.items()}

    def conv_S(a, b):
        o = {}
        for u, w in a.items():
            for s, z in b.items():
                k = (u * s) % M
                o[k] = o.get(k, 0) + w * z
        return {k: cdiv(w, S) for k, w in o.items()}

    def base_1d_S(i):
        a_cap = 3 if rho_map is None else 4
        b_cap = 1 if rho_map is None else 2
        l2, l3 = {}, {}
        for n, w in h16.progressions(2, M, 0):
            k = (pow(2, n, M), min(n, a_cap))
            l2[k] = l2.get(k, F(0)) + w
        for n, w in h16.progressions(3, M, 0):
            k = (pow(3, n, M), min(n, b_cap))
            l3[k] = l3.get(k, F(0)) + w
        o = {}
        for (u, a), w in l2.items():
            for (s, c), z in l3.items():
                if h16.allowed(i, min(a, 3), min(c, 1)):
                    k = (u * s) % M
                    wt = w * z if rho_map is None else w * z * rho_map[(a, c)]
                    o[k] = o.get(k, F(0)) + wt
        return {k: mb.ceil_S_frac(v) for k, v in o.items()}

    tab = loc_1d_57_joint_S(D_PRIOR)
    for r in primes_ge11:
        tab = conv_S(tab, loc_1d_S(r, D_PRIOR, 0))

    q_residues = set()
    cur = q % M
    while cur not in q_residues:
        q_residues.add(cur)
        cur = (cur * q) % M

    per_i_pi = {i: conv_S(base_1d_S(i), tab) for i in (1, 2)}
    max_tot_S = 0
    min_tot_S = None
    for qres in sorted(q_residues):
        tot_S = 0
        for i in (1, 2):
            tot_S += sum(w for x, w in per_i_pi[i].items() if gcd(i * qres * x + 1, M) == 1)
        if tot_S > max_tot_S:
            max_tot_S = tot_S
        if min_tot_S is None or tot_S < min_tot_S:
            min_tot_S = tot_S
    unfiltered_S = sum(sum(per_i_pi[i].values()) for i in (1, 2))
    return F(max_tot_S, S), F(min_tot_S, S), F(unfiltered_S, S), len(q_residues)


def compute_sxs_modelb_dp1_exact(q, survivors, rho_map, alpha_cache, h2_cache, h3_cache):
    """Exact S=10^24 computation on ALL Model B S x S pairs (diagonal + off-diagonal)."""
    rho_int = {k: (v.numerator, v.denominator) for k, v in rho_map.items()}
    d0_num, d0_den = D0.numerator, D0.denominator
    q_pows = [q ** v for v in range(30)]
    p2_pows = [1 << k for k in range(40)]
    p3_pows = [3 ** k for k in range(30)]
    dp_num_tab = [20 ** k for k in range(25)]
    dp_den_tab = [17 ** k for k in range(25)]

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
            dirs[r] = mb.get_direction_at_prime_power(p, e, r, vr)
        items.append((g2, g3, a, b, odd_dict, vq, dirs, p, e, odd_w))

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
    tot_comb_mb_all_save_lo = 0
    tot_comb_dp1_all_save_lo = 0

    tot_diag_gen_mb_lo = 0
    tot_diag_gen_mb_hi = 0
    tot_diag_mb_aff_hi = 0
    tot_diag_dp1_aff_hi = 0
    tot_diag_dp1_rho_lo = 0
    tot_diag_dp1_unif_lo = 0

    tot_off_gen_mb_lo = 0
    tot_off_mb_hi = 0
    tot_off_dp1_hi = 0
    tot_off_dp1_save_over_mb_lo = 0

    n_off_pairs_dp1_aff_wins = 0
    n_off_pairs_dp1_rho_wins = 0
    n_off_pairs_dir_imp = 0

    head_vq_exc_2d_mb_hi = 0
    head_vq_exc_2d_dp1_hi = 0
    head_vq_exc_1d_mb_frac = F(0)
    head_vq_exc_1d_exact_frac = F(0)
    by_vq = defaultdict(lambda: {
        "count": 0,
        "min_e": None,
        "max_e": 0,
        "diag_gen_mb_lo_S": 0,
        "diag_mb_aff_hi_S": 0,
        "diag_dp1_aff_hi_S": 0,
        "exact_1d_mb_frac": F(0),
        "exact_1d_exact_frac": F(0),
    })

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
                _, _, a1, b1, od1, vq1, d1, p1, e1, odd_w1 = it1
                j_start = ii if same_grp else 0
                j_end = n1 if same_grp else len(lst2)
                lst_other = lst1 if same_grp else lst2
                for jj in range(j_start, j_end):
                    it2 = lst_other[jj]
                    is_diag = same_grp and (ii == jj)
                    mult = 1 if is_diag else 2
                    _, _, a2, b2, od2, vq2, d2, _, _, _ = it2

                    A = a1 if a1 >= a2 else a2
                    B_exp = b1 if b1 >= b2 else b2
                    rn, rd = rho_int[(A if A < 4 else 4, B_exp if B_exp < 2 else 2)]
                    den23 = p2_pows[A] * p3_pows[B_exp]
                    tail_den = p2_pows[A - 4 if A > 4 else 0] * p3_pows[B_exp - 2 if B_exp > 2 else 0]
                    aff_den = aff_base_den * tail_den

                    den_odd = q_pows[vq1 + vq2]
                    has_57 = False
                    n_ge11 = 0
                    rat_num = 1
                    rat_den = 1
                    if od1 or od2:
                        if od1:
                            for r, vx in od1.items():
                                vy = od2.get(r, 0)
                                mx = vx if vx >= vy else vy
                                den_odd *= r ** mx
                                if r == 5 or r == 7:
                                    has_57 = True
                                else:
                                    n_ge11 += 1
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
                                    if r == 5 or r == 7:
                                        has_57 = True
                                    else:
                                        n_ge11 += 1

                    n_d = n_ge11 + (1 if has_57 else 0)
                    if n_d == 0:
                        wmb_lo = mult * (S // den_odd)
                        wmb_hi = mult * ((S + den_odd - 1) // den_odd)
                        dp1_lo = wmb_lo
                        dp1_hi = wmb_hi
                    else:
                        dp_num = dp_num_tab[n_d]
                        dp_den = dp_den_tab[n_d]
                        wmb_num_S = mult * dp_num * S
                        wmb_den = dp_den * den_odd
                        wmb_lo = wmb_num_S // wmb_den
                        wmb_hi = (wmb_num_S + wmb_den - 1) // wmb_den
                        dp1_num_S = mult * S
                        dp1_lo = dp1_num_S // den_odd
                        dp1_hi = (dp1_num_S + den_odd - 1) // den_odd

                    # W21A-02 Model B baseline bounds
                    gen_mb_lo = (wmb_lo * rn) // (rd * den23)
                    gen_mb_hi = (wmb_hi * rn + rd * den23 - 1) // (rd * den23)
                    aff_mb_hi = (wmb_hi * an * num_n + aff_den - 1) // aff_den
                    aff_used_mb_hi = aff_mb_hi if aff_mb_hi < gen_mb_lo else gen_mb_hi
                    if rat_num < rat_den:
                        comb_mb_hi = (aff_used_mb_hi * rat_num + rat_den - 1) // rat_den
                        if not is_diag:
                            n_off_pairs_dir_imp += mult
                    else:
                        comb_mb_hi = aff_mb_hi if aff_mb_hi < gen_mb_lo else gen_mb_hi

                    # Exact D_prior = 1 bounds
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
                    else:
                        comb_dp1_hi = raw_dp1_hi

                    if comb_dp1_hi > comb_mb_hi:
                        comb_dp1_hi = comb_mb_hi

                    tot_gen_all_lo += gen_mb_lo
                    if comb_mb_hi < gen_mb_lo:
                        tot_comb_mb_all_save_lo += (gen_mb_lo - comb_mb_hi)
                    if comb_dp1_hi < gen_mb_lo:
                        tot_comb_dp1_all_save_lo += (gen_mb_lo - comb_dp1_hi)

                    if is_diag:
                        tot_diag_gen_mb_lo += gen_mb_lo
                        tot_diag_gen_mb_hi += gen_mb_hi
                        tot_diag_mb_aff_hi += comb_mb_hi
                        tot_diag_dp1_aff_hi += comb_dp1_hi
                        tot_diag_dp1_rho_lo += gen_dp1_lo
                        tot_diag_dp1_unif_lo += dp1_lo // den23

                        rho_g = rho_map[(A if A < 4 else 4, B_exp if B_exp < 2 else 2)]
                        p1d_exact = rho_g / e1
                        p1d_mb = odd_w1 * rho_g / e1
                        bkt = by_vq[vq1]
                        bkt["count"] += 1
                        if bkt["min_e"] is None or e1 < bkt["min_e"]:
                            bkt["min_e"] = e1
                        if e1 > bkt["max_e"]:
                            bkt["max_e"] = e1
                        bkt["diag_gen_mb_lo_S"] += gen_mb_lo
                        bkt["diag_mb_aff_hi_S"] += comb_mb_hi
                        bkt["diag_dp1_aff_hi_S"] += comb_dp1_hi
                        bkt["exact_1d_mb_frac"] += p1d_mb
                        bkt["exact_1d_exact_frac"] += p1d_exact
                        if vq1 >= 2:
                            exc = vq1 * (vq1 - 1)
                            head_vq_exc_2d_mb_hi += exc * comb_mb_hi
                            head_vq_exc_2d_dp1_hi += exc * comb_dp1_hi
                            head_vq_exc_1d_mb_frac += exc * p1d_mb
                            head_vq_exc_1d_exact_frac += exc * p1d_exact
                    else:
                        tot_off_gen_mb_lo += gen_mb_lo
                        tot_off_mb_hi += comb_mb_hi
                        tot_off_dp1_hi += comb_dp1_hi
                        if comb_dp1_hi < comb_mb_hi:
                            tot_off_dp1_save_over_mb_lo += (comb_mb_hi - comb_dp1_hi)

    return {
        "vq_counts": {str(k): v for k, v in sorted(vq_counts.items())},
        "gen_all_lo_S": tot_gen_all_lo,
        "comb_mb_all_save_lo_S": tot_comb_mb_all_save_lo,
        "comb_dp1_all_save_lo_S": tot_comb_dp1_all_save_lo,
        "diag_gen_mb_lo_S": tot_diag_gen_mb_lo,
        "diag_gen_mb_hi_S": tot_diag_gen_mb_hi,
        "diag_mb_aff_hi_S": tot_diag_mb_aff_hi,
        "diag_dp1_aff_hi_S": tot_diag_dp1_aff_hi,
        "diag_dp1_rho_lo_S": tot_diag_dp1_rho_lo,
        "diag_dp1_unif_lo_S": tot_diag_dp1_unif_lo,
        "off_gen_mb_lo_S": tot_off_gen_mb_lo,
        "off_mb_hi_S": tot_off_mb_hi,
        "off_dp1_hi_S": tot_off_dp1_hi,
        "off_dp1_save_over_mb_lo_S": tot_off_dp1_save_over_mb_lo,
        "n_off_pairs_dp1_aff_wins": n_off_pairs_dp1_aff_wins,
        "n_off_pairs_dp1_rho_wins": n_off_pairs_dp1_rho_wins,
        "n_off_pairs_dir_imp": n_off_pairs_dir_imp,
        "head_vq_exc_2d_mb_hi_S": head_vq_exc_2d_mb_hi,
        "head_vq_exc_2d_dp1_hi_S": head_vq_exc_2d_dp1_hi,
        "head_vq_exc_1d_mb_frac": head_vq_exc_1d_mb_frac,
        "head_vq_exc_1d_exact_frac": head_vq_exc_1d_exact_frac,
        "by_vq": dict(sorted(by_vq.items())),
    }


def main():
    t_start = perf_counter()
    print("=" * 100)
    print("WAVE 27C-01: MODEL B-NATIVE 100M CUTOFF EXTENSION FOR q = 29")
    print("Guarantees: 0 floats | 0 bare asserts | python3 -O | exact S = 10^24 integers & Fractions")
    print("=" * 100, flush=True)

    # 1. Load W24A-04 Model B q=29, W21A-02, and W25A-01 30M references
    with open(W24A04_JSON, "r", encoding="utf-8") as fh:
        w24a04 = json.load(fh)
    w24_row29 = next(r for r in w24a04["audit_q11_97_exact_ab_rho"]["rows_q29_97"] if r["q"] == Q)
    mb_q29_stg_S = int(w24_row29["new_stg_S"])
    require(mb_q29_stg_S == 34472739118847886342718, "W24A-04 q=29 mismatch")

    with open(W21A02_JSON, "r", encoding="utf-8") as fh:
        w21_j = json.load(fh)
    w21_29 = next(r for r in w21_j["rows"] if r["q"] == Q)
    mb_qw_rho_hi_S = int(w21_29["modelb_exact_ball_qw_rho_hi_S"])
    w21_corr_pg_lo_S = int(w21_29["corr_pos_gcd_modelb_lo_S"])

    with open(W25A01_JSON, "r", encoding="utf-8") as fh:
        w25 = json.load(fh)
    w25_30m = w25["extended_30M_modelb"]
    w25_30m_m2 = w25_30m["m2_decomposition"]
    w25_30m_b = w25_30m["bounds_vs_W24A04_ModelB"]
    w25_30m_ip_S = int(w25_30m_b["dp1_all_sxs_exact_full_diag_sub_I_p"]["C2_e2_ceil_S"])
    w25_30m_m2d_S = int(w25_30m_b["dp1_all_sxs_exact_full_diag_sub_multiset_wholetail_2d"]["C2_e2_ceil_S"])
    w25_30m_m1d_S = int(w25_30m_b["dp1_all_sxs_exact_full_diag_sub_multiset_wholetail_1d"]["C2_e2_ceil_S"])
    w25_30m_tail_rem_S = int(w25_30m_m2["tail_rem_S"])
    w25_30m_m2_eff_S = int(w25_30m_m2["m2_exact_full_diag_sub_S"])
    w25_30m_corr_pg_lo_S = int(w25_30m_m2["corr_pg_lo_S"])
    w25_30m_nsurv = int(w25_30m["stats"]["n_surv"])

    C2, n2, k_thr, a_thr = lemma_C(Q, DELTA, 2)
    require(C2 == F(73, 13804) and n2 == 8, f"C2 mismatch: {C2}, n*={n2}")
    half_q2 = F(Q * Q, 2)

    print(f"W24A-04 Model B q=29 = {dec_S(mb_q29_stg_S, 12)} (exact_S={mb_q29_stg_S})")
    print(f"W25A-01 30M ref: n_surv={w25_30m_nsurv:,d}, I_p={dec_S(w25_30m_ip_S, 12)} ({w25_30m_ip_S}), "
          f"w_p(2D)={dec_S(w25_30m_m2d_S, 12)} ({w25_30m_m2d_S}), "
          f"w_p(1D)={dec_S(w25_30m_m1d_S, 12)} ({w25_30m_m1d_S}), "
          f"tail_rem={dec_S(w25_30m_tail_rem_S, 12)} ({w25_30m_tail_rem_S})", flush=True)

    # 2. Build rho table, exact Model B DFT basis & prefix vectors
    t_dft = perf_counter()
    rho_map, lam_fn, _ = mb.verify_and_build_lambda(mb.RHO_JSON)
    lam_mat = {
        (s, t): (lam_fn(s, t).numerator, lam_fn(s, t).denominator)
        for s in range(S_MAX + 1)
        for t in range(T_MAX + 1)
    }
    psi, c1, c2 = w17.build_mod_basis_ball([5, 7, 11])
    pref_vecs = mb.build_base_prefix_vectors_ball(psi, c1, c2, S_MAX, T_MAX)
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
    print(f"[DFT] Built exact B=10^40 Model B basis & prefix vectors in {int((perf_counter() - t_dft) * 1000)} ms", flush=True)

    # 3. Exact whole-stage (head + tail) v_q(v_q-1) excess under Model B M_{1,no-q,rho}^(385)
    m1_noq_rho_max, m1_noq_rho_min, m1_noq_unfilt, n_qres = m1_wheel_no_q_exact_modelb(Q, M_WHEEL, rho_map=rho_map)
    geom_2d_q = F(2 * Q * Q, (Q * Q - 1) ** 3)  # x = 1/q^2
    geom_1d_q = F(2 * Q, (Q - 1) ** 3)          # x = 1/q
    e2_exc_2d_wholetail_hi = half_q2 * geom_2d_q * m1_noq_rho_max
    e2_exc_1d_wholetail_hi = F(1, 2) * geom_1d_q * m1_noq_rho_max
    require(dec_str(e2_exc_2d_wholetail_hi, 12) == w25["modelb_wholetail_vq_excess"]["wholetail_excess_2d_E_e2_dec12"],
            "wholetail 2D mismatch vs W25A-01")
    require(dec_str(e2_exc_1d_wholetail_hi, 12) == w25["modelb_wholetail_vq_excess"]["wholetail_excess_1d_E_e2_dec12"],
            "wholetail 1D mismatch vs W25A-01")
    print(
        f"[v_q] Model B M1_noq_rho_max = {dec_str(m1_noq_rho_max, 8)} (n_qres={n_qres}) | "
        f"wholetail C2*E[e2] excess: 2D={dec_str(C2 * e2_exc_2d_wholetail_hi, 12)}, "
        f"1D={dec_str(C2 * e2_exc_1d_wholetail_hi, 12)}",
        flush=True,
    )

    alpha_cache = {}
    h2_cache = {}
    h3_cache = {}

    def eval_bound(e2_fr, ref_30m_S):
        chg_fr = C2 * e2_fr
        chg_ceil_S = mb.ceil_S_frac(chg_fr)
        delta_vs_mb_S = chg_ceil_S - mb_q29_stg_S
        delta_vs_30m_S = chg_ceil_S - ref_30m_S
        return {
            "E_e2_dec12": dec_str(e2_fr, 12),
            "C2_e2_ceil_S": str(chg_ceil_S),
            "C2_e2_dec12": dec_str(chg_fr, 12),
            "delta_vs_W24A04_ModelB_S": str(delta_vs_mb_S),
            "delta_vs_W24A04_ModelB_dec12": dec_S(delta_vs_mb_S, 12),
            "delta_vs_W24A04_ModelB_pct": fmt_pct_num(delta_vs_mb_S, mb_q29_stg_S, 4),
            "beats_W24A04_ModelB": bool(chg_ceil_S < mb_q29_stg_S),
            "delta_vs_W25A01_30M_S": str(delta_vs_30m_S),
            "delta_vs_W25A01_30M_dec12": dec_S(delta_vs_30m_S, 12),
            "delta_vs_W25A01_30M_pct": fmt_pct_num(delta_vs_30m_S, ref_30m_S, 4),
            "improves_W25A01_30M": bool(chg_ceil_S < ref_30m_S),
        }

    # 4. Run CUTOFF = 100,000,000
    t0 = perf_counter()
    print(f"\n--- Running Model B CUTOFF = {CUTOFF_EXTEND:,d} (DMAX={DMAX}, M={M_WHEEL}) ---", flush=True)
    (
        delta_c1, h_c1, d_c1,
        delta_c2, h_c2, d_c2,
        bad_c1_by_um, bad_c2_by_um,
        ded_1d, ded_1d_rho, survivors, stats,
    ) = compute_head_modelb_mr(Q, M_WHEEL, CUTOFF_EXTEND, DMAX, rho_map)
    t_enum = perf_counter()
    print(
        f"  [Enum] n_gen={stats['n_gen']:,d}, n_adm={stats['n_adm']:,d}, "
        f"n_bad={stats['n_bad']:,d} (c1={stats['n_bad_c1_coprime35']:,d}, c2={stats['n_bad_c2_div5or7']:,d}), "
        f"n_surv={stats['n_surv']:,d} (+{stats['n_surv'] - w25_30m_nsurv:,d} vs 30M) ({t_enum - t0:.2f}s)",
        flush=True,
    )

    corr_pg_raw_lo, corr_c1_lo, corr_c2_lo, n_cls_c1, n_cls_c2 = mb.compute_pos_gcd_modelb_lo(
        Q, M_WHEEL, psi, prior_ps, d_c1, delta_c1, h_c1, d_c2, delta_c2, h_c2,
        pref_unpacked, lam_mat, S_MAX, T_MAX
    )
    t_d2 = perf_counter()
    cross_c1c2_hi_S = mb.compute_cross_c1c2_hi_S(bad_c1_by_um, bad_c2_by_um, rho_map)
    t_cross = perf_counter()
    corr_pg_lo_S = corr_pg_raw_lo - cross_c1c2_hi_S
    require(corr_pg_lo_S >= 0, "corr_pg_lo_S < 0")
    d2p_gain_over_30m_S = corr_pg_lo_S - w25_30m_corr_pg_lo_S
    print(
        f"  [D2+]  corr_pg_lo={dec_S(corr_pg_lo_S, 10)} (raw={dec_S(corr_pg_raw_lo, 10)}, "
        f"cross={dec_S(cross_c1c2_hi_S, 10)}, gain_vs_30M={dec_S(d2p_gain_over_30m_S, 10)}, "
        f"d2={t_d2 - t_enum:.2f}s, cross={t_cross - t_d2:.2f}s)",
        flush=True,
    )

    sxs = compute_sxs_modelb_dp1_exact(Q, survivors, rho_map, alpha_cache, h2_cache, h3_cache)
    t_sxs = perf_counter()
    print(
        f"  [SxS]  comb_mb_save_lo={dec_S(sxs['comb_mb_all_save_lo_S'], 10)} | "
        f"comb_dp1_save_lo={dec_S(sxs['comb_dp1_all_save_lo_S'], 10)} ({t_sxs - t_cross:.2f}s)",
        flush=True,
    )

    q_pg_hi_S = mb_qw_rho_hi_S - corr_pg_lo_S
    require(q_pg_hi_S >= 0, "q_pg_hi_S < 0")

    m2_mb_rule_S = q_pg_hi_S - sxs["comb_mb_all_save_lo_S"]
    m2_dp1_rule_S = q_pg_hi_S - sxs["comb_dp1_all_save_lo_S"]
    m2_exact_full_diag_sub_S = q_pg_hi_S - sxs["diag_gen_mb_lo_S"] - (sxs["off_gen_mb_lo_S"] - sxs["off_dp1_hi_S"])
    require(m2_exact_full_diag_sub_S >= 0, "m2_exact_full_diag_sub_S < 0")
    tail_rem_S = m2_exact_full_diag_sub_S - sxs["off_dp1_hi_S"]
    require(tail_rem_S >= 0, "tail_rem_S < 0")
    tail_rem_delta_vs_30m_S = tail_rem_S - w25_30m_tail_rem_S
    m2_eff_delta_vs_30m_S = m2_exact_full_diag_sub_S - w25_30m_m2_eff_S

    m2_mb_rule_minus_diag_aff_S = m2_mb_rule_S - sxs["diag_mb_aff_hi_S"]

    e2_ind = half_q2 * F(m2_exact_full_diag_sub_S, S)
    e2_multi_full2d = e2_ind + e2_exc_2d_wholetail_hi
    e2_multi_full1d = e2_ind + e2_exc_1d_wholetail_hi
    e2_ind_mb_rule_diag = half_q2 * F(m2_mb_rule_minus_diag_aff_S, S)

    e2_head_exc_2d_mb = half_q2 * F(sxs["head_vq_exc_2d_mb_hi_S"], S)
    e2_head_exc_2d_dp1 = half_q2 * F(sxs["head_vq_exc_2d_dp1_hi_S"], S)
    e2_head_exc_1d_mb = F(1, 2) * sxs["head_vq_exc_1d_mb_frac"]

    n_vq_ge_2 = sum(b["count"] for vq, b in sxs["by_vq"].items() if vq >= 2)
    by_vq_out = {}
    for vq, b in sorted(sxs["by_vq"].items()):
        exc = vq * (vq - 1)
        by_vq_out[str(vq)] = {
            "count": b["count"],
            "vq_vq_minus_1": exc,
            "min_e": b["min_e"],
            "max_e": b["max_e"],
            "diag_gen_mb_lo_S": str(b["diag_gen_mb_lo_S"]),
            "diag_mb_aff_hi_S": str(b["diag_mb_aff_hi_S"]),
            "diag_dp1_aff_hi_S": str(b["diag_dp1_aff_hi_S"]),
            "q2_half_excess_2d_mb_dec12": dec_str(half_q2 * F(exc * b["diag_mb_aff_hi_S"], S), 12),
            "half_excess_1d_mb_dec12": dec_str(F(exc, 2) * b["exact_1d_mb_frac"], 12),
        }

    w25_mb_rule_diag_S = int(w25_30m_b["mb_rule_minus_diag_aff_I_p"]["C2_e2_ceil_S"])
    bounds = {
        "dp1_all_sxs_exact_full_diag_sub_I_p": eval_bound(e2_ind, w25_30m_ip_S),
        "dp1_all_sxs_exact_full_diag_sub_multiset_wholetail_2d": eval_bound(e2_multi_full2d, w25_30m_m2d_S),
        "dp1_all_sxs_exact_full_diag_sub_multiset_wholetail_1d": eval_bound(e2_multi_full1d, w25_30m_m1d_S),
        "mb_rule_minus_diag_aff_I_p": eval_bound(e2_ind_mb_rule_diag, w25_mb_rule_diag_S),
    }

    run_100m_ms = int((perf_counter() - t0) * 1000)
    total_ms = int((perf_counter() - t_start) * 1000)

    b_ind = bounds["dp1_all_sxs_exact_full_diag_sub_I_p"]
    b_m2d = bounds["dp1_all_sxs_exact_full_diag_sub_multiset_wholetail_2d"]
    b_m1d = bounds["dp1_all_sxs_exact_full_diag_sub_multiset_wholetail_1d"]
    print(
        f"  [M2]   mb_rule={dec_S(m2_mb_rule_S, 10)} | dp1_all={dec_S(m2_dp1_rule_S, 10)} | "
        f"dp1_full_diag_sub={dec_S(m2_exact_full_diag_sub_S, 10)} (delta_30M={dec_S(m2_eff_delta_vs_30m_S, 10)})"
    )
    print(
        f"  [TAIL] tail_rem={dec_S(tail_rem_S, 10)} (delta_30M={dec_S(tail_rem_delta_vs_30m_S, 10)}, "
        f"{fmt_pct_num(tail_rem_delta_vs_30m_S, w25_30m_tail_rem_S, 4)})"
    )
    print(
        f"  [I_p]  C2*E[e2] <= {b_ind['C2_e2_dec12']} "
        f"(vs 30M: {b_ind['delta_vs_W25A01_30M_S']} [{b_ind['delta_vs_W25A01_30M_dec12']}, {b_ind['delta_vs_W25A01_30M_pct']}] | "
        f"vs W24A-04: {b_ind['delta_vs_W24A04_ModelB_dec12']}, {b_ind['delta_vs_W24A04_ModelB_pct']})"
    )
    print(
        f"  [w_2D] C2*E[e2] <= {b_m2d['C2_e2_dec12']} "
        f"(vs 30M: {b_m2d['delta_vs_W25A01_30M_S']} [{b_m2d['delta_vs_W25A01_30M_dec12']}, {b_m2d['delta_vs_W25A01_30M_pct']}] | "
        f"vs W24A-04: {b_m2d['delta_vs_W24A04_ModelB_dec12']}, {b_m2d['delta_vs_W24A04_ModelB_pct']})"
    )
    print(
        f"  [w_1D] C2*E[e2] <= {b_m1d['C2_e2_dec12']} "
        f"(vs 30M: {b_m1d['delta_vs_W25A01_30M_S']} [{b_m1d['delta_vs_W25A01_30M_dec12']}, {b_m1d['delta_vs_W25A01_30M_pct']}] | "
        f"vs W24A-04: {b_m1d['delta_vs_W24A04_ModelB_dec12']}, {b_m1d['delta_vs_W24A04_ModelB_pct']})",
        flush=True,
    )

    payload = {
        "wave": "27C-01",
        "title": "Model B-Native 100M Cutoff Extension for q = 29",
        "arithmetic": "Exact int / fractions.Fraction only (0 floats, 0 bare asserts, verified under python3 -O)",
        "total_runtime_ms": total_ms,
        "runtime_breakdown_ms": {
            "enum_100m_ms": int((t_enum - t0) * 1000),
            "d2p_ms": int((t_d2 - t_enum) * 1000),
            "cross_c1c2_ms": int((t_cross - t_d2) * 1000),
            "sxs_ms": int((t_sxs - t_cross) * 1000),
            "total_100m_ms": run_100m_ms,
        },
        "parameters": {
            "q": Q,
            "S": str(S),
            "B": str(B),
            "delta": frac_str(DELTA),
            "eta": frac_str(ETA),
            "D0": frac_str(D0),
            "D_prior_ModelB": "20/17 (single joint block for {5,7}; separate per r >= 11)",
            "D_prior_SxS": "1 (genuine survivors)",
            "M_wheel": M_WHEEL,
            "DMAX": DMAX,
            "S_MAX": S_MAX,
            "T_MAX": T_MAX,
            "cutoff_previous": CUTOFF_PREV,
            "cutoff_extended": CUTOFF_EXTEND,
            "C2_exact": frac_str(C2),
            "n_star": n2,
            "half_q2": frac_str(half_q2),
            "primality_test": "Deterministic Miller-Rabin bases (2,3,5,7,11,13,17,19,23,29,31,37), exact < 3.317e24",
            "unique_H_cached": len(alpha_cache),
        },
        "references": {
            "w24a04_modelb_q29_S": str(mb_q29_stg_S),
            "w24a04_modelb_q29_dec12": dec_S(mb_q29_stg_S, 12),
            "w25a01_30m_source_json": W25A01_JSON,
            "w25a01_30m_n_surv": w25_30m_nsurv,
            "w25a01_30m_runtime_ms": int(w25_30m["runtime_ms"]),
            "w25a01_30m_I_p_ceil_S": str(w25_30m_ip_S),
            "w25a01_30m_I_p_dec12": dec_S(w25_30m_ip_S, 12),
            "w25a01_30m_w_p_2d_ceil_S": str(w25_30m_m2d_S),
            "w25a01_30m_w_p_2d_dec12": dec_S(w25_30m_m2d_S, 12),
            "w25a01_30m_w_p_1d_ceil_S": str(w25_30m_m1d_S),
            "w25a01_30m_w_p_1d_dec12": dec_S(w25_30m_m1d_S, 12),
            "w25a01_30m_m2_eff_S": str(w25_30m_m2_eff_S),
            "w25a01_30m_tail_rem_S": str(w25_30m_tail_rem_S),
            "w25a01_30m_tail_rem_dec12": dec_S(w25_30m_tail_rem_S, 12),
            "w25a01_30m_corr_pg_lo_S": str(w25_30m_corr_pg_lo_S),
        },
        "modelb_wholetail_vq_excess": {
            "n_q_residues_mod_385": n_qres,
            "m1_no_q_rho_modelb_max_dec12": dec_str(m1_noq_rho_max, 12),
            "m1_no_q_rho_modelb_min_dec12": dec_str(m1_noq_rho_min, 12),
            "m1_no_q_unfiltered_modelb_dec12": dec_str(m1_noq_unfilt, 12),
            "geom_sum_2d_q_exact": frac_str(geom_2d_q),
            "geom_sum_1d_q_exact": frac_str(geom_1d_q),
            "wholetail_excess_2d_E_e2_dec12": dec_str(e2_exc_2d_wholetail_hi, 12),
            "wholetail_excess_2d_C2_e2_dec12": dec_str(C2 * e2_exc_2d_wholetail_hi, 12),
            "wholetail_excess_1d_E_e2_dec12": dec_str(e2_exc_1d_wholetail_hi, 12),
            "wholetail_excess_1d_C2_e2_dec12": dec_str(C2 * e2_exc_1d_wholetail_hi, 12),
        },
        "extended_100M_modelb": {
            "cutoff_e": CUTOFF_EXTEND,
            "runtime_ms": run_100m_ms,
            "stats": stats,
            "n_surv_gain_over_30M": stats["n_surv"] - w25_30m_nsurv,
            "n_d_odd_c1": len(d_c1),
            "n_d_odd_c2": len(d_c2),
            "n_std_classes_c1": n_cls_c1,
            "n_std_classes_c2": n_cls_c2,
            "ded_1d_floor_S": str(mb.floor_S_frac(ded_1d)),
            "ded_1d_rho_floor_S": str(mb.floor_S_frac(ded_1d_rho)),
            "n_vq_ge_2": n_vq_ge_2,
            "vq_breakdown": by_vq_out,
            "head_vq_excess_diagnostic": {
                "e2_excess_2d_mb_hi_dec12": dec_str(e2_head_exc_2d_mb, 12),
                "C2_e2_excess_2d_mb_hi_dec12": dec_str(C2 * e2_head_exc_2d_mb, 12),
                "e2_excess_2d_dp1_hi_dec12": dec_str(e2_head_exc_2d_dp1, 12),
                "e2_excess_1d_mb_dec12": dec_str(e2_head_exc_1d_mb, 12),
            },
            "m2_decomposition": {
                "modelb_qw_rho_hi_S": str(mb_qw_rho_hi_S),
                "corr_pg_raw_lo_S": str(corr_pg_raw_lo),
                "cross_c1c2_hi_S": str(cross_c1c2_hi_S),
                "corr_pg_lo_S": str(corr_pg_lo_S),
                "d2p_gain_over_5M_S": str(corr_pg_lo_S - w21_corr_pg_lo_S),
                "d2p_gain_over_30M_S": str(d2p_gain_over_30m_S),
                "d2p_gain_over_30M_dec12": dec_S(d2p_gain_over_30m_S, 12),
                "q_pg_hi_S": str(q_pg_hi_S),
                "comb_mb_all_save_lo_S": str(sxs["comb_mb_all_save_lo_S"]),
                "comb_dp1_all_save_lo_S": str(sxs["comb_dp1_all_save_lo_S"]),
                "diag_gen_mb_lo_S": str(sxs["diag_gen_mb_lo_S"]),
                "diag_mb_aff_hi_S": str(sxs["diag_mb_aff_hi_S"]),
                "diag_dp1_aff_hi_S": str(sxs["diag_dp1_aff_hi_S"]),
                "diag_dp1_rho_lo_S": str(sxs["diag_dp1_rho_lo_S"]),
                "diag_dp1_unif_lo_S": str(sxs["diag_dp1_unif_lo_S"]),
                "off_gen_mb_lo_S": str(sxs["off_gen_mb_lo_S"]),
                "off_mb_hi_S": str(sxs["off_mb_hi_S"]),
                "off_dp1_hi_S": str(sxs["off_dp1_hi_S"]),
                "off_dp1_save_over_mb_lo_S": str(sxs["off_dp1_save_over_mb_lo_S"]),
                "m2_exact_full_diag_sub_S": str(m2_exact_full_diag_sub_S),
                "m2_exact_full_diag_sub_dec12": dec_S(m2_exact_full_diag_sub_S, 12),
                "m2_exact_full_diag_sub_delta_vs_30M_S": str(m2_eff_delta_vs_30m_S),
                "m2_exact_full_diag_sub_delta_vs_30M_dec12": dec_S(m2_eff_delta_vs_30m_S, 12),
                "m2_exact_full_diag_sub_delta_vs_30M_pct": fmt_pct_num(m2_eff_delta_vs_30m_S, w25_30m_m2_eff_S, 4),
                "tail_rem_S": str(tail_rem_S),
                "tail_rem_dec12": dec_S(tail_rem_S, 12),
                "tail_rem_delta_vs_30M_S": str(tail_rem_delta_vs_30m_S),
                "tail_rem_delta_vs_30M_dec12": dec_S(tail_rem_delta_vs_30m_S, 12),
                "tail_rem_delta_vs_30M_pct": fmt_pct_num(tail_rem_delta_vs_30m_S, w25_30m_tail_rem_S, 4),
                "n_off_pairs_dp1_aff_wins": sxs["n_off_pairs_dp1_aff_wins"],
                "n_off_pairs_dp1_rho_wins": sxs["n_off_pairs_dp1_rho_wins"],
                "n_off_pairs_dir_imp": sxs["n_off_pairs_dir_imp"],
            },
            "bounds_vs_W24A04_and_W25A01_30M": bounds,
        },
        "verdict": {
            "PASS_I_p_beats_30M": b_ind["improves_W25A01_30M"],
            "PASS_w_p_1d_beats_30M": b_m1d["improves_W25A01_30M"],
            "overall_status": "PASS" if (b_ind["improves_W25A01_30M"] and b_m1d["improves_W25A01_30M"]) else "NO-GAIN",
            "marginal_saving_I_p_vs_30M_S": b_ind["delta_vs_W25A01_30M_S"],
            "marginal_saving_I_p_vs_30M_dec12": b_ind["delta_vs_W25A01_30M_dec12"],
            "marginal_saving_I_p_vs_30M_pct": b_ind["delta_vs_W25A01_30M_pct"],
            "marginal_saving_w_p_2d_vs_30M_S": b_m2d["delta_vs_W25A01_30M_S"],
            "marginal_saving_w_p_2d_vs_30M_dec12": b_m2d["delta_vs_W25A01_30M_dec12"],
            "marginal_saving_w_p_2d_vs_30M_pct": b_m2d["delta_vs_W25A01_30M_pct"],
            "marginal_saving_w_p_1d_vs_30M_S": b_m1d["delta_vs_W25A01_30M_S"],
            "marginal_saving_w_p_1d_vs_30M_dec12": b_m1d["delta_vs_W25A01_30M_dec12"],
            "marginal_saving_w_p_1d_vs_30M_pct": b_m1d["delta_vs_W25A01_30M_pct"],
            "summary": (
                f"Model B-native q=29 at CUTOFF=100M (dp1_all_sxs_exact_full_diag_sub): "
                f"n_surv={stats['n_surv']:,d} (+{stats['n_surv'] - w25_30m_nsurv:,d} vs 30M); "
                f"tail_rem={dec_S(tail_rem_S, 12)} ({fmt_pct_num(tail_rem_delta_vs_30m_S, w25_30m_tail_rem_S, 4)} vs 30M); "
                f"I_p={b_ind['C2_e2_dec12']} (vs 30M: {b_ind['delta_vs_W25A01_30M_S']}, {b_ind['delta_vs_W25A01_30M_pct']}); "
                f"w_p(2D)={b_m2d['C2_e2_dec12']} (vs 30M: {b_m2d['delta_vs_W25A01_30M_S']}, {b_m2d['delta_vs_W25A01_30M_pct']}); "
                f"w_p(1D)={b_m1d['C2_e2_dec12']} (vs 30M: {b_m1d['delta_vs_W25A01_30M_S']}, {b_m1d['delta_vs_W25A01_30M_pct']})."
            ),
        },
    }

    out_dir = os.path.dirname(os.path.abspath(__file__))
    out_json = os.path.join(out_dir, "w27c01_q29_modelb_100m_results.json")
    with open(out_json, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)

    print("\n" + "=" * 100)
    print(f"FINAL VERDICT: {payload['verdict']['overall_status']} (total runtime: {total_ms} ms)")
    print(payload["verdict"]["summary"])
    print("=" * 100)
    for path in (os.path.abspath(__file__), out_json):
        with open(path, "rb") as fh:
            h = hashlib.sha256(fh.read()).hexdigest()
        print(f"SHA-256 {path}: {h}")


if __name__ == "__main__":
    main()
