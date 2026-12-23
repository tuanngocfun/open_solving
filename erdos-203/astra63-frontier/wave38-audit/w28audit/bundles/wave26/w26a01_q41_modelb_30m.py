#!/usr/bin/env python3
"""Wave 26A-01: Model B-Native 30M Weighted C_2 * E[e_2] for q = 41.

Pure exact integer / fractions.Fraction arithmetic (0 floats, 0 bare asserts, python3 -O ready).
Joint D_{5,7} = 20/17 (Model B).

References:
  - W21A-02 Model B Heavy-16: /working_dir/c_c546c160d1747f12/w21a02_modelb_heavy16.py
  - W24A-04 Clean Model B ledger: /working_dir/c_e756a40856895973/w24a04_full_ledger_compatibility_results.json
  - W25A-01 q=29 Model B-native 30M template: /working_dir/c_2679981ff44254c3/w25a01_q29_modelb_30m.py

Steps:
  1. Extract exact Model B q=41 baseline from W24A-04 (28553677332603968169208, 0.028554).
  2. Verify bit-for-bit parity vs W21A-02 Model B q=41 at CUTOFF = 5,000,000.
  3. Compute exact Model B-native 30M (dp1_all_sxs_exact_full_diag_sub, 0 floats,
     deterministic Miller-Rabin bases 2..37, exact for n < 3.317e24) for both:
       - Indicator weighting I_p in {0, 1}
       - Full e <= 30M multiset w_p = v_q * I_p weighting (absorbing v_q(v_q-1) diag
         + (v_q1*v_q2 - 1) off-diag excess, plus rigorous whole-stage Model B
         M_{1,no-q,rho}^(385) geometric series under both 2D q^{-2v} and 1D q^{-v}).
  4. Report exact integer delta at S = 10^24 vs W24A-04 Model B q=41.
  5. Save w26a01_q41_modelb_30m_results.json with SHA-256 hashes.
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

for _p in (W17_DIR, W15B03_DIR, W21A02_DIR):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import w17a01_heavy16_m385 as w17
import w15b03_heavy16 as h16
import w15b03_affine_intersections as aff
import w21a02_modelb_heavy16 as mb

# ---------- Pinned Schedule Constants (exact int / Fraction only) ----------
Q = 41
S = 10 ** 24
B = 10 ** 40
DELTA = F(3, 20)
ETA = F(2257, 5184)
D0 = F(5184, 2257)
D_PRIOR = F(20, 17)
CHARGE_DEN = F(51, 100)  # 4 * delta * (1 - delta)
M_WHEEL = 385            # 5 * 7 * 11
DMAX = 5000
S_MAX = 16
T_MAX = 10

CUTOFF_BASELINE = 5_000_000
CUTOFF_EXTEND = 30_000_000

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
    """Model B head enumeration using deterministic Miller-Rabin (mirrors W21A-02 exactly)."""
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
    """Exact scaled-integer (S=10^24) upper bound on Model B 1D wheel-filtered M_1^(M)(q) WITHOUT q-adic factor.

    Uses Model B joint {5,7} block:
      f_{5,7}^{joint}(x_5, x_7; D) = (1 - D) + D * g_5(x_5) * g_7(x_7)
    and separate D_prior = 20/17 for each odd prime 11 <= r < q.
    Takes worst-case residue class r_q = q^v mod M across all v >= 1.
    """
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
    """Exact S=10^24 computation on ALL Model B S x S pairs (diagonal + off-diagonal).

    Model B odd distortion exponent:
      n_d = (1 if {5,7} & (od1 | od2) else 0) + #{r >= 11 : r in (od1 | od2)}.
    Under D_prior = 1 (genuine survivors), odd weight has D_prior exponent 0.
    Computes exact W21A-02 baseline (comb_mb_all_save_lo_S) AND exact D_prior=1
    affine + D4+ tightening (comb_dp1_all_save_lo_S), separating diagonal and off-diagonal,
    plus exact head v_q(v_q-1) diagonal and (v_q1*v_q2 - 1) off-diagonal multiset excess.
    """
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

    # Head v_q(v_q-1) diag excess & (v_q1*v_q2 - 1) off-diag excess accumulators
    head_diag_vq_exc_2d_mb_hi = 0
    head_diag_vq_exc_2d_dp1_hi = 0
    head_off_vq_exc_2d_mb_hi = 0
    head_off_vq_exc_2d_dp1_hi = 0
    head_diag_vq_exc_1d_mb_frac = F(0)
    head_diag_vq_exc_1d_exact_frac = F(0)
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
                            head_diag_vq_exc_2d_mb_hi += exc * comb_mb_hi
                            head_diag_vq_exc_2d_dp1_hi += exc * comb_dp1_hi
                            head_diag_vq_exc_1d_mb_frac += exc * p1d_mb
                            head_diag_vq_exc_1d_exact_frac += exc * p1d_exact
                    else:
                        tot_off_gen_mb_lo += gen_mb_lo
                        tot_off_mb_hi += comb_mb_hi
                        tot_off_dp1_hi += comb_dp1_hi
                        if comb_dp1_hi < comb_mb_hi:
                            tot_off_dp1_save_over_mb_lo += (comb_mb_hi - comb_dp1_hi)
                        off_exc = vq1 * vq2 - 1
                        if off_exc > 0:
                            head_off_vq_exc_2d_mb_hi += off_exc * comb_mb_hi
                            head_off_vq_exc_2d_dp1_hi += off_exc * comb_dp1_hi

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
        "head_diag_vq_exc_2d_mb_hi_S": head_diag_vq_exc_2d_mb_hi,
        "head_diag_vq_exc_2d_dp1_hi_S": head_diag_vq_exc_2d_dp1_hi,
        "head_off_vq_exc_2d_mb_hi_S": head_off_vq_exc_2d_mb_hi,
        "head_off_vq_exc_2d_dp1_hi_S": head_off_vq_exc_2d_dp1_hi,
        "head_diag_vq_exc_1d_mb_frac": head_diag_vq_exc_1d_mb_frac,
        "head_diag_vq_exc_1d_exact_frac": head_diag_vq_exc_1d_exact_frac,
        "by_vq": dict(sorted(by_vq.items())),
    }


def main():
    t_start = perf_counter()
    print("=" * 100)
    print("WAVE 26A-01: MODEL B-NATIVE 30M WEIGHTED C_2 * E[e_2] FOR q = 41")
    print("Guarantees: 0 floats | 0 bare asserts | python3 -O | exact S = 10^24 integers & Fractions")
    print("=" * 100, flush=True)

    # 1. Extract exact Model B q=41 contribution & exact (A,B)-rho status from W24A-04 JSON
    with open(W24A04_JSON, "r", encoding="utf-8") as fh:
        w24a04 = json.load(fh)
    w24_row41 = next(r for r in w24a04["audit_q11_97_exact_ab_rho"]["rows_q29_97"] if r["q"] == Q)
    mb_q41_stg_S = int(w24_row41["new_stg_S"])
    mb_q41_old_stg_S = int(w24_row41["old_stg_S"])
    require(mb_q41_stg_S == mb_q41_old_stg_S == 28553677332603968169208, "W24A-04 q=41 mismatch")
    require(w24_row41["new_mode"] == "BBMST_CLAMP_MU_GE_STAR", "Unexpected W24A-04 q=41 mode")

    with open(W21A02_JSON, "r", encoding="utf-8") as fh:
        w21_j = json.load(fh)
    w21_41 = next(r for r in w21_j["rows"] if r["q"] == Q)
    mb_qw_rho_hi_S = int(w21_41["modelb_exact_ball_qw_rho_hi_S"])
    w21_corr_pg_lo_S = int(w21_41["corr_pos_gcd_modelb_lo_S"])
    w21_corr_c1_lo_S = int(w21_41["corr_pos_gcd_c1_lo_S"])
    w21_corr_c2_lo_S = int(w21_41["corr_pos_gcd_c2_lo_S"])
    w21_cross_c1c2_hi_S = int(w21_41["cross_c1c2_hi_S"])
    w21_gen_head_lo_S = int(w21_41["gen_head_lo_S"])
    w21_comb_save_lo_S = int(w21_41["comb_all_save_lo_S"])
    w21_m2_hi_S = int(w21_41["q_d2p_d4all_hi_S"])
    require(mb_qw_rho_hi_S - w21_corr_pg_lo_S - w21_comb_save_lo_S == w21_m2_hi_S, "W21A-02 M2 identity mismatch")
    require(int(w21_41["stg_modelb_scf_unif_ceil_S"]) == mb_q41_stg_S, "W21A-02 vs W24A-04 mismatch")

    w24a04_clean_total_S = int(
        w24a04["non_double_counting_audit"]["clean_model_b_total_after_w23c02_and_m1_rho_11_97"]["S"]
    )

    C2, n2, k_thr, a_thr = lemma_C(Q, DELTA, 2)
    require(C2 == F(39, 15334) and n2 == 12, f"C2 mismatch: {C2}, n*={n2}")
    half_q2 = F(Q * Q, 2)
    mb_q41_ref = F(mb_q41_stg_S, S)
    be_e2_mb = mb_q41_ref / C2
    be_m2_mb_S = mb.floor_S_frac(be_e2_mb / half_q2)

    print(f"W24A-04 Model B q=41 = {dec_S(mb_q41_stg_S, 12)} (exact_S={mb_q41_stg_S}, mode={w24_row41['new_mode']})")
    print(
        f"  exact (A,B)-rho mu_rho_hi = {dec_S(int(w24_row41['mu_rho_hi_ceil_S']), 12)} "
        f"vs mu_star = {dec_S(int(w24_row41['mu_star_floor_S']), 12)} (saving=0)"
    )
    print(f"W24A-04 Clean Total  = {dec_S(w24a04_clean_total_S, 12)} (exact_S={w24a04_clean_total_S})")
    print(
        f"C_2 = {frac_str(C2)} (n*={n2}, a={frac_str(a_thr)}, k={k_thr}) | "
        f"Model B breakeven: E[e_2] < {dec_str(be_e2_mb, 8)}, M2_eff < {dec_S(be_m2_mb_S, 10)}\n",
        flush=True,
    )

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
    geom_2d_q = F(2 * Q * Q, (Q * Q - 1) ** 3)  # sum_{v>=2} v(v-1) q^{-2v}
    geom_1d_q = F(2 * Q, (Q - 1) ** 3)          # sum_{v>=2} v(v-1) q^{-v}
    e2_exc_2d_wholetail_hi = half_q2 * geom_2d_q * m1_noq_rho_max
    e2_exc_1d_wholetail_hi = F(1, 2) * geom_1d_q * m1_noq_rho_max
    print(
        f"[v_q] Model B M1_noq_rho_max = {dec_str(m1_noq_rho_max, 8)} (n_qres={n_qres}) | "
        f"wholetail C2*E[e2] diag excess: 2D={dec_str(C2 * e2_exc_2d_wholetail_hi, 12)}, "
        f"1D={dec_str(C2 * e2_exc_1d_wholetail_hi, 12)}",
        flush=True,
    )

    alpha_cache = {}
    h2_cache = {}
    h3_cache = {}

    def eval_bound_vs_modelb(e2_fr):
        chg_fr = C2 * e2_fr
        chg_ceil_S = mb.ceil_S_frac(chg_fr)
        delta_vs_mb_S = chg_ceil_S - mb_q41_stg_S  # negative = saving, positive = worse
        return {
            "E_e2_dec12": dec_str(e2_fr, 12),
            "C2_e2_ceil_S": str(chg_ceil_S),
            "C2_e2_dec12": dec_str(chg_fr, 12),
            "delta_vs_W24A04_ModelB_S": str(delta_vs_mb_S),
            "delta_vs_W24A04_ModelB_dec12": dec_S(delta_vs_mb_S, 12),
            "delta_vs_W24A04_ModelB_pct": fmt_pct_num(delta_vs_mb_S, mb_q41_stg_S, 4),
            "beats_W24A04_ModelB": bool(chg_ceil_S < mb_q41_stg_S),
        }

    def run_cutoff(cutoff, verify_w21=False):
        t0 = perf_counter()
        print(f"\n--- Running Model B CUTOFF = {cutoff:,d} (DMAX={DMAX}, M={M_WHEEL}) ---", flush=True)
        (
            delta_c1, h_c1, d_c1,
            delta_c2, h_c2, d_c2,
            bad_c1_by_um, bad_c2_by_um,
            ded_1d, ded_1d_rho, survivors, stats,
        ) = compute_head_modelb_mr(Q, M_WHEEL, cutoff, DMAX, rho_map)
        t_enum = perf_counter()
        print(
            f"  [Enum] n_gen={stats['n_gen']:,d}, n_adm={stats['n_adm']:,d}, "
            f"n_bad={stats['n_bad']:,d} (c1={stats['n_bad_c1_coprime35']:,d}, c2={stats['n_bad_c2_div5or7']:,d}), "
            f"n_surv={stats['n_surv']:,d} ({t_enum - t0:.2f}s)",
            flush=True,
        )

        corr_pg_raw_lo, corr_c1_lo, corr_c2_lo, n_cls_c1, n_cls_c2 = mb.compute_pos_gcd_modelb_lo(
            Q, M_WHEEL, psi, prior_ps, d_c1, delta_c1, h_c1, d_c2, delta_c2, h_c2,
            pref_unpacked, lam_mat, S_MAX, T_MAX,
        )
        t_d2 = perf_counter()
        cross_c1c2_hi_S = mb.compute_cross_c1c2_hi_S(bad_c1_by_um, bad_c2_by_um, rho_map)
        t_cross = perf_counter()
        corr_pg_lo_S = corr_pg_raw_lo - cross_c1c2_hi_S
        require(corr_pg_lo_S >= 0, "corr_pg_lo_S < 0")
        print(
            f"  [D2+]  c1={dec_S(corr_c1_lo, 8)}, c2={dec_S(corr_c2_lo, 8)}, "
            f"cross={dec_S(cross_c1c2_hi_S, 8)} => corr_pg_lo={dec_S(corr_pg_lo_S, 8)} "
            f"(gain_vs_5M={dec_S(corr_pg_lo_S - w21_corr_pg_lo_S, 8)}, "
            f"d2={t_d2 - t_enum:.2f}s, cross={t_cross - t_d2:.2f}s)",
            flush=True,
        )

        sxs = compute_sxs_modelb_dp1_exact(Q, survivors, rho_map, alpha_cache, h2_cache, h3_cache)
        t_sxs = perf_counter()
        print(
            f"  [SxS]  comb_mb_save_lo={dec_S(sxs['comb_mb_all_save_lo_S'], 8)} | "
            f"comb_dp1_save_lo={dec_S(sxs['comb_dp1_all_save_lo_S'], 8)} ({t_sxs - t_cross:.2f}s)",
            flush=True,
        )

        if verify_w21:
            require(stats["n_surv"] == int(w21_41["stats"]["n_surv"]), "5M n_surv mismatch vs W21A-02")
            require(stats["n_gen"] == int(w21_41["stats"]["n_gen"]), "5M n_gen mismatch vs W21A-02")
            require(stats["n_adm"] == int(w21_41["stats"]["n_adm"]), "5M n_adm mismatch vs W21A-02")
            require(stats["n_bad"] == int(w21_41["stats"]["n_bad"]), "5M n_bad mismatch vs W21A-02")
            require(corr_c1_lo == w21_corr_c1_lo_S, f"5M corr_c1_lo mismatch: {corr_c1_lo} != {w21_corr_c1_lo_S}")
            require(corr_c2_lo == w21_corr_c2_lo_S, f"5M corr_c2_lo mismatch: {corr_c2_lo} != {w21_corr_c2_lo_S}")
            require(cross_c1c2_hi_S == w21_cross_c1c2_hi_S, "5M cross_c1c2_hi_S mismatch")
            require(corr_pg_lo_S == w21_corr_pg_lo_S, f"5M corr_pg_lo_S mismatch: {corr_pg_lo_S} != {w21_corr_pg_lo_S}")
            require(sxs["comb_mb_all_save_lo_S"] == w21_comb_save_lo_S, "5M comb_mb_all_save_lo_S mismatch")
            require(sxs["gen_all_lo_S"] == w21_gen_head_lo_S, "5M gen_head_lo_S mismatch")
            require(sxs["gen_all_lo_S"] == sxs["diag_gen_mb_lo_S"] + sxs["off_gen_mb_lo_S"], "gen split mismatch")
            print("  [VERIFY] EXACT BIT-FOR-BIT MATCH WITH W21A-02 MODEL B AT 5,000,000!", flush=True)

        q_pg_hi_S = mb_qw_rho_hi_S - corr_pg_lo_S
        require(q_pg_hi_S >= 0, "q_pg_hi_S < 0")

        m2_mb_rule_S = q_pg_hi_S - sxs["comb_mb_all_save_lo_S"]
        m2_dp1_rule_S = q_pg_hi_S - sxs["comb_dp1_all_save_lo_S"]
        # Exact full diagonal subtraction (pure Model B):
        #   q_pg_hi_S >= sum_diag gen_mb_lo + sum_off gen_mb_lo + tail
        m2_exact_full_diag_sub_S = q_pg_hi_S - sxs["diag_gen_mb_lo_S"] - (sxs["off_gen_mb_lo_S"] - sxs["off_dp1_hi_S"])
        require(m2_exact_full_diag_sub_S >= 0, "m2_exact_full_diag_sub_S < 0")
        tail_rem_S = m2_exact_full_diag_sub_S - sxs["off_dp1_hi_S"]
        require(tail_rem_S >= 0, "tail_rem_S < 0")

        # Conservative W21A-02 rule minus diag_mb_aff_hi (diagnostic)
        m2_mb_rule_minus_diag_aff_S = m2_mb_rule_S - sxs["diag_mb_aff_hi_S"]

        e2_ind = half_q2 * F(m2_exact_full_diag_sub_S, S)
        # Head exact excess (diag v_q(v_q-1) + off-diag v_q1*v_q2 - 1) under Model B D_prior=1
        e2_head_diag_exc_2d_mb = half_q2 * F(sxs["head_diag_vq_exc_2d_mb_hi_S"], S)
        e2_head_diag_exc_2d_dp1 = half_q2 * F(sxs["head_diag_vq_exc_2d_dp1_hi_S"], S)
        e2_head_off_exc_2d_mb = half_q2 * F(sxs["head_off_vq_exc_2d_mb_hi_S"], S)
        e2_head_off_exc_2d_dp1 = half_q2 * F(sxs["head_off_vq_exc_2d_dp1_hi_S"], S)
        e2_head_diag_exc_1d_mb = F(1, 2) * sxs["head_diag_vq_exc_1d_mb_frac"]

        # Full e <= 30M multiset w_p = v_q * I_p:
        #   - whole-stage 2D diag excess + head off-diag excess
        #   - conservative whole-stage 1D diag excess + head off-diag excess
        e2_multi_head_only_dp1 = e2_ind + e2_head_diag_exc_2d_dp1 + e2_head_off_exc_2d_dp1
        e2_multi_full2d = e2_ind + e2_exc_2d_wholetail_hi + e2_head_off_exc_2d_dp1
        e2_multi_full1d = e2_ind + e2_exc_1d_wholetail_hi + e2_head_off_exc_2d_dp1
        e2_ind_mb_rule_diag = half_q2 * F(m2_mb_rule_minus_diag_aff_S, S)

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

        bounds = {
            "dp1_all_sxs_exact_full_diag_sub_I_p": eval_bound_vs_modelb(e2_ind),
            "dp1_all_sxs_exact_full_diag_sub_multiset_head_diag_plus_off_dp1": eval_bound_vs_modelb(e2_multi_head_only_dp1),
            "dp1_all_sxs_exact_full_diag_sub_multiset_wholetail_2d_plus_off_dp1": eval_bound_vs_modelb(e2_multi_full2d),
            "dp1_all_sxs_exact_full_diag_sub_multiset_wholetail_1d_plus_off_dp1": eval_bound_vs_modelb(e2_multi_full1d),
            "mb_rule_minus_diag_aff_I_p": eval_bound_vs_modelb(e2_ind_mb_rule_diag),
        }

        b_ind = bounds["dp1_all_sxs_exact_full_diag_sub_I_p"]
        b_mhead = bounds["dp1_all_sxs_exact_full_diag_sub_multiset_head_diag_plus_off_dp1"]
        b_m2d = bounds["dp1_all_sxs_exact_full_diag_sub_multiset_wholetail_2d_plus_off_dp1"]
        b_m1d = bounds["dp1_all_sxs_exact_full_diag_sub_multiset_wholetail_1d_plus_off_dp1"]
        print(
            f"  [M2]   mb_rule={dec_S(m2_mb_rule_S, 8)} | dp1_all={dec_S(m2_dp1_rule_S, 8)} | "
            f"dp1_full_diag_sub={dec_S(m2_exact_full_diag_sub_S, 8)} (tail={dec_S(tail_rem_S, 8)})"
        )
        print(
            f"  [I_p]  C2*E[e2] <= {b_ind['C2_e2_dec12']} (delta={b_ind['delta_vs_W24A04_ModelB_S']}, "
            f"{b_ind['delta_vs_W24A04_ModelB_pct']}, BEAT={b_ind['beats_W24A04_ModelB']})"
        )
        print(
            f"  [w_hd] C2*E[e2] <= {b_mhead['C2_e2_dec12']} (delta={b_mhead['delta_vs_W24A04_ModelB_S']}, "
            f"{b_mhead['delta_vs_W24A04_ModelB_pct']}, BEAT={b_mhead['beats_W24A04_ModelB']})"
        )
        print(
            f"  [w_2D] C2*E[e2] <= {b_m2d['C2_e2_dec12']} (delta={b_m2d['delta_vs_W24A04_ModelB_S']}, "
            f"{b_m2d['delta_vs_W24A04_ModelB_pct']}, BEAT={b_m2d['beats_W24A04_ModelB']})"
        )
        print(
            f"  [w_1D] C2*E[e2] <= {b_m1d['C2_e2_dec12']} (delta={b_m1d['delta_vs_W24A04_ModelB_S']}, "
            f"{b_m1d['delta_vs_W24A04_ModelB_pct']}, BEAT={b_m1d['beats_W24A04_ModelB']})",
            flush=True,
        )

        return {
            "cutoff_e": cutoff,
            "runtime_ms": int((perf_counter() - t0) * 1000),
            "stats": stats,
            "n_d_odd_c1": len(d_c1),
            "n_d_odd_c2": len(d_c2),
            "n_std_classes_c1": n_cls_c1,
            "n_std_classes_c2": n_cls_c2,
            "ded_1d_floor_S": str(mb.floor_S_frac(ded_1d)),
            "ded_1d_rho_floor_S": str(mb.floor_S_frac(ded_1d_rho)),
            "n_vq_ge_2": n_vq_ge_2,
            "vq_breakdown": by_vq_out,
            "head_vq_excess_diagnostic": {
                "diag_vq_exc_2d_mb_hi_S": str(sxs["head_diag_vq_exc_2d_mb_hi_S"]),
                "diag_vq_exc_2d_dp1_hi_S": str(sxs["head_diag_vq_exc_2d_dp1_hi_S"]),
                "off_vq_exc_2d_mb_hi_S": str(sxs["head_off_vq_exc_2d_mb_hi_S"]),
                "off_vq_exc_2d_dp1_hi_S": str(sxs["head_off_vq_exc_2d_dp1_hi_S"]),
                "e2_diag_excess_2d_mb_hi_dec12": dec_str(e2_head_diag_exc_2d_mb, 12),
                "C2_e2_diag_excess_2d_mb_hi_dec12": dec_str(C2 * e2_head_diag_exc_2d_mb, 12),
                "e2_diag_excess_2d_dp1_hi_dec12": dec_str(e2_head_diag_exc_2d_dp1, 12),
                "C2_e2_diag_excess_2d_dp1_hi_dec12": dec_str(C2 * e2_head_diag_exc_2d_dp1, 12),
                "e2_off_excess_2d_dp1_hi_dec12": dec_str(e2_head_off_exc_2d_dp1, 12),
                "C2_e2_off_excess_2d_dp1_hi_dec12": dec_str(C2 * e2_head_off_exc_2d_dp1, 12),
                "e2_diag_excess_1d_mb_dec12": dec_str(e2_head_diag_exc_1d_mb, 12),
            },
            "m2_decomposition": {
                "modelb_qw_rho_hi_S": str(mb_qw_rho_hi_S),
                "corr_c1_lo_S": str(corr_c1_lo),
                "corr_c2_lo_S": str(corr_c2_lo),
                "corr_pg_raw_lo_S": str(corr_pg_raw_lo),
                "cross_c1c2_hi_S": str(cross_c1c2_hi_S),
                "corr_pg_lo_S": str(corr_pg_lo_S),
                "d2p_gain_over_5M_S": str(corr_pg_lo_S - w21_corr_pg_lo_S),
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
                "tail_rem_S": str(tail_rem_S),
                "tail_rem_dec12": dec_S(tail_rem_S, 12),
                "n_off_pairs_dp1_aff_wins": sxs["n_off_pairs_dp1_aff_wins"],
                "n_off_pairs_dp1_rho_wins": sxs["n_off_pairs_dp1_rho_wins"],
                "n_off_pairs_dir_imp": sxs["n_off_pairs_dir_imp"],
            },
            "bounds_vs_W24A04_ModelB": bounds,
        }

    res_5m = run_cutoff(CUTOFF_BASELINE, verify_w21=True)
    res_30m = run_cutoff(CUTOFF_EXTEND, verify_w21=False)

    total_ms = int((perf_counter() - t_start) * 1000)

    b30_ind = res_30m["bounds_vs_W24A04_ModelB"]["dp1_all_sxs_exact_full_diag_sub_I_p"]
    b30_mhead = res_30m["bounds_vs_W24A04_ModelB"]["dp1_all_sxs_exact_full_diag_sub_multiset_head_diag_plus_off_dp1"]
    b30_m2d = res_30m["bounds_vs_W24A04_ModelB"]["dp1_all_sxs_exact_full_diag_sub_multiset_wholetail_2d_plus_off_dp1"]
    b30_m1d = res_30m["bounds_vs_W24A04_ModelB"]["dp1_all_sxs_exact_full_diag_sub_multiset_wholetail_1d_plus_off_dp1"]

    pass_ind = b30_ind["beats_W24A04_ModelB"]
    pass_mhead = b30_mhead["beats_W24A04_ModelB"]
    pass_m2d = b30_m2d["beats_W24A04_ModelB"]
    pass_m1d = b30_m1d["beats_W24A04_ModelB"]
    pass_all = pass_ind and pass_mhead and pass_m2d and pass_m1d

    payload = {
        "wave": "26A-01",
        "title": "Model B-Native 30M Weighted C_2 * E[e_2] for q = 41 (Joint D_{5,7}=20/17)",
        "arithmetic": "Exact int / fractions.Fraction only (0 floats, 0 bare asserts, verified under python3 -O)",
        "total_runtime_ms": total_ms,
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
            "cutoff_baseline": CUTOFF_BASELINE,
            "cutoff_extended": CUTOFF_EXTEND,
            "C2_exact": frac_str(C2),
            "C2_dec12": dec_str(C2, 12),
            "n_star": n2,
            "half_q2": frac_str(half_q2),
            "primality_test": "Deterministic Miller-Rabin bases (2,3,5,7,11,13,17,19,23,29,31,37), exact < 3.317e24",
            "unique_H_cached": len(alpha_cache),
        },
        "w24a04_modelb_q41_reference": {
            "source_json": W24A04_JSON,
            "old_stg_S": str(mb_q41_old_stg_S),
            "new_stg_S": str(mb_q41_stg_S),
            "new_stg_dec12": dec_S(mb_q41_stg_S, 12),
            "old_mode": w24_row41["old_mode"],
            "new_mode": w24_row41["new_mode"],
            "exact_ab_rho_status": {
                "mu_unif_hi_ceil_S": w24_row41["mu_unif_hi_ceil_S"],
                "m1_w_rho_ceil_S": w24_row41["m1_w_rho_ceil_S"],
                "ded_1d_rho_floor_S": w24_row41["ded_1d_rho_floor_S"],
                "mu_rho_hi_ceil_S": w24_row41["mu_rho_hi_ceil_S"],
                "mu_star_floor_S": w24_row41["mu_star_floor_S"],
                "saving_S": w24_row41["saving_S"],
                "note": "mu_rho_hi > mu_star so exact (A,B)-rho left q=41 clamped at BBMST_CLAMP_MU_GE_STAR (saving = 0).",
            },
            "w24a04_clean_modelb_total_S": str(w24a04_clean_total_S),
            "w24a04_clean_modelb_total_dec12": dec_S(w24a04_clean_total_S, 12),
            "breakeven_E_e2_dec12": dec_str(be_e2_mb, 12),
            "breakeven_M2_eff_S": str(be_m2_mb_S),
            "breakeven_M2_eff_dec12": dec_S(be_m2_mb_S, 12),
        },
        "modelb_wholetail_vq_excess": {
            "n_q_residues_mod_385": n_qres,
            "m1_no_q_rho_modelb_max_dec12": dec_str(m1_noq_rho_max, 12),
            "m1_no_q_rho_modelb_min_dec12": dec_str(m1_noq_rho_min, 12),
            "m1_no_q_unfiltered_modelb_dec12": dec_str(m1_noq_unfilt, 12),
            "geom_sum_2d_q_exact": frac_str(geom_2d_q),
            "geom_sum_1d_q_exact": frac_str(geom_1d_q),
            "wholetail_diag_excess_2d_E_e2_dec12": dec_str(e2_exc_2d_wholetail_hi, 12),
            "wholetail_diag_excess_2d_C2_e2_dec12": dec_str(C2 * e2_exc_2d_wholetail_hi, 12),
            "wholetail_diag_excess_1d_E_e2_dec12": dec_str(e2_exc_1d_wholetail_hi, 12),
            "wholetail_diag_excess_1d_C2_e2_dec12": dec_str(C2 * e2_exc_1d_wholetail_hi, 12),
        },
        "baseline_5M_modelb_verified": res_5m,
        "extended_30M_modelb": res_30m,
        "verdict": {
            "PASS_I_p_beats_W24A04_ModelB": pass_ind,
            "PASS_multiset_head_diag_plus_off_beats_W24A04_ModelB": pass_mhead,
            "PASS_multiset_wholetail_2d_plus_off_beats_W24A04_ModelB": pass_m2d,
            "PASS_multiset_wholetail_1d_plus_off_beats_W24A04_ModelB": pass_m1d,
            "overall_status": "PASS" if pass_all else "NO-GO",
            "best_30M_I_p_delta_S": b30_ind["delta_vs_W24A04_ModelB_S"],
            "best_30M_multiset_head_delta_S": b30_mhead["delta_vs_W24A04_ModelB_S"],
            "best_30M_multiset_2d_delta_S": b30_m2d["delta_vs_W24A04_ModelB_S"],
            "best_30M_multiset_1d_delta_S": b30_m1d["delta_vs_W24A04_ModelB_S"],
            "summary": (
                f"Model B-native q=41 at CUTOFF=30M (dp1_all_sxs_exact_full_diag_sub) vs W24A-04 Model B "
                f"{dec_S(mb_q41_stg_S, 12)} ({mb_q41_stg_S}): "
                f"I_p = {b30_ind['C2_e2_dec12']} (delta {b30_ind['delta_vs_W24A04_ModelB_S']}, {b30_ind['delta_vs_W24A04_ModelB_pct']}); "
                f"w_p (head diag+off dp1) = {b30_mhead['C2_e2_dec12']} (delta {b30_mhead['delta_vs_W24A04_ModelB_S']}, {b30_mhead['delta_vs_W24A04_ModelB_pct']}); "
                f"w_p (wholetail 2D+off dp1) = {b30_m2d['C2_e2_dec12']} (delta {b30_m2d['delta_vs_W24A04_ModelB_S']}, {b30_m2d['delta_vs_W24A04_ModelB_pct']}); "
                f"w_p (wholetail 1D+off dp1) = {b30_m1d['C2_e2_dec12']} (delta {b30_m1d['delta_vs_W24A04_ModelB_S']}, {b30_m1d['delta_vs_W24A04_ModelB_pct']}). "
                f"Verdict: {'PASS' if pass_all else 'NO-GO'}."
            ),
        },
    }

    out_dir = os.path.dirname(os.path.abspath(__file__))
    out_json = os.path.join(out_dir, "w26a01_q41_modelb_30m_results.json")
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
