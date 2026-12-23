#!/usr/bin/env python3
"""Wave 25A-03: Model B-native 30M weighted C_2 * E[e_2] for q=37.

Zero-float exact int / fractions.Fraction script runnable under `python3 -O` (0 bare asserts).
1. Extracts the exact Model B q=37 contribution from W24A-04 (and verifies parity with W21A-02).
2. Reproduces W21A-02 Model B q=37 at CUTOFF = 5,000,000 bit-for-bit.
3. Extends genuine B0b q=37 survivor & D2+ Case 1 / Case 2 enumeration from 5M to 30M
   using deterministic Miller-Rabin (exact for all n < 3.317e24, bases 2..37).
4. Computes rigorous Model B-native upper bounds under `dp1_all_sxs_exact_full_diag_sub` for:
   (A) Indicator weighting I_p in {0, 1}
   (B) Full multiset weighting w_p = v_q * I_p (absorbing exact v_q(v_q-1)/2 diagonal excess
       AND (v_q1 * v_q2 - 1) off-diagonal S x S excess across the entire e <= 30M head, plus
       reporting conservative D0/d diagonal excess and checking the e > 30M tail).
5. Compares directly against Model B's q=37 contribution from W24A-04 (29063279625389912410212)
   with zero cross-model double-counting, reporting exact integer deltas at S = 10^24.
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
W21A02_DIR = "/working_dir/c_f1747e554a7d588a/wave21_release_stage/W21A-02_modelb_heavy16"
RHO_JSON = "/working_dir/c_f1747e554a7d588a/wave18_council/rho_table.json"
W21A02_JSON = "/working_dir/c_f1747e554a7d588a/wave21_release_stage/W21A-02_modelb_heavy16/w21a02_modelb_heavy16_results.json"
W24A04_JSON = "/working_dir/c_e756a40856895973/w24a04_full_ledger_compatibility_results.json"

for _p in (W17_DIR, W15B03_DIR, W21A02_DIR):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import w17a01_heavy16_m385 as w17
import w15b03_heavy16 as h16
import w15b03_affine_intersections as aff
import w21a02_modelb_heavy16 as mb

# ---------- Pinned Schedule Constants (exact int / Fraction only) ----------
Q = 37
Q2 = Q * Q
DELTA = F(3, 20)
ETA = F(2257, 5184)
D0 = F(5184, 2257)
D0_NUM, D0_DEN = D0.numerator, D0.denominator
D_PRIOR = F(20, 17)
M_WHEEL = 385
DMAX = 5000
S_MAX = 16
T_MAX = 10
S = 10 ** 24
B = 10 ** 40

CUTOFF_BASELINE = 5_000_000
CUTOFF_EXTEND = 30_000_000

SMALL_PRIMES = tuple(h16.primes_upto(1000))
MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
MR_LIMIT = 3_317_044_064_679_887_385_961_981

cdiv = w17.cdiv


def need(cond, msg):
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
    need(n < MR_LIMIT, f"n={n} exceeds deterministic Miller-Rabin limit")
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


def C_t_lemma(q, delta, t):
    a = q * delta
    k = (a.numerator // a.denominator) + 1
    need(2 <= t <= k, f"t={t} out of range [2, {k}]")
    ta = t * a / (t - 1)
    n_star = max(k, ta.numerator // ta.denominator)
    c_val = (n_star - a) / (q * (1 - delta) * comb(n_star, t))
    return a, k, n_star, c_val


def frac_str(x):
    return f"{x.numerator}/{x.denominator}"


def frac_dec_str(x, places=6):
    x = F(x)
    neg = x < 0
    if neg:
        x = -x
    p10 = 10 ** places
    n = (2 * x.numerator * p10 + x.denominator) // (2 * x.denominator)
    q_part, r_part = divmod(n, p10)
    sign = "-" if neg and n != 0 else ""
    return f"{sign}{q_part}.{r_part:0{places}d}"


def pack_S(scaled_int, ref_S=None, places=6):
    d = {
        "exact_S": str(scaled_int),
        "dec": mb.fmt_dec_S(scaled_int, S, places),
    }
    if ref_S is not None:
        d["delta_S"] = str(scaled_int - ref_S)
        d["delta_dec"] = mb.fmt_dec_S(scaled_int - ref_S, S, places)
        d["vs_ref_pct"] = mb.fmt_pct_num(scaled_int - ref_S, ref_S, 4)
    return d


def pack_frac(fr, places=6):
    return {
        "exact": frac_str(fr),
        "ceil_S": str(mb.ceil_S_frac(fr)),
        "floor_S": str(mb.floor_S_frac(fr)),
        "dec": frac_dec_str(fr, places),
    }


def compute_head_modelb_mr(q, M, cutoff, d_max, rho_map):
    """Exact Model B Case 1 / Case 2 head enumeration using deterministic Miller-Rabin."""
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
        vq = v_p(u_odd, q)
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


def compute_sxs_modelb_dp1_exact(q, survivors, rho_map, alpha_cache, h2_cache, h3_cache):
    """Exact S=10^24 computation on ALL S x S pairs (diagonal + off-diagonal) under Model B weights.

    Model B baseline weight assigns ONE factor of D_PRIOR = 20/17 if 5 in (od1|od2) or 7 in (od1|od2),
    and ONE factor of 20/17 per odd prime r >= 11 in (od1|od2).
    D_prior = 1 exact tightening replaces D_PRIOR with 1 on S x S pairs:
      comb_dp1_hi = min(gen_dp1_hi, aff_dp1_hi) * rat_all   (clamped <= comb_mb_hi).
    Also tracks exact multiset off-diagonal S x S weighting w_pair = vq1 * vq2.
    """
    rho_int = {k: (v.numerator, v.denominator) for k, v in rho_map.items()}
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
        d = e // q
        d_odd_no_q = 1
        for r, rv in odd_dict.items():
            d_odd_no_q *= r ** rv
        vq_counts[vq] += 1
        dirs = {}
        for r, vr in odd_dict.items():
            dirs[r] = mb.get_direction_at_prime_power(p, e, r, vr)
        items.append((g2, g3, a, b, odd_dict, vq, d, d_odd_no_q, dirs))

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

    # Exact v_q(v_q - 1) diagonal excess on all v_q >= 2 survivors in head
    sum_ip_unif_by_vq = defaultdict(F)
    sum_ip_surv_D0_by_vq = defaultdict(F)
    sum_ip_surv_tight_by_vq = defaultdict(F)
    exc_unif_by_vq = defaultdict(F)
    exc_surv_D0_by_vq = defaultdict(F)
    exc_surv_tight_by_vq = defaultdict(F)

    for it in items:
        g2, g3, a, b, odd_dict, vq, d, d_odd_no_q, dirs = it
        if vq >= 2:
            mult_exc = vq * (vq - 1)
            p_unif = F(1, d)
            p_surv_d0 = D0 * p_unif
            rho_g = rho_map[(min(a, 4), min(b, 2))]
            den23 = (1 << a) * (3 ** b)
            odd_q_den = d_odd_no_q * (q ** (vq - 1))
            sz2, sz3, alpha_H = get_alpha_H(g2, g2, g3, g3)
            tail_den = (1 << (a - 4 if a > 4 else 0)) * (3 ** (b - 2 if b > 2 else 0))
            p_surv_rho = rho_g / (den23 * odd_q_den)
            p_surv_aff = (D0 * alpha_H * sz2 * sz3) / (256 * 81 * tail_den * odd_q_den)
            p_surv_tight = min(p_surv_d0, p_surv_rho, p_surv_aff)
            sum_ip_unif_by_vq[vq] += p_unif
            sum_ip_surv_D0_by_vq[vq] += p_surv_d0
            sum_ip_surv_tight_by_vq[vq] += p_surv_tight
            exc_unif_by_vq[vq] += mult_exc * p_unif
            exc_surv_D0_by_vq[vq] += mult_exc * p_surv_d0
            exc_surv_tight_by_vq[vq] += mult_exc * p_surv_tight

    tot_gen_all_lo = 0
    tot_comb_mb_all_save_lo = 0
    tot_comb_dp1_all_save_lo = 0

    tot_diag_gen_mb_lo = 0
    tot_diag_mb_aff_hi = 0
    tot_diag_dp1_aff_hi = 0
    tot_diag_dp1_rho_lo = 0
    tot_diag_dp1_unif_lo = 0

    tot_off_gen_mb_lo = 0
    tot_off_mb_hi = 0
    tot_off_dp1_hi = 0
    tot_off_dp1_gen_only_hi = 0
    tot_off_dp1_aff_only_hi = 0
    tot_off_mult_dp1_hi = 0
    tot_off_mult_excess_dp1_hi = 0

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
            an = alpha_H.numerator * D0_NUM
            ad = alpha_H.denominator * D0_DEN
            aff_base_den = ad * 20736  # 256 * 81

            same_grp = (idx1 == idx2)
            n1 = len(lst1)
            for ii in range(n1):
                it1 = lst1[ii]
                _, _, a1, b1, od1, vq1, _, _, d1 = it1
                j_start = ii if same_grp else 0
                j_end = n1 if same_grp else len(lst2)
                lst_other = lst1 if same_grp else lst2
                for jj in range(j_start, j_end):
                    it2 = lst_other[jj]
                    is_diag = same_grp and (ii == jj)
                    mult = 1 if is_diag else 2
                    _, _, a2, b2, od2, vq2, _, _, d2 = it2

                    A = a1 if a1 >= a2 else a2
                    B_exp = b1 if b1 >= b2 else b2
                    rn, rd = rho_int[(A if A < 4 else 4, B_exp if B_exp < 2 else 2)]
                    den23 = p2_pows[A] * p3_pows[B_exp]
                    tail_den = p2_pows[A - 4 if A > 4 else 0] * p3_pows[B_exp - 2 if B_exp > 2 else 0]
                    aff_den = aff_base_den * tail_den

                    # Exact odd weight denominator (without D_prior) and Model B D_prior power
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

                    n_mb_d = (1 if has_57 else 0) + n_ge11
                    if n_mb_d == 0:
                        mb_lo = mult * (S // den_odd)
                        mb_hi = mult * ((S + den_odd - 1) // den_odd)
                        dp1_lo = mb_lo
                        dp1_hi = mb_hi
                    else:
                        dp_num = 20 ** n_mb_d
                        dp_den = 17 ** n_mb_d
                        mb_num_S = mult * dp_num * S
                        mb_den = dp_den * den_odd
                        mb_lo = mb_num_S // mb_den
                        mb_hi = (mb_num_S + mb_den - 1) // mb_den
                        dp1_num_S = mult * S
                        dp1_lo = dp1_num_S // den_odd
                        dp1_hi = (dp1_num_S + den_odd - 1) // den_odd

                    # Model B baseline bounds
                    gen_mb_lo = (mb_lo * rn) // (rd * den23)
                    gen_mb_hi = (mb_hi * rn + rd * den23 - 1) // (rd * den23)
                    aff_mb_hi = (mb_hi * an * num_n + aff_den - 1) // aff_den
                    aff_used_mb_hi = aff_mb_hi if aff_mb_hi < gen_mb_lo else gen_mb_hi
                    if rat_num < rat_den:
                        comb_mb_hi = (aff_used_mb_hi * rat_num + rat_den - 1) // rat_den
                        if not is_diag:
                            n_off_pairs_dir_imp += mult
                    else:
                        comb_mb_hi = aff_mb_hi if aff_mb_hi < gen_mb_lo else gen_mb_hi

                    # Exact D_prior=1 bounds: min(rho_23 * P_unif_CRT, D0 * P_aff_CRT) * rat_all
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

                    if comb_dp1_hi > comb_mb_hi:
                        comb_dp1_hi = comb_mb_hi

                    tot_gen_all_lo += gen_mb_lo
                    if comb_mb_hi < gen_mb_lo:
                        tot_comb_mb_all_save_lo += (gen_mb_lo - comb_mb_hi)
                    if comb_dp1_hi < gen_mb_lo:
                        tot_comb_dp1_all_save_lo += (gen_mb_lo - comb_dp1_hi)

                    if is_diag:
                        tot_diag_gen_mb_lo += gen_mb_lo
                        tot_diag_mb_aff_hi += comb_mb_hi
                        tot_diag_dp1_aff_hi += comb_dp1_hi
                        tot_diag_dp1_rho_lo += gen_dp1_lo
                        tot_diag_dp1_unif_lo += dp1_lo // den23
                    else:
                        tot_off_gen_mb_lo += gen_mb_lo
                        tot_off_mb_hi += comb_mb_hi
                        tot_off_dp1_hi += comb_dp1_hi
                        tot_off_dp1_gen_only_hi += gen_dp1_dir_hi
                        tot_off_dp1_aff_only_hi += aff_dp1_dir_hi
                        wp = vq1 * vq2
                        tot_off_mult_dp1_hi += wp * comb_dp1_hi
                        if wp > 1:
                            tot_off_mult_excess_dp1_hi += (wp - 1) * comb_dp1_hi

    tot_exc_unif = sum(exc_unif_by_vq.values(), F(0))
    tot_exc_D0 = sum(exc_surv_D0_by_vq.values(), F(0))
    tot_exc_tight = sum(exc_surv_tight_by_vq.values(), F(0))

    return {
        "vq_counts": {str(k): v for k, v in sorted(vq_counts.items())},
        "gen_all_lo_S": tot_gen_all_lo,
        "comb_mb_all_save_lo_S": tot_comb_mb_all_save_lo,
        "comb_dp1_all_save_lo_S": tot_comb_dp1_all_save_lo,
        "diag_gen_mb_lo_S": tot_diag_gen_mb_lo,
        "diag_mb_aff_hi_S": tot_diag_mb_aff_hi,
        "diag_dp1_aff_hi_S": tot_diag_dp1_aff_hi,
        "diag_dp1_rho_lo_S": tot_diag_dp1_rho_lo,
        "diag_dp1_unif_lo_S": tot_diag_dp1_unif_lo,
        "off_gen_mb_lo_S": tot_off_gen_mb_lo,
        "off_mb_hi_S": tot_off_mb_hi,
        "off_dp1_hi_S": tot_off_dp1_hi,
        "off_dp1_gen_only_hi_S": tot_off_dp1_gen_only_hi,
        "off_dp1_aff_only_hi_S": tot_off_dp1_aff_only_hi,
        "off_mult_dp1_hi_S": tot_off_mult_dp1_hi,
        "off_mult_excess_dp1_hi_S": tot_off_mult_excess_dp1_hi,
        "n_off_pairs_dp1_aff_wins": n_off_pairs_dp1_aff_wins,
        "n_off_pairs_dp1_rho_wins": n_off_pairs_dp1_rho_wins,
        "n_off_pairs_dir_imp": n_off_pairs_dir_imp,
        "vq_diag_excess": {
            "sum_ip_unif_by_vq": {str(k): pack_frac(v) for k, v in sorted(sum_ip_unif_by_vq.items())},
            "sum_ip_surv_D0_by_vq": {str(k): pack_frac(v) for k, v in sorted(sum_ip_surv_D0_by_vq.items())},
            "sum_ip_surv_tight_by_vq": {str(k): pack_frac(v) for k, v in sorted(sum_ip_surv_tight_by_vq.items())},
            "total_vq_vq_minus_1_unif": tot_exc_unif,
            "total_vq_vq_minus_1_D0": tot_exc_D0,
            "total_vq_vq_minus_1_tight": tot_exc_tight,
        },
    }


def main():
    t_start = perf_counter()
    print("=" * 104)
    print("WAVE 25A-03: MODEL B-NATIVE 30M WEIGHTED C_2 * E[e_2] FOR q=37 (0 floats, python3 -O)")
    print("=" * 104)

    # 1. Extract exact Model B q=37 contribution from W24A-04 & verify parity with W21A-02
    with open(W24A04_JSON, "r", encoding="utf-8") as fh:
        w24a04 = json.load(fh)
    w24_q37 = next(r for r in w24a04["audit_q11_97_exact_ab_rho"]["rows_q29_97"] if r["q"] == Q)
    mb_q37_ref_S = int(w24_q37["new_stg_S"])
    mb_q37_mode = w24_q37["new_mode"]

    with open(W21A02_JSON, "r", encoding="utf-8") as fh:
        w21a02 = json.load(fh)
    w21_q37 = next(r for r in w21a02["rows"] if r["q"] == Q)
    need(int(w21_q37["stg_modelb_scf_unif_ceil_S"]) == mb_q37_ref_S, "W24A-04 vs W21A-02 q=37 mismatch")

    qw_rho_hi_S = int(w21_q37["modelb_exact_ball_qw_rho_hi_S"])
    w21_corr_pg_lo_S = int(w21_q37["corr_pos_gcd_modelb_lo_S"])
    w21_comb_save_lo_S = int(w21_q37["comb_all_save_lo_S"])
    w21_m2_hi_S = int(w21_q37["q_d2p_d4all_hi_S"])
    need(qw_rho_hi_S - w21_corr_pg_lo_S - w21_comb_save_lo_S == w21_m2_hi_S, "W21A-02 M2 identity mismatch")

    _, _, n2_star, C2 = C_t_lemma(Q, DELTA, 2)
    need(C2 == F(109, 34595), f"Unexpected C2: {C2}")
    half_q2 = F(Q2, 2)

    print(f"W24A-04 Model B q=37 contribution : {mb.fmt_dec_S(mb_q37_ref_S, S, 6)} ({mb_q37_ref_S}) [{mb_q37_mode}]")
    print(f"W21A-02 modelb_qw_rho_hi_S        : {mb.fmt_dec_S(qw_rho_hi_S, S, 8)} ({qw_rho_hi_S})")
    print(f"W21A-02 corr_pos_gcd_modelb_lo_S  : {mb.fmt_dec_S(w21_corr_pg_lo_S, S, 8)} ({w21_corr_pg_lo_S})")
    print(f"W21A-02 q_d2p_d4all_hi_S          : {mb.fmt_dec_S(w21_m2_hi_S, S, 8)} ({w21_m2_hi_S})")
    print(f"C_2 = {frac_str(C2)} (n_2* = {n2_star}) | q^2/2 = {frac_str(half_q2)}")
    print("-" * 104, flush=True)

    # 2. Build exact B=10^40 Model B DFT basis & prefix vectors
    rho_map, lam_fn, _ = mb.verify_and_build_lambda(RHO_JSON)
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

    alpha_cache = {}
    h2_cache = {}
    h3_cache = {}

    def eval_bound(m2_eff_S, extra_e2_S=0):
        """Given M2_eff_S (scaled by S) and optional extra E[e_2] excess (scaled by S), return exact bounds."""
        e2_fr = half_q2 * F(m2_eff_S, S) + F(extra_e2_S, S)
        e2_ceil_S = mb.ceil_S_frac(e2_fr)
        chg_fr = C2 * e2_fr
        chg_ceil_S = mb.ceil_S_frac(chg_fr)
        delta_S = chg_ceil_S - mb_q37_ref_S
        return {
            "M2_eff": pack_S(m2_eff_S, None, 8),
            "extra_e2_S": str(extra_e2_S),
            "extra_e2_dec6": mb.fmt_dec_S(extra_e2_S, S, 6),
            "E_e2_upper": pack_S(e2_ceil_S, None, 6),
            "C2_E_e2_upper": pack_S(chg_ceil_S, mb_q37_ref_S, 6),
            "exact_delta_vs_W24A04_S": str(delta_S),
            "beats_W24A04_ModelB_q37": bool(chg_ceil_S < mb_q37_ref_S),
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

        corr_pg_raw_lo_S, corr_c1_lo_S, corr_c2_lo_S, n_cls_c1, n_cls_c2 = (
            mb.compute_pos_gcd_modelb_lo(
                Q, M_WHEEL, psi, prior_ps,
                d_c1, delta_c1, h_c1,
                d_c2, delta_c2, h_c2,
                pref_unpacked, lam_mat, S_MAX, T_MAX,
            )
        )
        cross_c1c2_hi_S = mb.compute_cross_c1c2_hi_S(bad_c1_by_um, bad_c2_by_um, rho_map)
        corr_pg_lo_S = corr_pg_raw_lo_S - cross_c1c2_hi_S
        need(corr_pg_lo_S >= 0, "corr_pg_lo_S < 0 after cross subtraction")
        t_d2 = perf_counter()
        print(
            f"  [D2+]  corr_pg_lo={mb.fmt_dec_S(corr_pg_lo_S, S, 8)} "
            f"(+{mb.fmt_dec_S(corr_pg_lo_S - w21_corr_pg_lo_S, S, 8)} vs W21 5M, "
            f"cross_c1c2_hi={mb.fmt_dec_S(cross_c1c2_hi_S, S, 8)}, {t_d2 - t_enum:.2f}s)",
            flush=True,
        )

        sxs = compute_sxs_modelb_dp1_exact(Q, survivors, rho_map, alpha_cache, h2_cache, h3_cache)
        t_sxs = perf_counter()
        print(
            f"  [SxS]  comb_mb_save_lo={mb.fmt_dec_S(sxs['comb_mb_all_save_lo_S'], S, 8)} | "
            f"comb_dp1_save_lo={mb.fmt_dec_S(sxs['comb_dp1_all_save_lo_S'], S, 8)} "
            f"({t_sxs - t_d2:.2f}s)",
            flush=True,
        )

        if verify_w21:
            need(stats["n_surv"] == int(w21_q37["stats"]["n_surv"]), "5M n_surv mismatch vs W21A-02")
            need(corr_pg_lo_S == w21_corr_pg_lo_S, f"5M corr_pg_lo mismatch: {corr_pg_lo_S} != {w21_corr_pg_lo_S}")
            need(sxs["comb_mb_all_save_lo_S"] == w21_comb_save_lo_S, "5M comb_mb_all_save_lo_S mismatch")
            print("  [VERIFY] EXACT BIT-FOR-BIT MATCH WITH W21A-02 MODEL B AT 5,000,000!", flush=True)

        q_pg_hi_S = qw_rho_hi_S - corr_pg_lo_S
        need(q_pg_hi_S >= 0, "q_pg_hi_S < 0")

        m2_mb_rule_S = q_pg_hi_S - sxs["comb_mb_all_save_lo_S"]
        m2_dp1_rule_S = q_pg_hi_S - sxs["comb_dp1_all_save_lo_S"]
        m2_exact_full_diag_sub_S = q_pg_hi_S - sxs["diag_gen_mb_lo_S"] - (sxs["off_gen_mb_lo_S"] - sxs["off_dp1_hi_S"])
        need(m2_exact_full_diag_sub_S >= 0, "m2_exact_full_diag_sub_S < 0")
        tail_rem_S = m2_exact_full_diag_sub_S - sxs["off_dp1_hi_S"]
        need(tail_rem_S >= 0, "tail_rem_S < 0")

        # Exact multiset excess terms on the entire e <= cutoff head
        exc_d = sxs["vq_diag_excess"]
        e2_diag_exc_unif_S = mb.ceil_S_frac(exc_d["total_vq_vq_minus_1_unif"] / 2)
        e2_diag_exc_D0_S = mb.ceil_S_frac(exc_d["total_vq_vq_minus_1_D0"] / 2)
        e2_diag_exc_tight_S = mb.ceil_S_frac(exc_d["total_vq_vq_minus_1_tight"] / 2)
        # Note: off_mult_excess_dp1_hi_S is on sum_{p1<p2} (vq1*vq2 - 1) * P(p1, p2) where off_dp1_hi_S
        # is in M_2 units (i.e. 2/q^2 * E[e_2]). So to convert to E[e_2] units, multiply by q^2/2!
        e2_off_mult_exc_S = mb.ceil_S_frac(half_q2 * F(sxs["off_mult_excess_dp1_hi_S"], S))
        e2_full_mult_exc_tight_S = e2_diag_exc_tight_S + e2_off_mult_exc_S
        e2_full_mult_exc_D0_S = e2_diag_exc_D0_S + e2_off_mult_exc_S

        bounds = {
            "Ip_mb_rule_no_diag": eval_bound(m2_mb_rule_S),
            "Ip_dp1_all_sxs_no_diag": eval_bound(m2_dp1_rule_S),
            "Ip_dp1_all_sxs_exact_full_diag_sub": eval_bound(m2_exact_full_diag_sub_S),
            "wp_diag_excess_only_tight": eval_bound(m2_exact_full_diag_sub_S, e2_diag_exc_tight_S),
            "wp_diag_excess_only_D0": eval_bound(m2_exact_full_diag_sub_S, e2_diag_exc_D0_S),
            "wp_full_head_multiset_tight": eval_bound(m2_exact_full_diag_sub_S, e2_full_mult_exc_tight_S),
            "wp_full_head_multiset_D0": eval_bound(m2_exact_full_diag_sub_S, e2_full_mult_exc_D0_S),
        }

        b_ip = bounds["Ip_dp1_all_sxs_exact_full_diag_sub"]
        b_wp_t = bounds["wp_full_head_multiset_tight"]
        b_wp_d = bounds["wp_full_head_multiset_D0"]
        print(
            f"  [M2]   mb_rule={mb.fmt_dec_S(m2_mb_rule_S, S, 8)} | "
            f"dp1_full_diag_sub={mb.fmt_dec_S(m2_exact_full_diag_sub_S, S, 8)} "
            f"(tail_rem={mb.fmt_dec_S(tail_rem_S, S, 8)})"
        )
        print(
            f"  [I_p]  C2*E[e2] <= {b_ip['C2_E_e2_upper']['dec']} "
            f"({b_ip['C2_E_e2_upper']['vs_ref_pct']} vs W24A-04 Model B, BEAT={b_ip['beats_W24A04_ModelB_q37']})"
        )
        print(
            f"  [w_pT] C2*E[e2] <= {b_wp_t['C2_E_e2_upper']['dec']} "
            f"({b_wp_t['C2_E_e2_upper']['vs_ref_pct']} vs W24A-04 Model B, BEAT={b_wp_t['beats_W24A04_ModelB_q37']})"
        )
        print(
            f"  [w_pD] C2*E[e2] <= {b_wp_d['C2_E_e2_upper']['dec']} "
            f"({b_wp_d['C2_E_e2_upper']['vs_ref_pct']} vs W24A-04 Model B, BEAT={b_wp_d['beats_W24A04_ModelB_q37']})",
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
            "vq_counts": sxs["vq_counts"],
            "m2_decomposition": {
                "qw_rho_hi": pack_S(qw_rho_hi_S, None, 8),
                "corr_pos_gcd_modelb_lo": pack_S(corr_pg_lo_S, None, 8),
                "corr_pos_gcd_c1_lo": pack_S(corr_c1_lo_S, None, 8),
                "corr_pos_gcd_c2_lo": pack_S(corr_c2_lo_S, None, 8),
                "cross_c1c2_hi": pack_S(cross_c1c2_hi_S, None, 8),
                "d2p_gain_over_w21_5M": pack_S(corr_pg_lo_S - w21_corr_pg_lo_S, None, 8),
                "q_pg_hi_pre_sxs": pack_S(q_pg_hi_S, None, 8),
                "comb_mb_all_save_lo": pack_S(sxs["comb_mb_all_save_lo_S"], None, 8),
                "comb_dp1_all_save_lo": pack_S(sxs["comb_dp1_all_save_lo_S"], None, 8),
                "diag_gen_mb_lo": pack_S(sxs["diag_gen_mb_lo_S"], None, 8),
                "diag_mb_aff_hi": pack_S(sxs["diag_mb_aff_hi_S"], None, 8),
                "diag_dp1_aff_hi": pack_S(sxs["diag_dp1_aff_hi_S"], None, 8),
                "diag_dp1_rho_lo": pack_S(sxs["diag_dp1_rho_lo_S"], None, 8),
                "diag_dp1_unif_lo": pack_S(sxs["diag_dp1_unif_lo_S"], None, 8),
                "off_gen_mb_lo": pack_S(sxs["off_gen_mb_lo_S"], None, 8),
                "off_mb_hi": pack_S(sxs["off_mb_hi_S"], None, 8),
                "off_dp1_hi": pack_S(sxs["off_dp1_hi_S"], None, 8),
                "off_dp1_gen_only_hi": pack_S(sxs["off_dp1_gen_only_hi_S"], None, 8),
                "off_dp1_aff_only_hi": pack_S(sxs["off_dp1_aff_only_hi_S"], None, 8),
                "off_mult_dp1_hi": pack_S(sxs["off_mult_dp1_hi_S"], None, 8),
                "off_mult_excess_dp1_hi": pack_S(sxs["off_mult_excess_dp1_hi_S"], None, 8),
                "tail_rem_e_gt_cutoff_plus_d2rem": pack_S(tail_rem_S, None, 8),
                "n_off_pairs_dp1_aff_wins": sxs["n_off_pairs_dp1_aff_wins"],
                "n_off_pairs_dp1_rho_wins": sxs["n_off_pairs_dp1_rho_wins"],
                "n_off_pairs_dir_imp": sxs["n_off_pairs_dir_imp"],
            },
            "vq_head_multiset_excess": {
                "sum_ip_unif_by_vq": exc_d["sum_ip_unif_by_vq"],
                "sum_ip_surv_D0_by_vq": exc_d["sum_ip_surv_D0_by_vq"],
                "sum_ip_surv_tight_by_vq": exc_d["sum_ip_surv_tight_by_vq"],
                "total_vq_vq_minus_1_unif": pack_frac(exc_d["total_vq_vq_minus_1_unif"]),
                "total_vq_vq_minus_1_D0": pack_frac(exc_d["total_vq_vq_minus_1_D0"]),
                "total_vq_vq_minus_1_tight": pack_frac(exc_d["total_vq_vq_minus_1_tight"]),
                "e2_half_diag_excess_unif": pack_S(e2_diag_exc_unif_S, None, 6),
                "e2_half_diag_excess_D0": pack_S(e2_diag_exc_D0_S, None, 6),
                "e2_half_diag_excess_tight": pack_S(e2_diag_exc_tight_S, None, 6),
                "e2_offdiag_sxs_multiset_excess": pack_S(e2_off_mult_exc_S, None, 6),
                "e2_full_head_multiset_excess_tight": pack_S(e2_full_mult_exc_tight_S, None, 6),
                "e2_full_head_multiset_excess_D0": pack_S(e2_full_mult_exc_D0_S, None, 6),
            },
            "bounds": bounds,
        }

    res_5m = run_cutoff(CUTOFF_BASELINE, verify_w21=True)
    res_30m = run_cutoff(CUTOFF_EXTEND, verify_w21=False)

    total_ms = int((perf_counter() - t_start) * 1000)
    b30_ip = res_30m["bounds"]["Ip_dp1_all_sxs_exact_full_diag_sub"]
    b30_wp_t = res_30m["bounds"]["wp_full_head_multiset_tight"]
    b30_wp_d = res_30m["bounds"]["wp_full_head_multiset_D0"]

    verdict_ip = "PASS" if b30_ip["beats_W24A04_ModelB_q37"] else "NO-GO"
    verdict_wp_t = "PASS" if b30_wp_t["beats_W24A04_ModelB_q37"] else "NO-GO"
    verdict_wp_d = "PASS" if b30_wp_d["beats_W24A04_ModelB_q37"] else "NO-GO"

    payload = {
        "wave": "25A-03",
        "title": "Model B-native 30M weighted C_2 * E[e_2] for q=37",
        "arithmetic": "Exact int / fractions.Fraction only (0 floats, python3 -O, 0 bare asserts)",
        "total_runtime_ms": total_ms,
        "scale_S": str(S),
        "parameters": {
            "q": Q,
            "q2": Q2,
            "delta": frac_str(DELTA),
            "eta": frac_str(ETA),
            "D0": frac_str(D0),
            "D_PRIOR_ModelB_joint_57": frac_str(D_PRIOR),
            "M_wheel": M_WHEEL,
            "dmax": DMAX,
            "S_MAX": S_MAX,
            "T_MAX": T_MAX,
            "C_2": pack_frac(C2, 12),
            "n2_star": n2_star,
            "half_q2": frac_str(half_q2),
            "cutoff_baseline": CUTOFF_BASELINE,
            "cutoff_extended": CUTOFF_EXTEND,
            "primality_test": "Deterministic Miller-Rabin bases (2,3,5,7,11,13,17,19,23,29,31,37), exact < 3.317e24",
            "unique_H_cached": len(alpha_cache),
        },
        "modelb_w24a04_reference": {
            "source_json": W24A04_JSON,
            "source_sha256": sha256_file(W24A04_JSON),
            "w21a02_json": W21A02_JSON,
            "w21a02_sha256": sha256_file(W21A02_JSON),
            "q37_mode": mb_q37_mode,
            "q37_contrib_S": str(mb_q37_ref_S),
            "q37_contrib_dec6": mb.fmt_dec_S(mb_q37_ref_S, S, 6),
            "q37_modelb_qw_rho_hi_S": str(qw_rho_hi_S),
            "q37_w21_corr_pos_gcd_modelb_lo_S": str(w21_corr_pg_lo_S),
            "q37_w21_q_d2p_d4all_hi_S": str(w21_m2_hi_S),
            "zero_cross_model_double_counting": True,
        },
        "baseline_5M_verified": res_5m,
        "extended_30M": res_30m,
        "verdict": {
            "Ip_dp1_all_sxs_exact_full_diag_sub": {
                "status": verdict_ip,
                "C2_E_e2_ceil_S": b30_ip["C2_E_e2_upper"]["exact_S"],
                "C2_E_e2_dec6": b30_ip["C2_E_e2_upper"]["dec"],
                "exact_delta_vs_W24A04_S": b30_ip["exact_delta_vs_W24A04_S"],
                "delta_dec6": b30_ip["C2_E_e2_upper"]["delta_dec"],
                "vs_W24A04_pct": b30_ip["C2_E_e2_upper"]["vs_ref_pct"],
            },
            "wp_full_head_multiset_tight": {
                "status": verdict_wp_t,
                "C2_E_e2_ceil_S": b30_wp_t["C2_E_e2_upper"]["exact_S"],
                "C2_E_e2_dec6": b30_wp_t["C2_E_e2_upper"]["dec"],
                "exact_delta_vs_W24A04_S": b30_wp_t["exact_delta_vs_W24A04_S"],
                "delta_dec6": b30_wp_t["C2_E_e2_upper"]["delta_dec"],
                "vs_W24A04_pct": b30_wp_t["C2_E_e2_upper"]["vs_ref_pct"],
            },
            "wp_full_head_multiset_D0": {
                "status": verdict_wp_d,
                "C2_E_e2_ceil_S": b30_wp_d["C2_E_e2_upper"]["exact_S"],
                "C2_E_e2_dec6": b30_wp_d["C2_E_e2_upper"]["dec"],
                "exact_delta_vs_W24A04_S": b30_wp_d["exact_delta_vs_W24A04_S"],
                "delta_dec6": b30_wp_d["C2_E_e2_upper"]["delta_dec"],
                "vs_W24A04_pct": b30_wp_d["C2_E_e2_upper"]["vs_ref_pct"],
            },
            "caveat_tail_multiset": (
                "All v_q(v_q-1)/2 diagonal excess and (v_q1*v_q2-1) off-diagonal S x S excess are absorbed "
                "explicitly across the entire e <= 30,000,000 head. The remaining e > 30,000,000 tail residual "
                "uses Model B's q-weighted M_2 envelope (where q^2 / q^(2*vq) weights I_p on e > 30M); "
                "full certified substitution into the global Model B ledger for w_p requires re-weighting the "
                "e > 30M tail envelope for v_q >= 2."
            ),
        },
    }

    out_dir = os.path.dirname(os.path.abspath(__file__))
    out_json = os.path.join(out_dir, "w25a03_q37_modelb_30m_results.json")
    with open(out_json, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)

    print("\n" + "=" * 104)
    print(f"FINAL VERDICT (total runtime: {total_ms} ms)")
    print(f"  W24A-04 Model B q=37 : {mb.fmt_dec_S(mb_q37_ref_S, S, 6)} ({mb_q37_ref_S})")
    print(f"  30M I_p  (full diag) : {b30_ip['C2_E_e2_upper']['dec']} | delta={b30_ip['exact_delta_vs_W24A04_S']} ({b30_ip['C2_E_e2_upper']['vs_ref_pct']}) -> {verdict_ip}")
    print(f"  30M w_p  (tight exc) : {b30_wp_t['C2_E_e2_upper']['dec']} | delta={b30_wp_t['exact_delta_vs_W24A04_S']} ({b30_wp_t['C2_E_e2_upper']['vs_ref_pct']}) -> {verdict_wp_t}")
    print(f"  30M w_p  (D0/d exc)  : {b30_wp_d['C2_E_e2_upper']['dec']} | delta={b30_wp_d['exact_delta_vs_W24A04_S']} ({b30_wp_d['C2_E_e2_upper']['vs_ref_pct']}) -> {verdict_wp_d}")
    print(f"Saved: {out_json}")


if __name__ == "__main__":
    main()
