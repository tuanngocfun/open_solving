#!/usr/bin/env python3
"""Wave 26B-03: Model B-native 30M weighted C_2 * E[e_2] for q = 73, 79.

Joint D_{5,7} = 20/17. Zero-float exact int / fractions.Fraction script
runnable under `python3 -O` (0 bare asserts).

For each q in [73, 79]:
1. Loads exact Model B baseline from W24A-04 (clean Model B after exact (A,B)-rho M_1)
   and W21A-02 (Model B DFT qw_rho_hi, Case 1/Case 2 D2+, D4+ baseline).
2. Reproduces W21A-02 Model B BIT-FOR-BIT at CUTOFF = 5,000,000 using deterministic
   Miller-Rabin (exact < 3.317 * 10^24, bases 2..37).
3. Extends Model B-native cutoff to 30,000,000 with:
   - Model B exact Case 1 / Case 2 D2+ positive-gcd subtraction
   - Model B exact inclusion-exclusion cross_c1c2_hi_S added back (ZERO double-counting!)
   - Full S x S D_prior = 1 affine + D4+ direction-collision tightening
   - Exact Model B full diagonal subtraction (diag_gen_mb_lo)
4. Computes BOTH:
   - Indicator I_p weighting (dp1_all_sxs_exact_full_diag_sub)
   - Multiset w_p = v_q * I_p weighting (absorbing v_q(v_q-1) diag excess
     AND (v_q1 * v_q2 - 1) off-diag excess on e <= 30M, plus diag-only comparison).
5. Verifies exact integer delta vs W24A-04 Model B at S = 10^24.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import gcd
from pathlib import Path
from time import perf_counter
import hashlib
import json
import sys

W17_DIR = "/working_dir/c_f1747e554a7d588a/wave17_pkg/03_cardinality_free_wave17"
W15B03_DIR = "/working_dir/c_57752a0240576781/master/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine"
W21A02_DIR = "/working_dir/c_f1747e554a7d588a/wave21_release_stage/W21A-02_modelb_heavy16"
W22B02_DIR = "/working_dir/c_28d18e75fed0cd96"
RHO_JSON = "/working_dir/c_f1747e554a7d588a/wave18_council/rho_table.json"
W21A02_JSON = "/working_dir/c_f1747e554a7d588a/wave21_release_stage/W21A-02_modelb_heavy16/w21a02_modelb_heavy16_results.json"
W24A04_JSON = "/working_dir/c_e756a40856895973/w24a04_full_ledger_compatibility_results.json"

for _p in (W17_DIR, W15B03_DIR, W21A02_DIR, W22B02_DIR):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import w17a01_heavy16_m385 as w17
import w15b03_heavy16 as h16
import w15b03_affine_intersections as aff
import w21a02_modelb_heavy16 as w21
import w22b02_q31_weighted_pilot as w22

# ---------- Pinned Schedule Constants (exact int / Fraction only) ----------
QS = [73, 79]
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
MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
MR_LIMIT = 3_317_044_064_679_887_385_961_981

cdiv = w17.cdiv


def require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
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


def frac_dec_str(x, places=12):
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


def fmt_dec_S(scaled_int, scale=S, places=12):
    return w21.fmt_dec_S(scaled_int, scale, places)


def pack_frac(x, ref=None, places=12):
    d = {"exact": frac_str(x), "dec": frac_dec_str(x, places)}
    if ref is not None:
        d["vs_ref_pct"] = fmt_pct_diff(x, ref, 4)
    return d


def pack_S(scaled_int, ref_S=None, places=12):
    d = {"exact_S": str(scaled_int), "dec": fmt_dec_S(scaled_int, S, places)}
    if ref_S is not None:
        d["vs_ref_pct"] = w21.fmt_pct_num(scaled_int - ref_S, ref_S, 4)
    return d


def compute_head_modelb_mr(q, M, cutoff, d_max, rho_map):
    """Exact Model B Case 1/Case 2 head enumeration using deterministic MR."""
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
        dlist = w21.odd_divisor_weights_modelb(fac, d_max, is_case2=has_57)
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
    """Exact S=10^24 Model B computation on ALL S x S pairs (diagonal + off-diagonal).

    Also tracks exact multiset w_p = v_q * I_p off-diagonal excess:
      sum_{p1 != p2} (vq1 * vq2 - 1) * comb_dp1_hi
    and diagonal excess under dp1_aff_hi (plus mb_lo reference).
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
        dirs = {r: w21.get_direction_at_prime_power(p, e, r, vr) for r, vr in odd_dict.items()}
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

    tot_off_wp_excess_dp1_hi = 0
    tot_off_wp_excess_mb_hi = 0
    tot_diag_wp_excess_dp1_aff_hi = 0
    tot_diag_wp_excess_mb_hi = 0
    n_off_pairs_wp_excess = 0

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
            aff_base_den = ad * 20736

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

                    n_mb_d = n_ge11 + (1 if has_57 else 0)
                    if n_mb_d == 0:
                        mb_lo = mult * (S // den_odd)
                        mb_hi = mult * ((S + den_odd - 1) // den_odd)
                        dp1_lo = mb_lo
                        dp1_hi = mb_hi
                    else:
                        mb_num_S = mult * (20 ** n_mb_d) * S
                        mb_den = (17 ** n_mb_d) * den_odd
                        mb_lo = mb_num_S // mb_den
                        mb_hi = (mb_num_S + mb_den - 1) // mb_den
                        dp1_num_S = mult * S
                        dp1_lo = dp1_num_S // den_odd
                        dp1_hi = (dp1_num_S + den_odd - 1) // den_odd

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
                        if vq1 >= 2:
                            exc_mult = vq1 * (vq1 - 1)
                            tot_diag_wp_excess_dp1_aff_hi += exc_mult * comb_dp1_hi
                            tot_diag_wp_excess_mb_hi += exc_mult * gen_mb_hi
                    else:
                        tot_off_gen_mb_lo += gen_mb_lo
                        tot_off_mb_hi += comb_mb_hi
                        tot_off_dp1_hi += comb_dp1_hi
                        if comb_dp1_hi < comb_mb_hi:
                            tot_off_dp1_save_over_mb_lo += (comb_mb_hi - comb_dp1_hi)
                        wp_mult = vq1 * vq2
                        if wp_mult > 1:
                            n_off_pairs_wp_excess += mult
                            tot_off_wp_excess_dp1_hi += (wp_mult - 1) * comb_dp1_hi
                            tot_off_wp_excess_mb_hi += (wp_mult - 1) * comb_mb_hi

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
        "off_wp_excess_dp1_hi_S": tot_off_wp_excess_dp1_hi,
        "off_wp_excess_mb_hi_S": tot_off_wp_excess_mb_hi,
        "diag_wp_excess_dp1_aff_hi_S": tot_diag_wp_excess_dp1_aff_hi,
        "diag_wp_excess_mb_hi_S": tot_diag_wp_excess_mb_hi,
        "n_off_pairs_wp_excess": n_off_pairs_wp_excess,
        "n_off_pairs_dp1_aff_wins": n_off_pairs_dp1_aff_wins,
        "n_off_pairs_dp1_rho_wins": n_off_pairs_dp1_rho_wins,
        "n_off_pairs_dir_imp": n_off_pairs_dir_imp,
    }


def compute_vq_excess_modelb(q, survivors, rho_map):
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
    return {
        "n_surv": n_surv,
        "vq_counts": {str(k): v for k, v in sorted(vq_counts.items())},
        "n_vq_ge_2": sum(v for k, v in vq_counts.items() if k >= 2),
        "frac_vq_ge_2": pack_frac(F(sum(v for k, v in vq_counts.items() if k >= 2), n_surv), places=6),
        "diag_excess_unif": pack_frac(exc_unif, places=10),
        "diag_excess_rho": pack_frac(exc_rho, places=10),
        "diag_excess_mb": pack_frac(exc_mb, places=10),
    }


def run_for_q(q, rho_map, lam_mat, psi, pref_unpacked, w21_j, w24a04_j, alpha_cache, h2_cache, h3_cache):
    t_q = perf_counter()
    print("=" * 100)
    print(f"WAVE 26B-03: q = {q} (Model B-native 30M, joint D_{{5,7}}=20/17)")
    print("=" * 100, flush=True)

    w21_q = next(r for r in w21_j["rows"] if r["q"] == q)
    w24a04_q = next(r for r in w24a04_j["audit_q11_97_exact_ab_rho"]["rows_q29_97"] if r["q"] == q)

    qw_mb_hi_S = int(w21_q["modelb_exact_ball_qw_rho_hi_S"])
    w21_corr_pg_lo_S = int(w21_q["corr_pos_gcd_modelb_lo_S"])
    w21_comb_save_lo_S = int(w21_q["comb_all_save_lo_S"])
    w21_m2_hi_S = int(w21_q["q_d2p_d4all_hi_S"])
    require(qw_mb_hi_S - w21_corr_pg_lo_S - w21_comb_save_lo_S == w21_m2_hi_S, f"q={q} W21A-02 M2 identity mismatch")

    w21_stg_S = int(w21_q["stg_modelb_scf_unif_ceil_S"])
    w24a04_stg_S = int(w24a04_q["new_stg_S"])
    require(int(w24a04_q["old_stg_S"]) == w21_stg_S, f"q={q} W24A-04 old_stg_S != W21A-02")

    lem_c2 = w22.factorial_lemma_params(q, DELTA, 2)["C_t"]
    half_q2 = F(q * q, 2)
    prior_ps = [r for r in h16.primes_upto(q - 1) if r < q]

    print(f"  W21A-02 Model B q={q}: {fmt_dec_S(w21_stg_S)} (S={w21_stg_S}, mode={w21_q['mode_unif']})")
    print(f"  W24A-04 Model B q={q}: {fmt_dec_S(w24a04_stg_S)} (S={w24a04_stg_S}, mode={w24a04_q['new_mode']})")
    print(f"  Model B qw_rho_hi:     {fmt_dec_S(qw_mb_hi_S, S, 8)}")
    print(f"  C_2 = {frac_str(lem_c2)} | half_q2 = {frac_str(half_q2)}\n", flush=True)

    def eval_bound(m2_eff_S):
        m2_fr = F(m2_eff_S, S)
        e2_fr = half_q2 * m2_fr
        chg_fr = lem_c2 * e2_fr
        chg_ceil_S = w21.ceil_S_frac(chg_fr)
        diff_vs_w24a04_S = chg_ceil_S - w24a04_stg_S
        diff_vs_w21_S = chg_ceil_S - w21_stg_S
        return {
            "M2_eff": pack_S(m2_eff_S, None, 8),
            "E_e2_upper": pack_frac(e2_fr, None, 6),
            "C2_times_E_e2_upper": pack_frac(chg_fr, F(w24a04_stg_S, S), 12),
            "C2_times_E_e2_ceil_S": str(chg_ceil_S),
            "C2_times_E_e2_ceil_dec12": fmt_dec_S(chg_ceil_S, S, 12),
            "delta_vs_W24A04_S": str(diff_vs_w24a04_S),
            "delta_vs_W24A04_dec12": fmt_dec_S(diff_vs_w24a04_S, S, 12),
            "delta_vs_W24A04_pct": w21.fmt_pct_num(diff_vs_w24a04_S, w24a04_stg_S, 4),
            "delta_vs_W21A02_S": str(diff_vs_w21_S),
            "delta_vs_W21A02_pct": w21.fmt_pct_num(diff_vs_w21_S, w21_stg_S, 4),
            "beats_W24A04_ModelB": bool(chg_ceil_S < w24a04_stg_S),
            "beats_W21A02_ModelB": bool(chg_ceil_S < w21_stg_S),
        }

    def run_cutoff(cutoff, verify_w21=False):
        t0 = perf_counter()
        print(f"  --- q={q} Model B CUTOFF = {cutoff:,d} (DMAX={DMAX}, M={M_WHEEL}) ---", flush=True)
        (
            delta_c1, h_c1, d_c1,
            delta_c2, h_c2, d_c2,
            bad_c1_by_um, bad_c2_by_um,
            ded_1d, ded_1d_rho, survivors, stats,
        ) = compute_head_modelb_mr(q, M_WHEEL, cutoff, DMAX, rho_map)
        t_enum = perf_counter()
        print(
            f"    [Enum] n_gen={stats['n_gen']:,d}, n_adm={stats['n_adm']:,d}, "
            f"n_bad={stats['n_bad']:,d} (c1={stats['n_bad_c1_coprime35']:,d}, c2={stats['n_bad_c2_div5or7']:,d}), "
            f"n_surv={stats['n_surv']:,d} ({t_enum - t0:.2f}s)",
            flush=True,
        )

        corr_pg_raw_lo, corr_c1_lo, corr_c2_lo, n_cls_c1, n_cls_c2 = w21.compute_pos_gcd_modelb_lo(
            q, M_WHEEL, psi, prior_ps, d_c1, delta_c1, h_c1, d_c2, delta_c2, h_c2,
            pref_unpacked, lam_mat, S_MAX, T_MAX,
        )
        cross_c1c2_hi_S = w21.compute_cross_c1c2_hi_S(bad_c1_by_um, bad_c2_by_um, rho_map)
        corr_pg_lo_S = corr_pg_raw_lo - cross_c1c2_hi_S
        require(corr_pg_lo_S >= 0, f"q={q} corr_pg_lo_S < 0")
        t_d2 = perf_counter()
        print(
            f"    [D2+]  c1={fmt_dec_S(corr_c1_lo, S, 8)}, c2={fmt_dec_S(corr_c2_lo, S, 8)}, "
            f"cross={fmt_dec_S(cross_c1c2_hi_S, S, 8)} => corr_pg_lo={fmt_dec_S(corr_pg_lo_S, S, 8)} "
            f"(+{fmt_dec_S(corr_pg_lo_S - w21_corr_pg_lo_S, S, 8)} vs W21 5M, {t_d2 - t_enum:.2f}s)",
            flush=True,
        )

        sxs = compute_sxs_modelb_dp1_exact(q, survivors, rho_map, alpha_cache, h2_cache, h3_cache)
        t_sxs = perf_counter()
        print(
            f"    [SxS]  comb_mb_save_lo={fmt_dec_S(sxs['comb_mb_all_save_lo_S'], S, 8)} | "
            f"comb_dp1_save_lo={fmt_dec_S(sxs['comb_dp1_all_save_lo_S'], S, 8)} "
            f"({t_sxs - t_d2:.2f}s)",
            flush=True,
        )

        if verify_w21:
            require(stats["n_surv"] == int(w21_q["stats"]["n_surv"]), f"q={q} 5M n_surv mismatch vs W21A-02")
            require(corr_c1_lo == int(w21_q["corr_pos_gcd_c1_lo_S"]), f"q={q} 5M corr_c1_lo mismatch")
            require(corr_c2_lo == int(w21_q["corr_pos_gcd_c2_lo_S"]), f"q={q} 5M corr_c2_lo mismatch")
            require(cross_c1c2_hi_S == int(w21_q["cross_c1c2_hi_S"]), f"q={q} 5M cross_c1c2_hi_S mismatch")
            require(corr_pg_lo_S == w21_corr_pg_lo_S, f"q={q} 5M corr_pg_lo_S mismatch")
            require(sxs["comb_mb_all_save_lo_S"] == w21_comb_save_lo_S, f"q={q} 5M comb_mb_all_save_lo_S mismatch")
            require(sxs["gen_all_lo_S"] == sxs["diag_gen_mb_lo_S"] + sxs["off_gen_mb_lo_S"], f"q={q} gen split mismatch")
            require(sxs["gen_all_lo_S"] == int(w21_q["gen_head_lo_S"]), f"q={q} 5M gen_head_lo_S mismatch")
            print(f"    [VERIFY] EXACT BIT-FOR-BIT MATCH WITH W21A-02 MODEL B AT 5,000,000 FOR q={q}!", flush=True)

        q_pg_hi_S = qw_mb_hi_S - corr_pg_lo_S
        require(q_pg_hi_S >= 0, f"q={q} q_pg_hi_S < 0")

        m2_mb_rule_S = q_pg_hi_S - sxs["comb_mb_all_save_lo_S"]
        m2_dp1_rule_S = q_pg_hi_S - sxs["comb_dp1_all_save_lo_S"]
        require(0 <= m2_dp1_rule_S <= m2_mb_rule_S, f"q={q} M2 monotonicity violation")

        # Exact Model B full diagonal subtraction (ZERO double-counting)
        m2_exact_full_diag_sub_S = q_pg_hi_S - sxs["diag_gen_mb_lo_S"] - (sxs["off_gen_mb_lo_S"] - sxs["off_dp1_hi_S"])
        require(m2_exact_full_diag_sub_S >= 0, f"q={q} m2_exact_full_diag_sub_S < 0")

        m2_mb_minus_diag_aff_S = m2_mb_rule_S - sxs["diag_mb_aff_hi_S"]
        m2_dp1_minus_diag_unif_S = m2_dp1_rule_S - sxs["diag_dp1_unif_lo_S"]
        m2_dp1_minus_diag_rho_S = m2_dp1_rule_S - sxs["diag_dp1_rho_lo_S"]

        tail_rem_S = m2_exact_full_diag_sub_S - sxs["off_dp1_hi_S"]
        require(tail_rem_S >= 0, f"q={q} tail_rem_S < 0")

        vq_info = compute_vq_excess_modelb(q, survivors, rho_map)

        # w_p = v_q * I_p multiset weighting (on e <= cutoff):
        # 1) diag-only excess (matches w25a02 convention)
        exc_diag_mb_fr = F(vq_info["diag_excess_mb"]["exact"])
        exc_diag_mb_ceil_S = w21.ceil_S_frac(exc_diag_mb_fr)
        m2_wp_diag_only_S = m2_exact_full_diag_sub_S + exc_diag_mb_ceil_S

        # 2) diag (v_q(v_q-1) * P_mb) + off-diag ((v_q1*v_q2 - 1) * comb_dp1_hi) excess on e <= cutoff
        exc_off_dp1_S = sxs["off_wp_excess_dp1_hi_S"]
        exc_total_mb_diag_plus_off_dp1_S = exc_diag_mb_ceil_S + exc_off_dp1_S
        m2_wp_diag_plus_off_S = m2_exact_full_diag_sub_S + exc_total_mb_diag_plus_off_dp1_S

        # 3) tightened diag (v_q(v_q-1) * comb_dp1_hi) + off-diag ((v_q1*v_q2 - 1) * comb_dp1_hi)
        exc_diag_dp1_aff_S = sxs["diag_wp_excess_dp1_aff_hi_S"]
        m2_wp_dp1_diag_plus_off_S = m2_exact_full_diag_sub_S + exc_diag_dp1_aff_S + exc_off_dp1_S

        bounds = {
            "Ip_mb_rule_no_diag": eval_bound(m2_mb_rule_S),
            "Ip_dp1_all_sxs_no_diag": eval_bound(m2_dp1_rule_S),
            "Ip_mb_rule_minus_diag_aff": eval_bound(m2_mb_minus_diag_aff_S),
            "Ip_dp1_all_sxs_minus_diag_unif": eval_bound(m2_dp1_minus_diag_unif_S),
            "Ip_dp1_all_sxs_minus_diag_rho": eval_bound(m2_dp1_minus_diag_rho_S),
            "Ip_dp1_all_sxs_exact_full_diag_sub": eval_bound(m2_exact_full_diag_sub_S),
            "wp_diag_only_mb_exact_full_diag_sub": eval_bound(m2_wp_diag_only_S),
            "wp_multiset_mb_diag_plus_off_dp1_exact_full_diag_sub": eval_bound(m2_wp_diag_plus_off_S),
            "wp_multiset_dp1_diag_plus_off_exact_full_diag_sub": eval_bound(m2_wp_dp1_diag_plus_off_S),
        }

        b_best = bounds["Ip_dp1_all_sxs_exact_full_diag_sub"]
        b_wp = bounds["wp_multiset_mb_diag_plus_off_dp1_exact_full_diag_sub"]
        b_wp_dp1 = bounds["wp_multiset_dp1_diag_plus_off_exact_full_diag_sub"]
        print(
            f"    [M2]   mb_rule={fmt_dec_S(m2_mb_rule_S, S, 8)} | dp1_all={fmt_dec_S(m2_dp1_rule_S, S, 8)} | "
            f"dp1_full_diag_sub={fmt_dec_S(m2_exact_full_diag_sub_S, S, 8)} (tail={fmt_dec_S(tail_rem_S, S, 8)})"
        )
        print(
            f"    [BEST] I_p C2*E[e2] <= {b_best['C2_times_E_e2_ceil_dec12']} "
            f"(vs W24A-04 q={q}: {b_best['delta_vs_W24A04_dec12']} / {b_best['delta_vs_W24A04_pct']})"
        )
        print(
            f"    [MULT] w_p(mb_diag+off_dp1) <= {b_wp['C2_times_E_e2_ceil_dec12']} "
            f"(vs W24A-04: {b_wp['delta_vs_W24A04_dec12']} / {b_wp['delta_vs_W24A04_pct']})"
        )
        print(
            f"    [MULT] w_p(dp1_diag+off_dp1) <= {b_wp_dp1['C2_times_E_e2_ceil_dec12']} "
            f"(diag_exc_mb={vq_info['diag_excess_mb']['dec']}, diag_exc_dp1={fmt_dec_S(exc_diag_dp1_aff_S, S, 10)}, "
            f"off_exc_dp1={fmt_dec_S(exc_off_dp1_S, S, 10)}, n_off_exc={sxs['n_off_pairs_wp_excess']})\n",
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
            "ded_1d_floor": pack_S(w21.floor_S_frac(ded_1d), None, 8),
            "ded_1d_rho_floor": pack_S(w21.floor_S_frac(ded_1d_rho), None, 8),
            "vq_analysis": {
                **vq_info,
                "diag_wp_excess_mb_ceil_S": str(exc_diag_mb_ceil_S),
                "diag_wp_excess_dp1_aff_hi": pack_S(exc_diag_dp1_aff_S, None, 10),
                "diag_wp_excess_mb_hi": pack_S(sxs["diag_wp_excess_mb_hi_S"], None, 10),
                "off_wp_excess_dp1_hi": pack_S(exc_off_dp1_S, None, 10),
                "off_wp_excess_mb_hi": pack_S(sxs["off_wp_excess_mb_hi_S"], None, 10),
                "total_wp_excess_mb_diag_plus_off_dp1": pack_S(exc_total_mb_diag_plus_off_dp1_S, None, 10),
                "total_wp_excess_dp1_diag_plus_off": pack_S(exc_diag_dp1_aff_S + exc_off_dp1_S, None, 10),
                "n_off_pairs_wp_excess": sxs["n_off_pairs_wp_excess"],
            },
            "m2_decomposition": {
                "qw_mb_hi": pack_S(qw_mb_hi_S),
                "corr_c1_lo": pack_S(corr_c1_lo),
                "corr_c2_lo": pack_S(corr_c2_lo),
                "cross_c1c2_hi": pack_S(cross_c1c2_hi_S),
                "corr_pg_lo": pack_S(corr_pg_lo_S),
                "d2p_gain_over_w21_5M": pack_S(corr_pg_lo_S - w21_corr_pg_lo_S),
                "q_pg_hi_pre_sxs": pack_S(q_pg_hi_S),
                "comb_mb_all_save_lo": pack_S(sxs["comb_mb_all_save_lo_S"]),
                "comb_dp1_all_save_lo": pack_S(sxs["comb_dp1_all_save_lo_S"]),
                "diag_gen_mb_lo": pack_S(sxs["diag_gen_mb_lo_S"]),
                "diag_mb_aff_hi": pack_S(sxs["diag_mb_aff_hi_S"]),
                "diag_dp1_aff_hi": pack_S(sxs["diag_dp1_aff_hi_S"]),
                "diag_dp1_rho_lo": pack_S(sxs["diag_dp1_rho_lo_S"]),
                "diag_dp1_unif_lo": pack_S(sxs["diag_dp1_unif_lo_S"]),
                "off_gen_mb_lo": pack_S(sxs["off_gen_mb_lo_S"]),
                "off_mb_hi": pack_S(sxs["off_mb_hi_S"]),
                "off_dp1_hi": pack_S(sxs["off_dp1_hi_S"]),
                "off_dp1_save_over_mb_lo": pack_S(sxs["off_dp1_save_over_mb_lo_S"]),
                "tail_rem_e_gt_cutoff_plus_d2rem": pack_S(tail_rem_S),
                "n_off_pairs_dp1_aff_wins": sxs["n_off_pairs_dp1_aff_wins"],
                "n_off_pairs_dp1_rho_wins": sxs["n_off_pairs_dp1_rho_wins"],
                "n_off_pairs_dir_imp": sxs["n_off_pairs_dir_imp"],
            },
            "e2_bounds": bounds,
        }

    res_5m = run_cutoff(CUTOFF_BASELINE, verify_w21=True)
    res_30m = run_cutoff(CUTOFF_EXTEND, verify_w21=False)

    best_ip = res_30m["e2_bounds"]["Ip_dp1_all_sxs_exact_full_diag_sub"]
    best_wp_mb = res_30m["e2_bounds"]["wp_multiset_mb_diag_plus_off_dp1_exact_full_diag_sub"]
    best_wp_dp1 = res_30m["e2_bounds"]["wp_multiset_dp1_diag_plus_off_exact_full_diag_sub"]
    wp_diag_only = res_30m["e2_bounds"]["wp_diag_only_mb_exact_full_diag_sub"]

    return {
        "q": q,
        "runtime_ms": int((perf_counter() - t_q) * 1000),
        "C_2": pack_frac(lem_c2, places=12),
        "half_q2": frac_str(half_q2),
        "references": {
            "W21A02_ModelB": {
                "S": str(w21_stg_S),
                "dec12": fmt_dec_S(w21_stg_S, S, 12),
                "mode": w21_q["mode_unif"],
                "qw_mb_hi_S": str(qw_mb_hi_S),
                "corr_pos_gcd_c1_lo_S": str(w21_q["corr_pos_gcd_c1_lo_S"]),
                "corr_pos_gcd_c2_lo_S": str(w21_q["corr_pos_gcd_c2_lo_S"]),
                "cross_c1c2_hi_S": str(w21_q["cross_c1c2_hi_S"]),
                "corr_pos_gcd_modelb_lo_S": str(w21_corr_pg_lo_S),
                "comb_all_save_lo_S": str(w21_comb_save_lo_S),
                "gen_head_lo_S": str(w21_q["gen_head_lo_S"]),
                "q_d2p_d4all_hi_S": str(w21_m2_hi_S),
            },
            "W24A04_ModelB": {
                "S": str(w24a04_stg_S),
                "dec12": fmt_dec_S(w24a04_stg_S, S, 12),
                "mode": w24a04_q["new_mode"],
                "mu_rho_hi_ceil_S": w24a04_q["mu_rho_hi_ceil_S"],
                "mu_star_floor_S": w24a04_q["mu_star_floor_S"],
                "saving_from_W21A02_S": w24a04_q["saving_S"],
            },
        },
        "parity_5M_vs_W21A02": "EXACT_BIT_FOR_BIT_MATCH",
        "baseline_5M_verified": res_5m,
        "extended_30M": res_30m,
        "summary": {
            "W24A04_ModelB_S": str(w24a04_stg_S),
            "W24A04_ModelB_dec12": fmt_dec_S(w24a04_stg_S, S, 12),
            "Ip_30M_S": best_ip["C2_times_E_e2_ceil_S"],
            "Ip_30M_dec12": best_ip["C2_times_E_e2_ceil_dec12"],
            "Ip_delta_vs_W24A04_S": best_ip["delta_vs_W24A04_S"],
            "Ip_delta_vs_W24A04_dec12": best_ip["delta_vs_W24A04_dec12"],
            "Ip_delta_vs_W24A04_pct": best_ip["delta_vs_W24A04_pct"],
            "wp_diag_only_30M_S": wp_diag_only["C2_times_E_e2_ceil_S"],
            "wp_diag_only_30M_dec12": wp_diag_only["C2_times_E_e2_ceil_dec12"],
            "wp_diag_only_delta_vs_W24A04_S": wp_diag_only["delta_vs_W24A04_S"],
            "wp_diag_only_delta_vs_W24A04_pct": wp_diag_only["delta_vs_W24A04_pct"],
            "wp_mb_diag_plus_off_dp1_30M_S": best_wp_mb["C2_times_E_e2_ceil_S"],
            "wp_mb_diag_plus_off_dp1_30M_dec12": best_wp_mb["C2_times_E_e2_ceil_dec12"],
            "wp_mb_diag_plus_off_dp1_delta_vs_W24A04_S": best_wp_mb["delta_vs_W24A04_S"],
            "wp_mb_diag_plus_off_dp1_delta_vs_W24A04_dec12": best_wp_mb["delta_vs_W24A04_dec12"],
            "wp_mb_diag_plus_off_dp1_delta_vs_W24A04_pct": best_wp_mb["delta_vs_W24A04_pct"],
            "wp_dp1_diag_plus_off_30M_S": best_wp_dp1["C2_times_E_e2_ceil_S"],
            "wp_dp1_diag_plus_off_30M_dec12": best_wp_dp1["C2_times_E_e2_ceil_dec12"],
            "wp_dp1_diag_plus_off_delta_vs_W24A04_S": best_wp_dp1["delta_vs_W24A04_S"],
            "wp_dp1_diag_plus_off_delta_vs_W24A04_dec12": best_wp_dp1["delta_vs_W24A04_dec12"],
            "wp_dp1_diag_plus_off_delta_vs_W24A04_pct": best_wp_dp1["delta_vs_W24A04_pct"],
            "beats_W24A04_Ip": best_ip["beats_W24A04_ModelB"],
            "beats_W24A04_wp_mb_diag_plus_off": best_wp_mb["beats_W24A04_ModelB"],
            "beats_W24A04_wp_dp1_diag_plus_off": best_wp_dp1["beats_W24A04_ModelB"],
        },
    }


def main():
    t_start = perf_counter()
    print("=" * 100)
    print("WAVE 26B-03: MODEL B-NATIVE 30M WEIGHTED C_2 * E[e_2] FOR q = 73, 79")
    print("Guarantees: 0 floats | 0 bare asserts | python3 -O | exact S = 10^24 integers & Fractions")
    print("=" * 100, flush=True)

    rho_map, lam_fn, _ = w21.verify_and_build_lambda(RHO_JSON)
    lam_mat = {
        (s, t): (lam_fn(s, t).numerator, lam_fn(s, t).denominator)
        for s in range(S_MAX + 1)
        for t in range(T_MAX + 1)
    }

    w21_j = json.loads(Path(W21A02_JSON).read_text(encoding="utf-8"))
    w24a04_j = json.loads(Path(W24A04_JSON).read_text(encoding="utf-8"))
    w24a04_clean_total_S = int(w24a04_j["non_double_counting_audit"]["clean_model_b_total_after_w23c02_and_m1_rho_11_97"]["S"])

    psi, c1, c2 = w17.build_mod_basis_ball([5, 7, 11])
    pref_vecs = w21.build_base_prefix_vectors_ball(psi, c1, c2, S_MAX, T_MAX)
    pref_unpacked = {
        key: (
            [z[0] for z in vec],
            [z[1] for z in vec],
            [z[2] for z in vec],
            [(r if r >= 0 else -r) + (im if im >= 0 else -im) for r, im, _ in vec],
        )
        for key, vec in pref_vecs.items()
    }

    alpha_cache = {}
    h2_cache = {}
    h3_cache = {}

    results_by_q = {}
    tot_ip_delta_S = 0
    tot_wp_mb_delta_S = 0
    tot_wp_dp1_delta_S = 0
    tot_w24_sub_S = 0

    for q in QS:
        rq = run_for_q(q, rho_map, lam_mat, psi, pref_unpacked, w21_j, w24a04_j, alpha_cache, h2_cache, h3_cache)
        results_by_q[str(q)] = rq
        s = rq["summary"]
        tot_w24_sub_S += int(s["W24A04_ModelB_S"])
        tot_ip_delta_S += int(s["Ip_delta_vs_W24A04_S"])
        tot_wp_mb_delta_S += int(s["wp_mb_diag_plus_off_dp1_delta_vs_W24A04_S"])
        tot_wp_dp1_delta_S += int(s["wp_dp1_diag_plus_off_delta_vs_W24A04_S"])

    total_ms = int((perf_counter() - t_start) * 1000)
    self_path = Path(__file__).resolve()
    payload = {
        "wave": "26B-03",
        "title": "Model B-Native 30M Weighted C_2 * E[e_2] for q = 73, 79 (Joint D_{5,7}=20/17)",
        "arithmetic": "Exact int / fractions.Fraction only (0 floats, python3 -O, 0 bare asserts)",
        "total_runtime_ms": total_ms,
        "parameters": {
            "qs": QS,
            "delta": frac_str(DELTA),
            "eta": frac_str(ETA),
            "D0": frac_str(D0),
            "D_prior_global": frac_str(D_PRIOR),
            "D_5_7_joint": frac_str(D_PRIOR),
            "D_prior_SxS": "1",
            "CHARGE_DEN": frac_str(CHARGE_DEN),
            "M_wheel": M_WHEEL,
            "dmax": DMAX,
            "S_MAX": S_MAX,
            "T_MAX": T_MAX,
            "S": str(S),
            "B": str(B),
            "cutoff_baseline": CUTOFF_BASELINE,
            "cutoff_extended": CUTOFF_EXTEND,
            "primality_test": "Deterministic Miller-Rabin bases (2,3,5,7,11,13,17,19,23,29,31,37), exact < 3.317e24",
            "unique_H_cached": len(alpha_cache),
        },
        "w24a04_clean_model_b_total_ref": {
            "S": str(w24a04_clean_total_S),
            "dec12": fmt_dec_S(w24a04_clean_total_S, S, 12),
        },
        "combined_q73_q79_summary": {
            "W24A04_sum_q73_q79_S": str(tot_w24_sub_S),
            "W24A04_sum_q73_q79_dec12": fmt_dec_S(tot_w24_sub_S, S, 12),
            "Ip_total_delta_vs_W24A04_S": str(tot_ip_delta_S),
            "Ip_total_delta_vs_W24A04_dec12": fmt_dec_S(tot_ip_delta_S, S, 12),
            "wp_mb_diag_plus_off_dp1_total_delta_vs_W24A04_S": str(tot_wp_mb_delta_S),
            "wp_mb_diag_plus_off_dp1_total_delta_vs_W24A04_dec12": fmt_dec_S(tot_wp_mb_delta_S, S, 12),
            "wp_dp1_diag_plus_off_total_delta_vs_W24A04_S": str(tot_wp_dp1_delta_S),
            "wp_dp1_diag_plus_off_total_delta_vs_W24A04_dec12": fmt_dec_S(tot_wp_dp1_delta_S, S, 12),
            "note_wp_tail": "w_p excess (v_q(v_q-1) diag + (v_q1*v_q2 - 1) off-diag) is absorbed on e <= 30M; tail e > 30M remains under I_p-weighted q_pg_hi_S.",
        },
        "results_by_q": results_by_q,
        "input_sha256": {
            "W21A-02": sha256_file(W21A02_JSON),
            "W24A-04": sha256_file(W24A04_JSON),
            "rho_table": sha256_file(RHO_JSON),
            "ref_w25a02_script": sha256_file("/working_dir/c_f3fe55c70c271870/w25a02_q31_modelb_30m.py"),
            "self_script": sha256_file(self_path),
        },
    }

    out_path = self_path.parent / "w26b03_q73_79_modelb_30m_results.json"
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print("=" * 100)
    print(f"WROTE: {out_path}")
    for q in QS:
        s = results_by_q[str(q)]["summary"]
        print(
            f"  q={q}: W24A-04={s['W24A04_ModelB_dec12']} | "
            f"I_p 30M={s['Ip_30M_dec12']} ({s['Ip_delta_vs_W24A04_dec12']}, {s['Ip_delta_vs_W24A04_pct']}) | "
            f"w_p(mb_d+off)={s['wp_mb_diag_plus_off_dp1_30M_dec12']} ({s['wp_mb_diag_plus_off_dp1_delta_vs_W24A04_dec12']}) | "
            f"w_p(dp1_d+off)={s['wp_dp1_diag_plus_off_30M_dec12']} ({s['wp_dp1_diag_plus_off_delta_vs_W24A04_dec12']})"
        )
    print(f"Total q=73+79 I_p delta vs W24A-04:             {fmt_dec_S(tot_ip_delta_S, S, 12)} (S={tot_ip_delta_S})")
    print(f"Total q=73+79 w_p(mb_d+off) delta vs W24A-04:   {fmt_dec_S(tot_wp_mb_delta_S, S, 12)} (S={tot_wp_mb_delta_S})")
    print(f"Total q=73+79 w_p(dp1_d+off) delta vs W24A-04:  {fmt_dec_S(tot_wp_dp1_delta_S, S, 12)} (S={tot_wp_dp1_delta_S})")
    print(f"Total runtime: {total_ms} ms")
    print("=" * 100)


if __name__ == "__main__":
    main()
