#!/usr/bin/env python3
"""Wave 28B-03: Model B-native 100M Cutoff Extension for q = 71, 73, 79.

Pure exact int / fractions.Fraction arithmetic (S = 10^24, 0 floats, 0 bare asserts,
python3 -O safe). Joint D_{5,7} = 20/17 (Model B), deterministic Miller-Rabin
(bases 2..37, exact for n < 3.317e24), and `dp1_all_sxs_exact_full_diag_sub`.

References:
  - q=71 30M: /working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/wave26_bundle/w26b02_q67_71_modelb_30m_results.json
  - q=73, 79 30M: /working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/wave26_bundle/w26b03_q73_79_modelb_30m_results.json
  - W21A-02 Model B Heavy-16: /working_dir/c_f1747e554a7d588a/wave21_release_stage/W21A-02_modelb_heavy16/w21a02_modelb_heavy16_results.json
  - W24A-04 Clean Model B ledger: /working_dir/c_e756a40856895973/w24a04_full_ledger_compatibility_results.json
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
W26B02_JSON = "/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/wave26_bundle/w26b02_q67_71_modelb_30m_results.json"
W26B03_JSON = "/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/wave26_bundle/w26b03_q73_79_modelb_30m_results.json"

for _p in (W17_DIR, W15B03_DIR, W21A02_DIR):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import w17a01_heavy16_m385 as w17
import w15b03_heavy16 as h16
import w15b03_affine_intersections as aff
import w21a02_modelb_heavy16 as mb

# ---------- Pinned Schedule Constants (exact int / Fraction only) ----------
QS = (71, 73, 79)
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

CUTOFF_30M = 30_000_000
CUTOFF_100M = 100_000_000

SMALL_PRIMES = tuple(h16.primes_upto(1000))
MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
MR_LIMIT = 3_317_044_064_679_887_385_961_981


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


def dec_str(x, places=12):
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


def compute_vq_excess_modelb(q, survivors, rho_map):
    """Exact W26B-02/03 Model B v_q >= 2 diagonal multiset excess (0 floats)."""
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
        "diag_excess_unif": frac_str(exc_unif),
        "diag_excess_rho": frac_str(exc_rho),
        "diag_excess_mb": frac_str(exc_mb),
        "diag_excess_mb_ceil_S": mb.ceil_S_frac(exc_mb),
    }


def compute_sxs_modelb_dp1_exact_fast(q, survivors, rho_map, alpha_cache, h2_cache, h3_cache):
    """Exact S=10^24 Model B S x S computation (0 floats, bit-for-bit identical to W26B-02/03 & W27C-03)."""
    rho_int = {k: (v.numerator, v.denominator) for k, v in rho_map.items()}
    q_pows = [q ** v for v in range(32)]
    p2_pows = [1 << k for k in range(44)]
    p3_pows = [3 ** k for k in range(32)]
    dp_num_tab = [20 ** k for k in range(25)]
    dp_den_tab = [17 ** k for k in range(25)]
    r_pow_cache = {}

    def rpow(r, e):
        key = (r, e)
        val = r_pow_cache.get(key)
        if val is None:
            val = r ** e
            r_pow_cache[key] = val
        return val

    items = []
    vq_counts = Counter()
    for p, e, i, a, b, fac, odd_w in survivors:
        g2 = aff.normalize_grad(aff.get_gradient(p, e, 2, 4))
        g3 = aff.normalize_grad(aff.get_gradient(p, e, 3, 2))
        odd_dict = {r: k for r, k in fac if r >= 5}
        odd_dir = {}
        vq = v_p(e, q)
        d_odd_no_q = 1
        has_57 = False
        n_ge11 = 0
        mask = 0
        odd_list = []
        for r, rv in odd_dict.items():
            rp = rpow(r, rv)
            d_odd_no_q *= rp
            if r == 5 or r == 7:
                has_57 = True
            else:
                n_ge11 += 1
            mask |= (1 << r)
            g_a, g_b, m_a = mb.get_direction_at_prime_power(p, e, r, rv)
            odd_list.append((r, rv, rp, g_a, g_b, m_a))
            odd_dir[r] = (g_a, g_b, m_a)
        odd_list = tuple(odd_list)
        vq_counts[vq] += 1
        items.append((g2, g3, a, b, odd_dict, odd_dir, odd_list, mask, has_57, n_ge11, vq, d_odd_no_q))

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
    tot_diag_mb_aff_hi = 0
    tot_diag_dp1_aff_hi = 0
    tot_diag_dp1_rho_lo = 0
    tot_diag_dp1_unif_lo = 0

    tot_off_gen_mb_lo = 0
    tot_off_mb_hi = 0
    tot_off_dp1_hi = 0
    tot_off_mult_dp1_hi = 0
    tot_off_mult_excess_dp1_hi = 0

    head_diag_vq_exc_2d_dp1_hi = 0
    head_off_vq_exc_2d_dp1_hi = 0

    n_off_pairs_dp1_aff_wins = 0
    n_off_pairs_dp1_rho_wins = 0
    n_off_pairs_dir_imp = 0
    n_off_pairs_wp_excess = 0

    _gcd = gcd
    _S = S
    _TWO_S = 2 * S
    _ceil_S_div = lambda num, den: (num + den - 1) // den

    # Pre-unpack per-group lists as parallel tuples for tight C-speed attribute access
    ab_pair_cache = {}
    for a1 in range(44):
        for b1 in range(32):
            pass  # built lazily in ab_pair_cache

    def get_ab_params(A, B_exp):
        key = (A, B_exp)
        res = ab_pair_cache.get(key)
        if res is None:
            rn, rd = rho_int[(A if A < 4 else 4, B_exp if B_exp < 2 else 2)]
            den23 = p2_pows[A] * p3_pows[B_exp]
            rd_den23 = rd * den23
            tail_den = p2_pows[A - 4 if A > 4 else 0] * p3_pows[B_exp - 2 if B_exp > 2 else 0]
            res = (rn, rd_den23, den23, tail_den)
            ab_pair_cache[key] = res
        return res

    for idx1, gk1 in enumerate(grad_keys):
        g2, g3 = gk1
        lst1 = by_grad[gk1]
        n1 = len(lst1)
        for idx2 in range(idx1, len(grad_keys)):
            gk2 = grad_keys[idx2]
            g2p, g3p = gk2
            lst2 = by_grad[gk2]
            sz2, sz3, alpha_H = get_alpha_H(g2, g2p, g3, g3p)
            num_n = sz2 * sz3
            an_num_n = alpha_H.numerator * D0_NUM * num_n
            aff_base_den = alpha_H.denominator * D0_DEN * 20736  # 256 * 81

            same_grp = (idx1 == idx2)
            lst_other = lst1 if same_grp else lst2
            n2 = n1 if same_grp else len(lst2)
            for ii in range(n1):
                _, _, a1, b1, od1, odir1, ol1, m1, h57_1, ng11_1, vq1, dodd1 = lst1[ii]
                j_start = ii if same_grp else 0
                for jj in range(j_start, n2):
                    _, _, a2, b2, od2, odir2, ol2, m2, h57_2, ng11_2, vq2, dodd2 = lst_other[jj]
                    is_diag = same_grp and (ii == jj)
                    mult = 1 if is_diag else 2

                    A = a1 if a1 >= a2 else a2
                    B_exp = b1 if b1 >= b2 else b2
                    rn, rd_den23, den23, tail_den = get_ab_params(A, B_exp)
                    aff_den = aff_base_den * tail_den

                    if not (m1 or m2):
                        den_odd = q_pows[vq1 + vq2]
                        n_mb_d = 0
                        rat_num = 1
                        rat_den = 1
                    elif not (m1 & m2):
                        den_odd = q_pows[vq1 + vq2] * dodd1 * dodd2
                        n_mb_d = (1 if (h57_1 or h57_2) else 0) + ng11_1 + ng11_2
                        rat_num = 1
                        rat_den = 1
                    else:
                        den_odd = q_pows[vq1 + vq2] * dodd1 * dodd2
                        n_mb_d = (1 if (h57_1 or h57_2) else 0) + ng11_1 + ng11_2
                        rat_num = 1
                        rat_den = 1
                        for r, vx, rx, g_a, g_b, m_a in ol1:
                            if m2 & (1 << r):
                                vy = od2[r]
                                mn = vx if vx <= vy else vy
                                den_odd //= rpow(r, mn)
                                if r != 5 and r != 7:
                                    n_mb_d -= 1
                                h_a, h_b, m_b = odir2[r]
                                mt = m_a if m_a <= m_b else m_b
                                det = (g_a * h_b - h_a * g_b) % mt
                                g_det = _gcd(det, mt)
                                rat_num *= g_det
                                rat_den *= mt

                    if n_mb_d == 0:
                        if is_diag:
                            mb_lo = _S // den_odd
                            mb_hi = (_S + den_odd - 1) // den_odd
                        else:
                            mb_lo = 2 * (_S // den_odd)
                            mb_hi = 2 * ((_S + den_odd - 1) // den_odd)
                        dp1_lo = mb_lo
                        dp1_hi = mb_hi
                    else:
                        dp_num = dp_num_tab[n_mb_d]
                        dp_den = dp_den_tab[n_mb_d]
                        mb_num_S = (dp_num * _S) if is_diag else (dp_num * _TWO_S)
                        mb_den = dp_den * den_odd
                        mb_lo = mb_num_S // mb_den
                        mb_hi = (mb_num_S + mb_den - 1) // mb_den
                        dp1_num_S = _S if is_diag else _TWO_S
                        dp1_lo = dp1_num_S // den_odd
                        dp1_hi = (dp1_num_S + den_odd - 1) // den_odd

                    gen_mb_lo = (mb_lo * rn) // rd_den23
                    gen_mb_hi = (mb_hi * rn + rd_den23 - 1) // rd_den23
                    aff_mb_hi = (mb_hi * an_num_n + aff_den - 1) // aff_den
                    aff_used_mb_hi = aff_mb_hi if aff_mb_hi < gen_mb_lo else gen_mb_hi
                    if rat_num < rat_den:
                        comb_mb_hi = (aff_used_mb_hi * rat_num + rat_den - 1) // rat_den
                        if not is_diag:
                            n_off_pairs_dir_imp += mult
                    else:
                        comb_mb_hi = aff_used_mb_hi

                    gen_dp1_lo = (dp1_lo * rn) // rd_den23
                    gen_dp1_hi = (dp1_hi * rn + rd_den23 - 1) // rd_den23
                    aff_dp1_hi = (dp1_hi * an_num_n + aff_den - 1) // aff_den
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
                        tot_diag_mb_aff_hi += comb_mb_hi
                        tot_diag_dp1_aff_hi += comb_dp1_hi
                        tot_diag_dp1_rho_lo += gen_dp1_lo
                        tot_diag_dp1_unif_lo += dp1_lo // den23
                        if vq1 >= 2:
                            head_diag_vq_exc_2d_dp1_hi += vq1 * (vq1 - 1) * comb_dp1_hi
                    else:
                        tot_off_gen_mb_lo += gen_mb_lo
                        tot_off_mb_hi += comb_mb_hi
                        tot_off_dp1_hi += comb_dp1_hi
                        wp = vq1 * vq2
                        tot_off_mult_dp1_hi += wp * comb_dp1_hi
                        if wp > 1:
                            exc_off = wp - 1
                            tot_off_mult_excess_dp1_hi += exc_off * comb_dp1_hi
                            head_off_vq_exc_2d_dp1_hi += exc_off * comb_dp1_hi
                            n_off_pairs_wp_excess += mult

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
        "off_mult_dp1_hi_S": tot_off_mult_dp1_hi,
        "off_mult_excess_dp1_hi_S": tot_off_mult_excess_dp1_hi,
        "head_diag_vq_exc_2d_dp1_hi_S": head_diag_vq_exc_2d_dp1_hi,
        "head_off_vq_exc_2d_dp1_hi_S": head_off_vq_exc_2d_dp1_hi,
        "n_off_pairs_dp1_aff_wins": n_off_pairs_dp1_aff_wins,
        "n_off_pairs_dp1_rho_wins": n_off_pairs_dp1_rho_wins,
        "n_off_pairs_dir_imp": n_off_pairs_dir_imp,
        "n_off_pairs_wp_excess": n_off_pairs_wp_excess,
    }


def eval_m2_bound(m2_eff_S, half_q2, C2, mb_ref_S, w21_ref_S):
    m2_fr = F(m2_eff_S, S)
    e2_fr = half_q2 * m2_fr
    chg_fr = C2 * e2_fr
    chg_ceil_S = mb.ceil_S_frac(chg_fr)
    e2_ceil_S = mb.ceil_S_frac(e2_fr)
    return {
        "M2_eff": pack_S(m2_eff_S, None, 8),
        "E_e2_upper": pack_S(e2_ceil_S, None, 6),
        "C2_E_e2_upper": pack_S(chg_ceil_S, mb_ref_S, 12),
        "C2_E_e2_ceil_S": str(chg_ceil_S),
        "C2_E_e2_dec12": dec_S(chg_ceil_S, 12),
        "delta_vs_W24A04_S": str(chg_ceil_S - mb_ref_S),
        "delta_vs_W24A04_pct": fmt_pct_num(chg_ceil_S - mb_ref_S, mb_ref_S, 4),
        "delta_vs_W21A02_S": str(chg_ceil_S - w21_ref_S),
        "delta_vs_W21A02_pct": fmt_pct_num(chg_ceil_S - w21_ref_S, w21_ref_S, 4),
        "beats_W24A04_ModelB": bool(chg_ceil_S < mb_ref_S),
    }


def main():
    t_start = perf_counter()
    print("=" * 104)
    print("WAVE 28B-03: MODEL B-NATIVE 100M CUTOFF EXTENSION FOR q = 71, 73, 79 (0 floats, python3 -O)")
    print("=" * 104, flush=True)

    with open(W24A04_JSON, "r", encoding="utf-8") as fh:
        w24a04 = json.load(fh)
    with open(W21A02_JSON, "r", encoding="utf-8") as fh:
        w21a02 = json.load(fh)
    with open(W26B02_JSON, "r", encoding="utf-8") as fh:
        w26b02 = json.load(fh)
    with open(W26B03_JSON, "r", encoding="utf-8") as fh:
        w26b03 = json.load(fh)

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

    args = sys.argv[1:]
    merge_only = "--merge" in args
    target_qs = list(QS)
    single_q = None
    if "--q" in args:
        qi = args.index("--q")
        single_q = int(args[qi + 1])
        need(single_q in QS, f"Invalid --q {single_q}; expected one of {QS}")
        target_qs = [single_q]

    script_path = os.path.abspath(__file__)
    work_dir = os.path.dirname(script_path)
    results_by_q = {}

    if merge_only:
        for q_m in QS:
            part_path = os.path.join(work_dir, f"w28b03_partial_q{q_m}.json")
            with open(part_path, "r", encoding="utf-8") as fh:
                results_by_q[str(q_m)] = json.load(fh)
        target_qs = []

    for Q in target_qs:
        tq0 = perf_counter()
        print("\n" + "#" * 104)
        print(f"Q = {Q} | 30M PARITY CHECK + 100M EXTENSION")
        print("#" * 104, flush=True)

        w24_row = next(r for r in w24a04["audit_q11_97_exact_ab_rho"]["rows_q29_97"] if r["q"] == Q)
        w21_row = next(r for r in w21a02["rows"] if r["q"] == Q)
        mb_ref_S = int(w24_row["new_stg_S"])
        w21_ref_S = int(w21_row["stg_modelb_scf_unif_ceil_S"])
        qw_rho_hi_S = int(w21_row["modelb_exact_ball_qw_rho_hi_S"])
        w21_corr_pg_lo_S = int(w21_row["corr_pos_gcd_modelb_lo_S"])
        need(w21_ref_S == int(w24_row["old_stg_S"]), f"q={Q} W24A-04 old_stg_S != W21A-02")

        _, _, n2_star, C2 = C_t_lemma(Q, DELTA, 2)
        half_q2 = F(Q * Q, 2)
        prior_ps = [r for r in h16.primes_upto(Q - 1) if r < Q]

        ref_doc = w26b02 if Q == 71 else w26b03
        ref_q = ref_doc["results_by_q"][str(Q)]
        ref30_ext = ref_q["extended_30M"]
        ref30_m2d = ref30_ext["m2_decomposition"]
        ref30_stats = ref30_ext["stats"]
        ref30_sum = ref_q["summary_30M"] if Q == 71 else ref_q["summary"]

        ref30_n_surv = int(ref30_stats["n_surv"])
        ref30_tail_rem_S = int(ref30_m2d["tail_rem_e_gt_cutoff_plus_d2rem"]["exact_S"])
        ref30_Ip_S = int(ref30_sum["Ip_ceil_S"] if Q == 71 else ref30_sum["Ip_30M_S"])
        ref30_m2_S = int(ref30_ext["e2_bounds"]["Ip_dp1_all_sxs_exact_full_diag_sub"]["M2_eff"]["exact_S"])
        ref30_wp_diag_only_S = int(ref30_sum["wp_diag_only_ceil_S"] if Q == 71 else ref30_sum["wp_diag_only_30M_S"])
        ref30_wp_mb_S = int(
            ref30_sum["wp_diag_plus_off_ceil_S"] if Q == 71 else ref30_sum["wp_mb_diag_plus_off_dp1_30M_S"]
        )
        ref30_wp_dp1_S = None if Q == 71 else int(ref30_sum["wp_dp1_diag_plus_off_30M_S"])
        ref30_runtime_ms = int(ref30_ext["runtime_ms"])

        alpha_cache = {}
        h2_cache = {}
        h3_cache = {}

        def run_cutoff(cutoff):
            tc0 = perf_counter()
            (
                delta_c1, h_c1, d_c1,
                delta_c2, h_c2, d_c2,
                bad_c1_by_um, bad_c2_by_um,
                ded_1d, ded_1d_rho, survivors, stats,
            ) = compute_head_modelb_mr(Q, M_WHEEL, cutoff, DMAX, rho_map)
            t_enum = perf_counter()

            corr_pg_raw_lo_S, corr_c1_lo_S, corr_c2_lo_S, n_cls_c1, n_cls_c2 = mb.compute_pos_gcd_modelb_lo(
                Q, M_WHEEL, psi, prior_ps,
                d_c1, delta_c1, h_c1,
                d_c2, delta_c2, h_c2,
                pref_unpacked, lam_mat, S_MAX, T_MAX,
            )
            cross_c1c2_hi_S = mb.compute_cross_c1c2_hi_S(bad_c1_by_um, bad_c2_by_um, rho_map)
            corr_pg_lo_S = corr_pg_raw_lo_S - cross_c1c2_hi_S
            need(corr_pg_lo_S >= 0, f"q={Q} cutoff={cutoff} corr_pg_lo_S < 0")
            t_d2 = perf_counter()

            sxs = compute_sxs_modelb_dp1_exact_fast(Q, survivors, rho_map, alpha_cache, h2_cache, h3_cache)
            t_sxs = perf_counter()

            vq_info = compute_vq_excess_modelb(Q, survivors, rho_map)
            exc_diag_mb_ceil_S = vq_info["diag_excess_mb_ceil_S"]
            exc_diag_dp1_aff_hi_S = sxs["head_diag_vq_exc_2d_dp1_hi_S"]
            exc_off_dp1_hi_S = sxs["off_mult_excess_dp1_hi_S"]

            q_pg_hi_S = qw_rho_hi_S - corr_pg_lo_S
            need(q_pg_hi_S >= 0, f"q={Q} q_pg_hi_S < 0")
            m2_mb_rule_S = q_pg_hi_S - sxs["comb_mb_all_save_lo_S"]
            m2_dp1_rule_S = q_pg_hi_S - sxs["comb_dp1_all_save_lo_S"]
            m2_exact_full_diag_sub_S = q_pg_hi_S - sxs["diag_gen_mb_lo_S"] - (sxs["off_gen_mb_lo_S"] - sxs["off_dp1_hi_S"])
            need(m2_exact_full_diag_sub_S >= 0, f"q={Q} m2_exact_full_diag_sub_S < 0")
            tail_rem_S = m2_exact_full_diag_sub_S - sxs["off_dp1_hi_S"]
            need(tail_rem_S >= 0, f"q={Q} tail_rem_S < 0")

            m2_wp_diag_only_S = m2_exact_full_diag_sub_S + exc_diag_mb_ceil_S
            m2_wp_mb_diag_plus_off_S = m2_exact_full_diag_sub_S + exc_diag_mb_ceil_S + exc_off_dp1_hi_S
            m2_wp_dp1_diag_plus_off_S = m2_exact_full_diag_sub_S + exc_diag_dp1_aff_hi_S + exc_off_dp1_hi_S

            b_ip = eval_m2_bound(m2_exact_full_diag_sub_S, half_q2, C2, mb_ref_S, w21_ref_S)
            b_wp_do = eval_m2_bound(m2_wp_diag_only_S, half_q2, C2, mb_ref_S, w21_ref_S)
            b_wp_mb = eval_m2_bound(m2_wp_mb_diag_plus_off_S, half_q2, C2, mb_ref_S, w21_ref_S)
            b_wp_dp1 = eval_m2_bound(m2_wp_dp1_diag_plus_off_S, half_q2, C2, mb_ref_S, w21_ref_S)

            print(
                f"  [{cutoff // 1_000_000:3d}M] enum={t_enum - tc0:.2f}s d2={t_d2 - t_enum:.2f}s sxs={t_sxs - t_d2:.2f}s | "
                f"n_surv={stats['n_surv']:,d} tail={dec_S(tail_rem_S, 8)} | "
                f"I_p={b_ip['C2_E_e2_dec12']} | w_p(mb)={b_wp_mb['C2_E_e2_dec12']} | w_p(dp1)={b_wp_dp1['C2_E_e2_dec12']}",
                flush=True,
            )

            return {
                "cutoff_e": cutoff,
                "runtime_ms": int((perf_counter() - tc0) * 1000),
                "stats": stats,
                "n_d_odd_c1": len(d_c1),
                "n_d_odd_c2": len(d_c2),
                "n_std_classes_c1": n_cls_c1,
                "n_std_classes_c2": n_cls_c2,
                "vq_counts": sxs["vq_counts"],
                "vq_analysis": {
                    **vq_info,
                    "diag_excess_mb_ceil_S": str(exc_diag_mb_ceil_S),
                    "diag_excess_dp1_aff_hi_S": str(exc_diag_dp1_aff_hi_S),
                    "off_excess_dp1_hi_S": str(exc_off_dp1_hi_S),
                    "n_off_pairs_wp_excess": sxs["n_off_pairs_wp_excess"],
                },
                "corr_c1_lo_S": corr_c1_lo_S,
                "corr_c2_lo_S": corr_c2_lo_S,
                "cross_c1c2_hi_S": cross_c1c2_hi_S,
                "corr_pg_lo_S": corr_pg_lo_S,
                "q_pg_hi_S": q_pg_hi_S,
                "m2_mb_rule_S": m2_mb_rule_S,
                "m2_dp1_rule_S": m2_dp1_rule_S,
                "m2_exact_full_diag_sub_S": m2_exact_full_diag_sub_S,
                "tail_rem_S": tail_rem_S,
                "sxs": sxs,
                "bounds": {
                    "Ip_dp1_all_sxs_exact_full_diag_sub": b_ip,
                    "wp_diag_only_mb_exact_full_diag_sub": b_wp_do,
                    "wp_multiset_mb_diag_plus_off_dp1_exact_full_diag_sub": b_wp_mb,
                    "wp_multiset_dp1_diag_plus_off_exact_full_diag_sub": b_wp_dp1,
                },
            }

        # Step 1: Exact bit-for-bit 30M parity check vs wave26_bundle
        r30 = run_cutoff(CUTOFF_30M)
        checks = {
            "n_gen": r30["stats"]["n_gen"] == int(ref30_stats["n_gen"]),
            "n_adm": r30["stats"]["n_adm"] == int(ref30_stats["n_adm"]),
            "n_bad": r30["stats"]["n_bad"] == int(ref30_stats["n_bad"]),
            "n_bad_c1_coprime35": r30["stats"]["n_bad_c1_coprime35"] == int(ref30_stats["n_bad_c1_coprime35"]),
            "n_bad_c2_div5or7": r30["stats"]["n_bad_c2_div5or7"] == int(ref30_stats["n_bad_c2_div5or7"]),
            "n_surv": r30["stats"]["n_surv"] == ref30_n_surv,
            "tail_d_odd_orders": r30["stats"]["tail_d_odd_orders"] == int(ref30_stats["tail_d_odd_orders"]),
            "corr_c1_lo_S": r30["corr_c1_lo_S"] == int(ref30_m2d["corr_c1_lo"]["exact_S"]),
            "corr_c2_lo_S": r30["corr_c2_lo_S"] == int(ref30_m2d["corr_c2_lo"]["exact_S"]),
            "cross_c1c2_hi_S": r30["cross_c1c2_hi_S"] == int(ref30_m2d["cross_c1c2_hi"]["exact_S"]),
            "corr_pg_lo_S": r30["corr_pg_lo_S"] == int(ref30_m2d["corr_pg_lo"]["exact_S"]),
            "comb_mb_all_save_lo_S": r30["sxs"]["comb_mb_all_save_lo_S"] == int(ref30_m2d["comb_mb_all_save_lo"]["exact_S"]),
            "comb_dp1_all_save_lo_S": r30["sxs"]["comb_dp1_all_save_lo_S"] == int(ref30_m2d["comb_dp1_all_save_lo"]["exact_S"]),
            "diag_gen_mb_lo_S": r30["sxs"]["diag_gen_mb_lo_S"] == int(ref30_m2d["diag_gen_mb_lo"]["exact_S"]),
            "off_gen_mb_lo_S": r30["sxs"]["off_gen_mb_lo_S"] == int(ref30_m2d["off_gen_mb_lo"]["exact_S"]),
            "off_dp1_hi_S": r30["sxs"]["off_dp1_hi_S"] == int(ref30_m2d["off_dp1_hi"]["exact_S"]),
            "tail_rem_S": r30["tail_rem_S"] == ref30_tail_rem_S,
            "m2_exact_full_diag_sub_S": r30["m2_exact_full_diag_sub_S"] == ref30_m2_S,
            "Ip_30M_S": int(r30["bounds"]["Ip_dp1_all_sxs_exact_full_diag_sub"]["C2_E_e2_ceil_S"]) == ref30_Ip_S,
            "wp_diag_only_30M_S": int(r30["bounds"]["wp_diag_only_mb_exact_full_diag_sub"]["C2_E_e2_ceil_S"]) == ref30_wp_diag_only_S,
            "wp_mb_diag_plus_off_dp1_30M_S": int(r30["bounds"]["wp_multiset_mb_diag_plus_off_dp1_exact_full_diag_sub"]["C2_E_e2_ceil_S"]) == ref30_wp_mb_S,
        }
        if ref30_wp_dp1_S is not None:
            checks["wp_dp1_diag_plus_off_30M_S"] = (
                int(r30["bounds"]["wp_multiset_dp1_diag_plus_off_exact_full_diag_sub"]["C2_E_e2_ceil_S"]) == ref30_wp_dp1_S
            )
        all_ok = all(checks.values())
        failed = [k for k, v in checks.items() if not v]
        need(all_ok, f"q={Q} 30M parity FAILED on: {failed}")
        print(f"  [PARITY] EXACT BIT-FOR-BIT MATCH WITH WAVE 26 30M FOR q={Q} ({len(checks)}/{len(checks)} checks PASS)", flush=True)

        # Step 2: 100M cutoff extension
        r100 = run_cutoff(CUTOFF_100M)

        ip_30_S = int(r30["bounds"]["Ip_dp1_all_sxs_exact_full_diag_sub"]["C2_E_e2_ceil_S"])
        ip_100_S = int(r100["bounds"]["Ip_dp1_all_sxs_exact_full_diag_sub"]["C2_E_e2_ceil_S"])
        wp_do_30_S = int(r30["bounds"]["wp_diag_only_mb_exact_full_diag_sub"]["C2_E_e2_ceil_S"])
        wp_do_100_S = int(r100["bounds"]["wp_diag_only_mb_exact_full_diag_sub"]["C2_E_e2_ceil_S"])
        wp_mb_30_S = int(r30["bounds"]["wp_multiset_mb_diag_plus_off_dp1_exact_full_diag_sub"]["C2_E_e2_ceil_S"])
        wp_mb_100_S = int(r100["bounds"]["wp_multiset_mb_diag_plus_off_dp1_exact_full_diag_sub"]["C2_E_e2_ceil_S"])
        wp_dp1_30_S = int(r30["bounds"]["wp_multiset_dp1_diag_plus_off_exact_full_diag_sub"]["C2_E_e2_ceil_S"])
        wp_dp1_100_S = int(r100["bounds"]["wp_multiset_dp1_diag_plus_off_exact_full_diag_sub"]["C2_E_e2_ceil_S"])

        need(ip_100_S <= ip_30_S < mb_ref_S, f"q={Q} I_p monotonicity failed")
        need(wp_mb_100_S <= wp_mb_30_S < mb_ref_S, f"q={Q} w_p(mb) monotonicity failed")
        need(wp_dp1_100_S <= wp_dp1_30_S < mb_ref_S, f"q={Q} w_p(dp1) monotonicity failed")

        sxs100 = r100["sxs"]
        q_runtime_ms = int((perf_counter() - tq0) * 1000)

        results_by_q[str(Q)] = {
            "q": Q,
            "C2": frac_str(C2),
            "n2_star": n2_star,
            "w24a04_modelb_ref": pack_S(mb_ref_S, None, 12),
            "w21a02_modelb_ref": pack_S(w21_ref_S, None, 12),
            "parity_30M_vs_wave26": {
                "all_passed": all_ok,
                "n_checks": len(checks),
                "checks": checks,
                "ref_source": "w26b02_q67_71_modelb_30m_results.json" if Q == 71 else "w26b03_q73_79_modelb_30m_results.json",
                "ref_30M_runtime_ms": ref30_runtime_ms,
                "recomputed_30M_runtime_ms": r30["runtime_ms"],
            },
            "runtime_ms_total": q_runtime_ms,
            "runtime_ms_100M": r100["runtime_ms"],
            "stats_30M": r30["stats"],
            "stats_100M": r100["stats"],
            "n_d_odd_c1_100M": r100["n_d_odd_c1"],
            "n_d_odd_c2_100M": r100["n_d_odd_c2"],
            "n_std_classes_c1_100M": r100["n_std_classes_c1"],
            "n_std_classes_c2_100M": r100["n_std_classes_c2"],
            "vq_analysis_100M": r100["vq_analysis"],
            "m2_decomposition_100M": {
                "qw_rho_hi": pack_S(qw_rho_hi_S, None, 8),
                "corr_pos_gcd_c1_lo": pack_S(r100["corr_c1_lo_S"], None, 8),
                "corr_pos_gcd_c2_lo": pack_S(r100["corr_c2_lo_S"], None, 8),
                "cross_c1c2_hi": pack_S(r100["cross_c1c2_hi_S"], None, 8),
                "corr_pos_gcd_modelb_lo": pack_S(r100["corr_pg_lo_S"], None, 8),
                "d2p_gain_over_w21_5M": pack_S(r100["corr_pg_lo_S"] - w21_corr_pg_lo_S, None, 8),
                "q_pg_hi_pre_sxs": pack_S(r100["q_pg_hi_S"], None, 8),
                "comb_mb_all_save_lo": pack_S(sxs100["comb_mb_all_save_lo_S"], None, 8),
                "comb_dp1_all_save_lo": pack_S(sxs100["comb_dp1_all_save_lo_S"], None, 8),
                "diag_gen_mb_lo": pack_S(sxs100["diag_gen_mb_lo_S"], None, 8),
                "diag_mb_aff_hi": pack_S(sxs100["diag_mb_aff_hi_S"], None, 8),
                "diag_dp1_aff_hi": pack_S(sxs100["diag_dp1_aff_hi_S"], None, 8),
                "diag_dp1_rho_lo": pack_S(sxs100["diag_dp1_rho_lo_S"], None, 8),
                "diag_dp1_unif_lo": pack_S(sxs100["diag_dp1_unif_lo_S"], None, 8),
                "off_gen_mb_lo": pack_S(sxs100["off_gen_mb_lo_S"], None, 8),
                "off_mb_hi": pack_S(sxs100["off_mb_hi_S"], None, 8),
                "off_dp1_hi": pack_S(sxs100["off_dp1_hi_S"], None, 8),
                "off_mult_dp1_hi": pack_S(sxs100["off_mult_dp1_hi_S"], None, 8),
                "off_mult_excess_dp1_hi": pack_S(sxs100["off_mult_excess_dp1_hi_S"], None, 8),
                "m2_exact_full_diag_sub": pack_S(r100["m2_exact_full_diag_sub_S"], r30["m2_exact_full_diag_sub_S"], 8),
                "tail_rem_e_gt_cutoff_plus_d2rem": pack_S(r100["tail_rem_S"], r30["tail_rem_S"], 8),
                "n_off_pairs_dp1_aff_wins": sxs100["n_off_pairs_dp1_aff_wins"],
                "n_off_pairs_dp1_rho_wins": sxs100["n_off_pairs_dp1_rho_wins"],
                "n_off_pairs_dir_imp": sxs100["n_off_pairs_dir_imp"],
                "n_off_pairs_wp_excess": sxs100["n_off_pairs_wp_excess"],
            },
            "bounds_30M": r30["bounds"],
            "bounds_100M": r100["bounds"],
            "marginal_saving_vs_30M": {
                "n_surv_30M": r30["stats"]["n_surv"],
                "n_surv_100M": r100["stats"]["n_surv"],
                "n_surv_added": r100["stats"]["n_surv"] - r30["stats"]["n_surv"],
                "tail_rem_30M": pack_S(r30["tail_rem_S"], None, 8),
                "tail_rem_100M": pack_S(r100["tail_rem_S"], r30["tail_rem_S"], 8),
                "M2_eff_30M": pack_S(r30["m2_exact_full_diag_sub_S"], None, 8),
                "M2_eff_100M": pack_S(r100["m2_exact_full_diag_sub_S"], r30["m2_exact_full_diag_sub_S"], 8),
                "Ip_30M": pack_S(ip_30_S, None, 12),
                "Ip_100M": pack_S(ip_100_S, ip_30_S, 12),
                "wp_diag_only_mb_30M": pack_S(wp_do_30_S, None, 12),
                "wp_diag_only_mb_100M": pack_S(wp_do_100_S, wp_do_30_S, 12),
                "wp_mb_diag_plus_off_dp1_30M": pack_S(wp_mb_30_S, None, 12),
                "wp_mb_diag_plus_off_dp1_100M": pack_S(wp_mb_100_S, wp_mb_30_S, 12),
                "wp_dp1_diag_plus_off_30M": pack_S(wp_dp1_30_S, None, 12),
                "wp_dp1_diag_plus_off_100M": pack_S(wp_dp1_100_S, wp_dp1_30_S, 12),
            },
        }

    if single_q is not None:
        part_path = os.path.join(work_dir, f"w28b03_partial_q{single_q}.json")
        with open(part_path, "w", encoding="utf-8") as fh:
            json.dump(results_by_q[str(single_q)], fh, indent=2)
        print(f"SAVED PARTIAL: {part_path} ({results_by_q[str(single_q)]['runtime_ms_total']} ms)", flush=True)
        return

    # Combined totals for {71, 73, 79}
    tot_w24_S = sum(int(results_by_q[str(q)]["w24a04_modelb_ref"]["exact_S"]) for q in QS)
    tot_w21_S = sum(int(results_by_q[str(q)]["w21a02_modelb_ref"]["exact_S"]) for q in QS)
    tot_n_surv_30 = sum(int(results_by_q[str(q)]["stats_30M"]["n_surv"]) for q in QS)
    tot_n_surv_100 = sum(int(results_by_q[str(q)]["stats_100M"]["n_surv"]) for q in QS)
    tot_tail_30_S = sum(int(results_by_q[str(q)]["marginal_saving_vs_30M"]["tail_rem_30M"]["exact_S"]) for q in QS)
    tot_tail_100_S = sum(int(results_by_q[str(q)]["marginal_saving_vs_30M"]["tail_rem_100M"]["exact_S"]) for q in QS)

    tot_ip_30_S = sum(int(results_by_q[str(q)]["marginal_saving_vs_30M"]["Ip_30M"]["exact_S"]) for q in QS)
    tot_ip_100_S = sum(int(results_by_q[str(q)]["marginal_saving_vs_30M"]["Ip_100M"]["exact_S"]) for q in QS)

    tot_wp_do_30_S = sum(int(results_by_q[str(q)]["marginal_saving_vs_30M"]["wp_diag_only_mb_30M"]["exact_S"]) for q in QS)
    tot_wp_do_100_S = sum(int(results_by_q[str(q)]["marginal_saving_vs_30M"]["wp_diag_only_mb_100M"]["exact_S"]) for q in QS)

    tot_wp_mb_30_S = sum(int(results_by_q[str(q)]["marginal_saving_vs_30M"]["wp_mb_diag_plus_off_dp1_30M"]["exact_S"]) for q in QS)
    tot_wp_mb_100_S = sum(int(results_by_q[str(q)]["marginal_saving_vs_30M"]["wp_mb_diag_plus_off_dp1_100M"]["exact_S"]) for q in QS)

    tot_wp_dp1_30_S = sum(int(results_by_q[str(q)]["marginal_saving_vs_30M"]["wp_dp1_diag_plus_off_30M"]["exact_S"]) for q in QS)
    tot_wp_dp1_100_S = sum(int(results_by_q[str(q)]["marginal_saving_vs_30M"]["wp_dp1_diag_plus_off_100M"]["exact_S"]) for q in QS)

    combined = {
        "qs": list(QS),
        "w24a04_modelb_total": pack_S(tot_w24_S, None, 12),
        "w21a02_modelb_total": pack_S(tot_w21_S, None, 12),
        "n_surv_30M": tot_n_surv_30,
        "n_surv_100M": tot_n_surv_100,
        "n_surv_added": tot_n_surv_100 - tot_n_surv_30,
        "tail_rem_30M_total": pack_S(tot_tail_30_S, None, 8),
        "tail_rem_100M_total": pack_S(tot_tail_100_S, tot_tail_30_S, 8),
        "Ip": {
            "total_30M": pack_S(tot_ip_30_S, tot_w24_S, 12),
            "total_100M": pack_S(tot_ip_100_S, tot_w24_S, 12),
            "marginal_100M_minus_30M": pack_S(tot_ip_100_S - tot_ip_30_S, None, 12),
            "pct_vs_30M": fmt_pct_num(tot_ip_100_S - tot_ip_30_S, tot_ip_30_S, 4),
            "pct_vs_W24A04": fmt_pct_num(tot_ip_100_S - tot_w24_S, tot_w24_S, 4),
        },
        "wp_diag_only_mb": {
            "total_30M": pack_S(tot_wp_do_30_S, tot_w24_S, 12),
            "total_100M": pack_S(tot_wp_do_100_S, tot_w24_S, 12),
            "marginal_100M_minus_30M": pack_S(tot_wp_do_100_S - tot_wp_do_30_S, None, 12),
            "pct_vs_30M": fmt_pct_num(tot_wp_do_100_S - tot_wp_do_30_S, tot_wp_do_30_S, 4),
            "pct_vs_W24A04": fmt_pct_num(tot_wp_do_100_S - tot_w24_S, tot_w24_S, 4),
        },
        "wp_mb_diag_plus_off_dp1": {
            "total_30M": pack_S(tot_wp_mb_30_S, tot_w24_S, 12),
            "total_100M": pack_S(tot_wp_mb_100_S, tot_w24_S, 12),
            "marginal_100M_minus_30M": pack_S(tot_wp_mb_100_S - tot_wp_mb_30_S, None, 12),
            "pct_vs_30M": fmt_pct_num(tot_wp_mb_100_S - tot_wp_mb_30_S, tot_wp_mb_30_S, 4),
            "pct_vs_W24A04": fmt_pct_num(tot_wp_mb_100_S - tot_w24_S, tot_w24_S, 4),
        },
        "wp_dp1_diag_plus_off": {
            "total_30M": pack_S(tot_wp_dp1_30_S, tot_w24_S, 12),
            "total_100M": pack_S(tot_wp_dp1_100_S, tot_w24_S, 12),
            "marginal_100M_minus_30M": pack_S(tot_wp_dp1_100_S - tot_wp_dp1_30_S, None, 12),
            "pct_vs_30M": fmt_pct_num(tot_wp_dp1_100_S - tot_wp_dp1_30_S, tot_wp_dp1_30_S, 4),
            "pct_vs_W24A04": fmt_pct_num(tot_wp_dp1_100_S - tot_w24_S, tot_w24_S, 4),
        },
    }

    total_ms = (
        sum(int(results_by_q[str(q)]["runtime_ms_total"]) for q in QS)
        if merge_only
        else int((perf_counter() - t_start) * 1000)
    )
    out_json = os.path.join(work_dir, "w28b03_q71_73_79_modelb_100m_results.json")

    payload = {
        "wave": "28B-03",
        "title": "Model B-native 100M Cutoff Extension for q=71, 73, 79",
        "arithmetic": "Exact int / fractions.Fraction only (S = 10^24, 0 floats, python3 -O, 0 bare asserts)",
        "total_runtime_ms": total_ms,
        "scale_S": str(S),
        "parameters": {
            "qs": list(QS),
            "cutoff_30m": CUTOFF_30M,
            "cutoff_100m": CUTOFF_100M,
            "d_prior_joint_5_7": frac_str(D_PRIOR),
            "D0": frac_str(D0),
            "delta": frac_str(DELTA),
            "M_wheel": M_WHEEL,
            "d_max": DMAX,
            "mr_bases": list(MR_BASES),
            "mr_limit": str(MR_LIMIT),
            "mode": "dp1_all_sxs_exact_full_diag_sub",
        },
        "inputs_sha256": {
            "w26b02_q67_71_modelb_30m_results.json": sha256_file(W26B02_JSON),
            "w26b03_q73_79_modelb_30m_results.json": sha256_file(W26B03_JSON),
            "w24a04_full_ledger_compatibility_results.json": sha256_file(W24A04_JSON),
            "w21a02_modelb_heavy16_results.json": sha256_file(W21A02_JSON),
            "w28b03_q71_73_79_modelb_100m.py": sha256_file(script_path),
        },
        "combined_q71_73_79": combined,
        "results": results_by_q,
    }

    with open(out_json, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)
    json_sha = sha256_file(out_json)

    print("\n" + "=" * 104)
    print(f"COMBINED {{71, 73, 79}}:")
    print(f"  W24A-04 Model B : {dec_S(tot_w24_S, 12)} ({tot_w24_S})")
    print(f"  n_surv          : 30M={tot_n_surv_30:,d} -> 100M={tot_n_surv_100:,d} (+{tot_n_surv_100 - tot_n_surv_30:,d})")
    print(f"  tail_rem        : 30M={dec_S(tot_tail_30_S, 8)} -> 100M={dec_S(tot_tail_100_S, 8)} ({fmt_pct_num(tot_tail_100_S - tot_tail_30_S, tot_tail_30_S, 4)})")
    print(f"  I_p             : 30M={dec_S(tot_ip_30_S, 12)} -> 100M={dec_S(tot_ip_100_S, 12)} | marginal={dec_S(tot_ip_100_S - tot_ip_30_S, 12)} ({combined['Ip']['pct_vs_30M']} vs 30M, {combined['Ip']['pct_vs_W24A04']} vs W24A-04)")
    print(f"  w_p(mb_diag+off): 30M={dec_S(tot_wp_mb_30_S, 12)} -> 100M={dec_S(tot_wp_mb_100_S, 12)} | marginal={dec_S(tot_wp_mb_100_S - tot_wp_mb_30_S, 12)} ({combined['wp_mb_diag_plus_off_dp1']['pct_vs_30M']} vs 30M, {combined['wp_mb_diag_plus_off_dp1']['pct_vs_W24A04']} vs W24A-04)")
    print(f"  w_p(dp1_d+off)  : 30M={dec_S(tot_wp_dp1_30_S, 12)} -> 100M={dec_S(tot_wp_dp1_100_S, 12)} | marginal={dec_S(tot_wp_dp1_100_S - tot_wp_dp1_30_S, 12)} ({combined['wp_dp1_diag_plus_off']['pct_vs_30M']} vs 30M, {combined['wp_dp1_diag_plus_off']['pct_vs_W24A04']} vs W24A-04)")
    print("=" * 104)
    print(f"SAVED: {out_json}")
    print(f"SHA256(script): {payload['inputs_sha256']['w28b03_q71_73_79_modelb_100m.py']}")
    print(f"SHA256(json)  : {json_sha}")
    print(f"TOTAL RUNTIME : {total_ms} ms ({total_ms / 1000:.2f}s)")
    print("=" * 104)


if __name__ == "__main__":
    main()
