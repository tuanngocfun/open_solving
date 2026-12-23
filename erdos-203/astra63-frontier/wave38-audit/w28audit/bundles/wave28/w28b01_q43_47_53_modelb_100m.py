#!/usr/bin/env python3
"""Wave 28B-01: Model B-native 100M Cutoff Extension for q = 43, 47, 53.

Pure exact int / fractions.Fraction arithmetic (0 floats, 0 bare asserts, python3 -O ready).
Joint D_{5,7} = 20/17 (Model B), deterministic Miller-Rabin (bases 2..37, exact for n < 3.317e24),
and `dp1_all_sxs_exact_full_diag_sub`.

References:
  - q=43 30M: /working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/wave26_bundle/w26a02_q43_modelb_30m_results.json
  - q=47 30M: /working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/wave26_bundle/w26a03_q47_modelb_30m_results.json
  - q=53 30M: /working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/wave26_bundle/w26a04_q53_modelb_30m_results.json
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

WAVE26_DIR = "/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/wave26_bundle"
W26_REF_JSONS = {
    43: os.path.join(WAVE26_DIR, "w26a02_q43_modelb_30m_results.json"),
    47: os.path.join(WAVE26_DIR, "w26a03_q47_modelb_30m_results.json"),
    53: os.path.join(WAVE26_DIR, "w26a04_q53_modelb_30m_results.json"),
}

for _p in (W17_DIR, W15B03_DIR, W21A02_DIR):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import w17a01_heavy16_m385 as w17
import w15b03_heavy16 as h16
import w15b03_affine_intersections as aff
import w21a02_modelb_heavy16 as mb

# ---------- Pinned Schedule Constants (exact int / Fraction only) ----------
QS = (43, 47, 53)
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


def compute_vq_excess_w26_diag_only(q, survivors, rho_map):
    """Exact Wave 26 diag-only v_q >= 2 multiset excess (for bit-for-bit parity with w26a02/03/04)."""
    exc_unif = F(0)
    exc_rho = F(0)
    exc_mb = F(0)
    for p, e, i, a, b, fac, odd_w in survivors:
        vq = v_p(e, q)
        if vq >= 2:
            mult = vq * (vq - 1)
            e_no_q = e // (q ** vq)
            p_unif = F(1, e_no_q * (q ** (2 * vq)))
            rho_g = rho_map[(min(a, 4), min(b, 2))]
            exc_unif += mult * p_unif
            exc_rho += mult * rho_g * p_unif
            exc_mb += mult * rho_g * odd_w * p_unif
    return exc_unif, exc_rho, exc_mb


def compute_sxs_modelb_dp1_exact_fast(q, survivors, rho_map, alpha_cache, h2_cache, h3_cache):
    """Exact S=10^24 Model B S x S computation (zero floats, mathematically identical to W26A/W27C-03)."""
    rho_int = {k: (v.numerator, v.denominator) for k, v in rho_map.items()}
    q_pows = [q ** v for v in range(32)]
    p2_pows = [1 << k for k in range(44)]
    p3_pows = [3 ** k for k in range(32)]
    dp_num_tab = [20 ** k for k in range(25)]
    dp_den_tab = [17 ** k for k in range(25)]
    mb_num_diag_tab = [d * S for d in dp_num_tab]
    mb_num_off_tab = [d * (2 * S) for d in dp_num_tab]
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
        odd_dict = {}
        vq = v_p(e, q)
        d = e // q
        d_odd_no_q = 1
        has_57 = False
        n_ge11 = 0
        mask = 0
        odd_list = []
        for r, rv in fac:
            if r >= 5:
                rp = rpow(r, rv)
                d_odd_no_q *= rp
                if r == 5 or r == 7:
                    has_57 = True
                else:
                    n_ge11 += 1
                mask |= (1 << r)
                g_a, g_b, m_a = mb.get_direction_at_prime_power(p, e, r, rv)
                odd_dict[r] = (rv, g_a, g_b, m_a)
                odd_list.append((r, rv, rp, g_a, g_b, m_a))
        odd_list = tuple(odd_list)
        vq_counts[vq] += 1
        items.append((g2, g3, a, b, odd_dict, odd_list, mask, has_57, n_ge11, vq, d, d_odd_no_q))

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

    # Precompute (rn, rd_den23, tail_den) for all (A, B_exp) pairs
    max_a = max((it[2] for it in items), default=0)
    max_b = max((it[3] for it in items), default=0)
    ab_tab = [[None] * (max_b + 1) for _ in range(max_a + 1)]
    for aa in range(max_a + 1):
        ca = aa if aa < 4 else 4
        t2 = p2_pows[aa - 4 if aa > 4 else 0]
        p2a = p2_pows[aa]
        for bb in range(max_b + 1):
            cb = bb if bb < 2 else 2
            rn, rd = rho_int[(ca, cb)]
            den23 = p2a * p3_pows[bb]
            tail_den = t2 * p3_pows[bb - 2 if bb > 2 else 0]
            ab_tab[aa][bb] = (rn, rd * den23, den23, tail_den)

    # Exact v_q(v_q - 1) diagonal excess on all v_q >= 2 survivors in head (W25A-03 / W27C-03 formula)
    exc_unif_by_vq = defaultdict(F)
    exc_surv_D0_by_vq = defaultdict(F)
    exc_surv_tight_by_vq = defaultdict(F)

    for it in items:
        g2, g3, a, b, odd_dict, odd_list, mask, has_57, n_ge11, vq, d, d_odd_no_q = it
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
    tot_off_mult_dp1_hi = 0
    tot_off_mult_excess_dp1_hi = 0

    head_diag_vq_exc_2d_dp1_hi = 0
    head_off_vq_exc_2d_dp1_hi = 0

    n_off_pairs_dp1_aff_wins = 0
    n_off_pairs_dp1_rho_wins = 0
    n_off_pairs_dir_imp = 0

    _gcd = gcd
    _S = S
    _TWO_S = 2 * S
    _ab_tab = ab_tab
    _q_pows = q_pows
    _dp_den_tab = dp_den_tab
    _mb_num_diag_tab = mb_num_diag_tab
    _mb_num_off_tab = mb_num_off_tab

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
                _, _, a1, b1, od1, ol1, m1, h57_1, ng11_1, vq1, _, dodd1 = lst1[ii]
                j_start = ii if same_grp else 0
                for jj in range(j_start, n2):
                    _, _, a2, b2, od2, ol2, m2, h57_2, ng11_2, vq2, _, dodd2 = lst_other[jj]
                    is_diag = same_grp and (ii == jj)
                    mult = 1 if is_diag else 2

                    A = a1 if a1 >= a2 else a2
                    B_exp = b1 if b1 >= b2 else b2
                    rn, rd_den23, den23, tail_den = _ab_tab[A][B_exp]
                    aff_den = aff_base_den * tail_den

                    den_odd = _q_pows[vq1 + vq2]
                    rat_num = 1
                    rat_den = 1
                    if not (m1 or m2):
                        n_mb_d = 0
                    elif not (m1 & m2):
                        den_odd *= dodd1 * dodd2
                        n_mb_d = (1 if (h57_1 or h57_2) else 0) + ng11_1 + ng11_2
                    else:
                        den_odd *= dodd1 * dodd2
                        n_mb_d = (1 if (h57_1 or h57_2) else 0) + ng11_1 + ng11_2
                        common = m1 & m2
                        for r, vx, rx, g_a, g_b, m_a in ol1:
                            if common & (1 << r):
                                vy, h_a, h_b, m_b = od2[r]
                                mn = vx if vx <= vy else vy
                                den_odd //= rpow(r, mn)
                                if r != 5 and r != 7:
                                    n_mb_d -= 1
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
                        mb_num_S = _mb_num_diag_tab[n_mb_d] if is_diag else _mb_num_off_tab[n_mb_d]
                        mb_den = _dp_den_tab[n_mb_d] * den_odd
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
        "off_mult_dp1_hi_S": tot_off_mult_dp1_hi,
        "off_mult_excess_dp1_hi_S": tot_off_mult_excess_dp1_hi,
        "head_diag_vq_exc_2d_dp1_hi_S": head_diag_vq_exc_2d_dp1_hi,
        "head_off_vq_exc_2d_dp1_hi_S": head_off_vq_exc_2d_dp1_hi,
        "n_off_pairs_dp1_aff_wins": n_off_pairs_dp1_aff_wins,
        "n_off_pairs_dp1_rho_wins": n_off_pairs_dp1_rho_wins,
        "n_off_pairs_dir_imp": n_off_pairs_dir_imp,
        "vq_diag_excess": {
            "total_vq_vq_minus_1_unif": tot_exc_unif,
            "total_vq_vq_minus_1_D0": tot_exc_D0,
            "total_vq_vq_minus_1_tight": tot_exc_tight,
        },
    }


def eval_bound(m2_S, extra_e2_S, half_q2, C2, mb_ref_S):
    e2_fr = half_q2 * F(m2_S, S) + F(extra_e2_S, S)
    e2_ceil_S = mb.ceil_S_frac(e2_fr)
    chg_fr = C2 * e2_fr
    chg_ceil_S = mb.ceil_S_frac(chg_fr)
    return {
        "M2_eff": pack_S(m2_S, None, 8),
        "extra_e2_S": str(extra_e2_S),
        "extra_e2_dec6": mb.fmt_dec_S(extra_e2_S, S, 6),
        "E_e2_upper": pack_S(e2_ceil_S, None, 6),
        "C2_E_e2_upper": pack_S(chg_ceil_S, mb_ref_S, 6),
        "C2_E_e2_dec12": dec_S(chg_ceil_S, 12),
        "beats_W24A04_ModelB": bool(chg_ceil_S < mb_ref_S),
    }


def run_cutoff(Q, cutoff, prior_ps, qw_rho_hi_S, w21_corr_pg_lo_S, mb_ref_S, half_q2, C2,
               psi, pref_unpacked, lam_mat, rho_map, alpha_cache, h2_cache, h3_cache):
    t0 = perf_counter()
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
    t_d2 = perf_counter()
    cross_c1c2_hi_S = mb.compute_cross_c1c2_hi_S(bad_c1_by_um, bad_c2_by_um, rho_map)
    t_cross = perf_counter()
    corr_pg_lo_S = corr_pg_raw_lo_S - cross_c1c2_hi_S
    need(corr_pg_lo_S >= 0, f"q={Q} cutoff={cutoff}: corr_pg_lo_S < 0")

    sxs = compute_sxs_modelb_dp1_exact_fast(Q, survivors, rho_map, alpha_cache, h2_cache, h3_cache)
    t_sxs = perf_counter()

    q_pg_hi_S = qw_rho_hi_S - corr_pg_lo_S
    need(q_pg_hi_S >= 0, f"q={Q} cutoff={cutoff}: q_pg_hi_S < 0")
    m2_mb_rule_S = q_pg_hi_S - sxs["comb_mb_all_save_lo_S"]
    m2_dp1_rule_S = q_pg_hi_S - sxs["comb_dp1_all_save_lo_S"]
    m2_exact_full_diag_sub_S = q_pg_hi_S - sxs["diag_gen_mb_lo_S"] - (sxs["off_gen_mb_lo_S"] - sxs["off_dp1_hi_S"])
    need(m2_exact_full_diag_sub_S >= 0, f"q={Q} cutoff={cutoff}: m2_exact_full_diag_sub_S < 0")
    tail_rem_S = m2_exact_full_diag_sub_S - sxs["off_dp1_hi_S"]
    need(tail_rem_S >= 0, f"q={Q} cutoff={cutoff}: tail_rem_S < 0")

    # Wave 26 diag-only multiset excess (exact parity with w26a02/03/04)
    _, _, exc_mb_w26_fr = compute_vq_excess_w26_diag_only(Q, survivors, rho_map)
    exc_mb_w26_ceil_S = mb.ceil_S_frac(exc_mb_w26_fr)
    m2_wp_w26_diag_only_S = m2_exact_full_diag_sub_S + exc_mb_w26_ceil_S

    # Wave 27 multiset excess terms on e <= cutoff head
    exc_d = sxs["vq_diag_excess"]
    e2_diag_exc_D0_S = mb.ceil_S_frac(exc_d["total_vq_vq_minus_1_D0"] / 2)
    e2_diag_exc_tight_S = mb.ceil_S_frac(exc_d["total_vq_vq_minus_1_tight"] / 2)
    e2_off_mult_exc_S = mb.ceil_S_frac(half_q2 * F(sxs["off_mult_excess_dp1_hi_S"], S))
    e2_full_mult_exc_tight_S = e2_diag_exc_tight_S + e2_off_mult_exc_S
    e2_full_mult_exc_D0_S = e2_diag_exc_D0_S + e2_off_mult_exc_S
    e2_head_2d_dp1_exc_S = mb.ceil_S_frac(
        half_q2 * F(sxs["head_diag_vq_exc_2d_dp1_hi_S"] + sxs["head_off_vq_exc_2d_dp1_hi_S"], S)
    )

    bounds = {
        "Ip_mb_rule_no_diag": eval_bound(m2_mb_rule_S, 0, half_q2, C2, mb_ref_S),
        "Ip_dp1_all_sxs_no_diag": eval_bound(m2_dp1_rule_S, 0, half_q2, C2, mb_ref_S),
        "Ip_dp1_all_sxs_exact_full_diag_sub": eval_bound(m2_exact_full_diag_sub_S, 0, half_q2, C2, mb_ref_S),
        "wp_multiset_dp1_exact_full_diag_sub_w26_diag_only": eval_bound(m2_wp_w26_diag_only_S, 0, half_q2, C2, mb_ref_S),
        "wp_full_head_multiset_tight": eval_bound(m2_exact_full_diag_sub_S, e2_full_mult_exc_tight_S, half_q2, C2, mb_ref_S),
        "wp_full_head_multiset_D0": eval_bound(m2_exact_full_diag_sub_S, e2_full_mult_exc_D0_S, half_q2, C2, mb_ref_S),
        "wp_head_2d_dp1_plus_off_dp1": eval_bound(m2_exact_full_diag_sub_S, e2_head_2d_dp1_exc_S, half_q2, C2, mb_ref_S),
    }

    runtime_ms = int((t_sxs - t0) * 1000)
    return {
        "cutoff_e": cutoff,
        "runtime_ms": runtime_ms,
        "phase_ms": {
            "enum_ms": int((t_enum - t0) * 1000),
            "d2_ms": int((t_d2 - t_enum) * 1000),
            "cross_ms": int((t_cross - t_d2) * 1000),
            "sxs_ms": int((t_sxs - t_cross) * 1000),
        },
        "stats": stats,
        "n_d_odd_c1": len(d_c1),
        "n_d_odd_c2": len(d_c2),
        "n_std_classes_c1": n_cls_c1,
        "n_std_classes_c2": n_cls_c2,
        "vq_counts": sxs["vq_counts"],
        "w26_diag_excess_mb_ceil_S": str(exc_mb_w26_ceil_S),
        "m2_decomp_raw": {
            "qw_rho_hi_S": qw_rho_hi_S,
            "corr_c1_lo_S": corr_c1_lo_S,
            "corr_c2_lo_S": corr_c2_lo_S,
            "cross_c1c2_hi_S": cross_c1c2_hi_S,
            "corr_pg_lo_S": corr_pg_lo_S,
            "d2p_gain_over_w21_5M_S": corr_pg_lo_S - w21_corr_pg_lo_S,
            "q_pg_hi_S": q_pg_hi_S,
            "comb_mb_all_save_lo_S": sxs["comb_mb_all_save_lo_S"],
            "comb_dp1_all_save_lo_S": sxs["comb_dp1_all_save_lo_S"],
            "diag_gen_mb_lo_S": sxs["diag_gen_mb_lo_S"],
            "diag_mb_aff_hi_S": sxs["diag_mb_aff_hi_S"],
            "diag_dp1_aff_hi_S": sxs["diag_dp1_aff_hi_S"],
            "diag_dp1_rho_lo_S": sxs["diag_dp1_rho_lo_S"],
            "diag_dp1_unif_lo_S": sxs["diag_dp1_unif_lo_S"],
            "off_gen_mb_lo_S": sxs["off_gen_mb_lo_S"],
            "off_mb_hi_S": sxs["off_mb_hi_S"],
            "off_dp1_hi_S": sxs["off_dp1_hi_S"],
            "off_mult_dp1_hi_S": sxs["off_mult_dp1_hi_S"],
            "off_mult_excess_dp1_hi_S": sxs["off_mult_excess_dp1_hi_S"],
            "m2_exact_full_diag_sub_S": m2_exact_full_diag_sub_S,
            "tail_rem_S": tail_rem_S,
            "n_off_pairs_dp1_aff_wins": sxs["n_off_pairs_dp1_aff_wins"],
            "n_off_pairs_dp1_rho_wins": sxs["n_off_pairs_dp1_rho_wins"],
            "n_off_pairs_dir_imp": sxs["n_off_pairs_dir_imp"],
        },
        "bounds": bounds,
    }


def compute_one_prime(Q, w24a04, w21a02, w26_ref, rho_map, lam_mat, psi, pref_unpacked):
    tq0 = perf_counter()
    print("\n" + "#" * 108)
    print(f"Q = {Q} | STEP 1: 30M BIT-FOR-BIT PARITY CHECK vs WAVE 26, STEP 2: 100M EXTENSION")
    print("#" * 108, flush=True)

    w24_row = next(r for r in w24a04["audit_q11_97_exact_ab_rho"]["rows_q29_97"] if r["q"] == Q)
    w21_row = next(r for r in w21a02["rows"] if r["q"] == Q)
    mb_ref_S = int(w24_row["new_stg_S"])
    qw_rho_hi_S = int(w21_row["modelb_exact_ball_qw_rho_hi_S"])
    w21_corr_pg_lo_S = int(w21_row["corr_pos_gcd_modelb_lo_S"])
    w21_ref_S = int(w21_row["stg_modelb_scf_unif_ceil_S"])
    need(mb_ref_S > 0 and w21_ref_S >= mb_ref_S, f"Unexpected W24A-04 ({mb_ref_S}) vs W21A-02 ({w21_ref_S}) for q={Q}")

    _, _, n2_star, C2 = C_t_lemma(Q, DELTA, 2)
    half_q2 = F(Q * Q, 2)
    prior_ps = [r for r in h16.primes_upto(Q - 1) if r < Q]

    alpha_cache = {}
    h2_cache = {}
    h3_cache = {}

    # Step 1: 30M parity verification against Wave 26
    r30_ref = w26_ref["extended_30M"]
    res30 = run_cutoff(
        Q, CUTOFF_30M, prior_ps, qw_rho_hi_S, w21_corr_pg_lo_S, mb_ref_S, half_q2, C2,
        psi, pref_unpacked, lam_mat, rho_map, alpha_cache, h2_cache, h3_cache,
    )
    m30 = res30["m2_decomp_raw"]
    ref_m30 = r30_ref["m2_decomposition"]
    ref_ip30 = r30_ref["e2_bounds"]["Ip_dp1_all_sxs_exact_full_diag_sub"]
    ref_wp30 = r30_ref["e2_bounds"]["wp_multiset_dp1_exact_full_diag_sub"]

    parity_checks = {
        "stats_n_gen": res30["stats"]["n_gen"] == int(r30_ref["stats"]["n_gen"]),
        "stats_n_adm": res30["stats"]["n_adm"] == int(r30_ref["stats"]["n_adm"]),
        "stats_n_bad": res30["stats"]["n_bad"] == int(r30_ref["stats"]["n_bad"]),
        "stats_n_bad_c1": res30["stats"]["n_bad_c1_coprime35"] == int(r30_ref["stats"]["n_bad_c1_coprime35"]),
        "stats_n_bad_c2": res30["stats"]["n_bad_c2_div5or7"] == int(r30_ref["stats"]["n_bad_c2_div5or7"]),
        "stats_n_surv": res30["stats"]["n_surv"] == int(r30_ref["stats"]["n_surv"]),
        "stats_tail_d_odd_orders": res30["stats"]["tail_d_odd_orders"] == int(r30_ref["stats"]["tail_d_odd_orders"]),
        "corr_c1_lo_S": m30["corr_c1_lo_S"] == int(ref_m30["corr_c1_lo"]["exact_S"]),
        "corr_c2_lo_S": m30["corr_c2_lo_S"] == int(ref_m30["corr_c2_lo"]["exact_S"]),
        "cross_c1c2_hi_S": m30["cross_c1c2_hi_S"] == int(ref_m30["cross_c1c2_hi"]["exact_S"]),
        "corr_pg_lo_S": m30["corr_pg_lo_S"] == int(ref_m30["corr_pg_lo"]["exact_S"]),
        "q_pg_hi_S": m30["q_pg_hi_S"] == int(ref_m30["q_pg_hi_pre_sxs"]["exact_S"]),
        "comb_mb_all_save_lo_S": m30["comb_mb_all_save_lo_S"] == int(ref_m30["comb_mb_all_save_lo"]["exact_S"]),
        "comb_dp1_all_save_lo_S": m30["comb_dp1_all_save_lo_S"] == int(ref_m30["comb_dp1_all_save_lo"]["exact_S"]),
        "diag_gen_mb_lo_S": m30["diag_gen_mb_lo_S"] == int(ref_m30["diag_gen_mb_lo"]["exact_S"]),
        "diag_mb_aff_hi_S": m30["diag_mb_aff_hi_S"] == int(ref_m30["diag_mb_aff_hi"]["exact_S"]),
        "diag_dp1_aff_hi_S": m30["diag_dp1_aff_hi_S"] == int(ref_m30["diag_dp1_aff_hi"]["exact_S"]),
        "off_gen_mb_lo_S": m30["off_gen_mb_lo_S"] == int(ref_m30["off_gen_mb_lo"]["exact_S"]),
        "off_mb_hi_S": m30["off_mb_hi_S"] == int(ref_m30["off_mb_hi"]["exact_S"]),
        "off_dp1_hi_S": m30["off_dp1_hi_S"] == int(ref_m30["off_dp1_hi"]["exact_S"]),
        "tail_rem_S": m30["tail_rem_S"] == int(ref_m30["tail_rem_e_gt_cutoff_plus_d2rem"]["exact_S"]),
        "Ip_M2_eff_S": int(res30["bounds"]["Ip_dp1_all_sxs_exact_full_diag_sub"]["M2_eff"]["exact_S"]) == int(ref_ip30["M2_eff"]["exact_S"]),
        "Ip_ceil_S": int(res30["bounds"]["Ip_dp1_all_sxs_exact_full_diag_sub"]["C2_E_e2_upper"]["exact_S"]) == int(ref_ip30["C2_times_E_e2_ceil_S"]),
        "wp_w26_M2_eff_S": int(res30["bounds"]["wp_multiset_dp1_exact_full_diag_sub_w26_diag_only"]["M2_eff"]["exact_S"]) == int(ref_wp30["M2_eff"]["exact_S"]),
        "wp_w26_ceil_S": int(res30["bounds"]["wp_multiset_dp1_exact_full_diag_sub_w26_diag_only"]["C2_E_e2_upper"]["exact_S"]) == int(ref_wp30["C2_times_E_e2_ceil_S"]),
    }
    all_pass = all(parity_checks.values())
    if not all_pass:
        failed = [k for k, v in parity_checks.items() if not v]
        raise RuntimeError(f"q={Q} 30M parity FAILED on keys: {failed}")
    print(
        f"  [PARITY 30M] q={Q}: {len(parity_checks)}/{len(parity_checks)} EXACT BIT-FOR-BIT PASS "
        f"(n_surv={res30['stats']['n_surv']:,d}, {res30['runtime_ms']} ms)",
        flush=True,
    )

    # Step 2: 100M extension
    res100 = run_cutoff(
        Q, CUTOFF_100M, prior_ps, qw_rho_hi_S, w21_corr_pg_lo_S, mb_ref_S, half_q2, C2,
        psi, pref_unpacked, lam_mat, rho_map, alpha_cache, h2_cache, h3_cache,
    )
    m100 = res100["m2_decomp_raw"]

    ip_30_S = int(res30["bounds"]["Ip_dp1_all_sxs_exact_full_diag_sub"]["C2_E_e2_upper"]["exact_S"])
    ip_100_S = int(res100["bounds"]["Ip_dp1_all_sxs_exact_full_diag_sub"]["C2_E_e2_upper"]["exact_S"])
    wp_w26_30_S = int(res30["bounds"]["wp_multiset_dp1_exact_full_diag_sub_w26_diag_only"]["C2_E_e2_upper"]["exact_S"])
    wp_w26_100_S = int(res100["bounds"]["wp_multiset_dp1_exact_full_diag_sub_w26_diag_only"]["C2_E_e2_upper"]["exact_S"])
    wp_2d_30_S = int(res30["bounds"]["wp_head_2d_dp1_plus_off_dp1"]["C2_E_e2_upper"]["exact_S"])
    wp_2d_100_S = int(res100["bounds"]["wp_head_2d_dp1_plus_off_dp1"]["C2_E_e2_upper"]["exact_S"])
    tail_30_S = m30["tail_rem_S"]
    tail_100_S = m100["tail_rem_S"]
    q_total_ms = int((perf_counter() - tq0) * 1000)

    print(
        f"  [100M ENUM] n_gen={res100['stats']['n_gen']:,d}, n_adm={res100['stats']['n_adm']:,d}, "
        f"n_bad={res100['stats']['n_bad']:,d}, n_surv={res100['stats']['n_surv']:,d} "
        f"(+{res100['stats']['n_surv'] - res30['stats']['n_surv']:,d} vs 30M) "
        f"| phase_ms={res100['phase_ms']}"
    )
    print(
        f"  [TAIL REM]  30M={dec_S(tail_30_S, 8)} -> 100M={dec_S(tail_100_S, 8)} "
        f"| delta={dec_S(tail_100_S - tail_30_S, 8)} ({fmt_pct_num(tail_100_S - tail_30_S, tail_30_S, 4)})"
    )
    print(
        f"  [I_p]       30M={dec_S(ip_30_S, 12)} -> 100M={dec_S(ip_100_S, 12)} "
        f"| delta={dec_S(ip_100_S - ip_30_S, 12)} ({fmt_pct_num(ip_100_S - ip_30_S, ip_30_S, 4)}) "
        f"| vs W24A04={fmt_pct_num(ip_100_S - mb_ref_S, mb_ref_S, 4)}"
    )
    print(
        f"  [w_p W26D]  30M={dec_S(wp_w26_30_S, 12)} -> 100M={dec_S(wp_w26_100_S, 12)} "
        f"| delta={dec_S(wp_w26_100_S - wp_w26_30_S, 12)} ({fmt_pct_num(wp_w26_100_S - wp_w26_30_S, wp_w26_30_S, 4)}) "
        f"| vs W24A04={fmt_pct_num(wp_w26_100_S - mb_ref_S, mb_ref_S, 4)}"
    )
    print(
        f"  [w_p H2D]   30M={dec_S(wp_2d_30_S, 12)} -> 100M={dec_S(wp_2d_100_S, 12)} "
        f"| delta={dec_S(wp_2d_100_S - wp_2d_30_S, 12)} ({fmt_pct_num(wp_2d_100_S - wp_2d_30_S, wp_2d_30_S, 4)}) "
        f"| vs W24A04={fmt_pct_num(wp_2d_100_S - mb_ref_S, mb_ref_S, 4)}"
    )
    print(f"  [TIME]      q={Q} total={q_total_ms / 1000:.2f}s", flush=True)

    return {
        "q": Q,
        "C2": frac_str(C2),
        "n2_star": n2_star,
        "q_total_runtime_ms": q_total_ms,
        "w24a04_modelb_ref": pack_S(mb_ref_S, None, 6),
        "w21a02_modelb_ref": pack_S(w21_ref_S, None, 6),
        "parity_30m_verified": {
            "all_pass": all_pass,
            "num_checks": len(parity_checks),
            "checks": parity_checks,
            "ref_json": W26_REF_JSONS[Q],
            "runtime_ms": res30["runtime_ms"],
            "phase_ms": res30["phase_ms"],
            "stats": res30["stats"],
            "m2_decomposition": {k: pack_S(v, None, 8) if k.endswith("_S") else v for k, v in m30.items()},
            "bounds_30M": res30["bounds"],
        },
        "extended_100m": {
            "cutoff_e": CUTOFF_100M,
            "runtime_ms": res100["runtime_ms"],
            "phase_ms": res100["phase_ms"],
            "stats": res100["stats"],
            "n_d_odd_c1": res100["n_d_odd_c1"],
            "n_d_odd_c2": res100["n_d_odd_c2"],
            "n_std_classes_c1": res100["n_std_classes_c1"],
            "n_std_classes_c2": res100["n_std_classes_c2"],
            "vq_counts": res100["vq_counts"],
            "w26_diag_excess_mb_ceil_S": res100["w26_diag_excess_mb_ceil_S"],
            "m2_decomposition": {k: pack_S(v, None, 8) if k.endswith("_S") else v for k, v in m100.items()},
            "bounds_100M": res100["bounds"],
        },
        "marginal_100m_vs_30m": {
            "n_surv_30M": res30["stats"]["n_surv"],
            "n_surv_100M": res100["stats"]["n_surv"],
            "n_surv_added": res100["stats"]["n_surv"] - res30["stats"]["n_surv"],
            "tail_rem_30M": pack_S(tail_30_S, None, 8),
            "tail_rem_100M": pack_S(tail_100_S, tail_30_S, 8),
            "M2_eff_30M": pack_S(m30["m2_exact_full_diag_sub_S"], None, 8),
            "M2_eff_100M": pack_S(m100["m2_exact_full_diag_sub_S"], m30["m2_exact_full_diag_sub_S"], 8),
            "Ip_30M": pack_S(ip_30_S, None, 6),
            "Ip_100M": pack_S(ip_100_S, ip_30_S, 6),
            "Ip_100M_vs_W24A04": pack_S(ip_100_S, mb_ref_S, 6),
            "wp_w26_diag_only_30M": pack_S(wp_w26_30_S, None, 6),
            "wp_w26_diag_only_100M": pack_S(wp_w26_100_S, wp_w26_30_S, 6),
            "wp_w26_diag_only_100M_vs_W24A04": pack_S(wp_w26_100_S, mb_ref_S, 6),
            "wp_head_2d_30M": pack_S(wp_2d_30_S, None, 6),
            "wp_head_2d_100M": pack_S(wp_2d_100_S, wp_2d_30_S, 6),
            "wp_head_2d_100M_vs_W24A04": pack_S(wp_2d_100_S, mb_ref_S, 6),
        },
    }


def merge_and_save(results_by_q, total_ms, script_path):
    slice_totals = {
        "w24a04_S": 0,
        "Ip_30M_S": 0,
        "Ip_100M_S": 0,
        "wp_w26_diag_only_30M_S": 0,
        "wp_w26_diag_only_100M_S": 0,
        "wp_head_2d_30M_S": 0,
        "wp_head_2d_100M_S": 0,
        "tail_rem_30M_S": 0,
        "tail_rem_100M_S": 0,
        "n_surv_30M": 0,
        "n_surv_100M": 0,
    }
    for Q in QS:
        rq = results_by_q[str(Q)]
        mm = rq["marginal_100m_vs_30m"]
        slice_totals["w24a04_S"] += int(rq["w24a04_modelb_ref"]["exact_S"])
        slice_totals["Ip_30M_S"] += int(mm["Ip_30M"]["exact_S"])
        slice_totals["Ip_100M_S"] += int(mm["Ip_100M"]["exact_S"])
        slice_totals["wp_w26_diag_only_30M_S"] += int(mm["wp_w26_diag_only_30M"]["exact_S"])
        slice_totals["wp_w26_diag_only_100M_S"] += int(mm["wp_w26_diag_only_100M"]["exact_S"])
        slice_totals["wp_head_2d_30M_S"] += int(mm["wp_head_2d_30M"]["exact_S"])
        slice_totals["wp_head_2d_100M_S"] += int(mm["wp_head_2d_100M"]["exact_S"])
        slice_totals["tail_rem_30M_S"] += int(mm["tail_rem_30M"]["exact_S"])
        slice_totals["tail_rem_100M_S"] += int(mm["tail_rem_100M"]["exact_S"])
        slice_totals["n_surv_30M"] += int(mm["n_surv_30M"])
        slice_totals["n_surv_100M"] += int(mm["n_surv_100M"])

    t_w24 = slice_totals["w24a04_S"]
    t_ip30 = slice_totals["Ip_30M_S"]
    t_ip100 = slice_totals["Ip_100M_S"]
    t_wpd30 = slice_totals["wp_w26_diag_only_30M_S"]
    t_wpd100 = slice_totals["wp_w26_diag_only_100M_S"]
    t_wp2d30 = slice_totals["wp_head_2d_30M_S"]
    t_wp2d100 = slice_totals["wp_head_2d_100M_S"]
    t_tail30 = slice_totals["tail_rem_30M_S"]
    t_tail100 = slice_totals["tail_rem_100M_S"]

    combined_slice = {
        "primes": list(QS),
        "n_surv_30M": slice_totals["n_surv_30M"],
        "n_surv_100M": slice_totals["n_surv_100M"],
        "n_surv_added": slice_totals["n_surv_100M"] - slice_totals["n_surv_30M"],
        "w24a04_modelb_total": pack_S(t_w24, None, 6),
        "tail_rem_30M": pack_S(t_tail30, None, 8),
        "tail_rem_100M": pack_S(t_tail100, t_tail30, 8),
        "Ip_30M": pack_S(t_ip30, t_w24, 6),
        "Ip_100M": pack_S(t_ip100, t_ip30, 6),
        "Ip_100M_vs_W24A04": pack_S(t_ip100, t_w24, 6),
        "wp_w26_diag_only_30M": pack_S(t_wpd30, t_w24, 6),
        "wp_w26_diag_only_100M": pack_S(t_wpd100, t_wpd30, 6),
        "wp_w26_diag_only_100M_vs_W24A04": pack_S(t_wpd100, t_w24, 6),
        "wp_head_2d_30M": pack_S(t_wp2d30, t_w24, 6),
        "wp_head_2d_100M": pack_S(t_wp2d100, t_wp2d30, 6),
        "wp_head_2d_100M_vs_W24A04": pack_S(t_wp2d100, t_w24, 6),
    }

    out_json = os.path.join(os.path.dirname(script_path), "w28b01_q43_47_53_modelb_100m_results.json")
    payload = {
        "wave": "28B-01",
        "title": "Model B-native 100M Cutoff Extension for q = 43, 47, 53",
        "arithmetic": "Exact int / fractions.Fraction only (0 floats, python3 -O, 0 bare asserts)",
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
            "w26a02_q43_modelb_30m_results.json": sha256_file(W26_REF_JSONS[43]),
            "w26a03_q47_modelb_30m_results.json": sha256_file(W26_REF_JSONS[47]),
            "w26a04_q53_modelb_30m_results.json": sha256_file(W26_REF_JSONS[53]),
            "w28b01_q43_47_53_modelb_100m.py": sha256_file(script_path),
        },
        "combined_track_b_slice_43_47_53": combined_slice,
        "results": results_by_q,
    }

    with open(out_json, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)
    json_sha = sha256_file(out_json)

    print("\n" + "=" * 108)
    print("COMBINED TRACK B SLICE {43, 47, 53}:")
    print(f"  n_surv: {slice_totals['n_surv_30M']:,d} -> {slice_totals['n_surv_100M']:,d} (+{slice_totals['n_surv_100M'] - slice_totals['n_surv_30M']:,d})")
    print(f"  tail_rem: {dec_S(t_tail30, 8)} -> {dec_S(t_tail100, 8)} ({fmt_pct_num(t_tail100 - t_tail30, t_tail30, 4)})")
    print(f"  W24A-04: {dec_S(t_w24, 6)} ({t_w24})")
    print(f"  I_p 30M -> 100M: {dec_S(t_ip30, 6)} -> {dec_S(t_ip100, 6)} | marginal={dec_S(t_ip100 - t_ip30, 6)} ({fmt_pct_num(t_ip100 - t_ip30, t_ip30, 4)}) | vs W24A04={fmt_pct_num(t_ip100 - t_w24, t_w24, 4)}")
    print(f"  w_p (W26 diag-only) 30M -> 100M: {dec_S(t_wpd30, 6)} -> {dec_S(t_wpd100, 6)} | marginal={dec_S(t_wpd100 - t_wpd30, 6)} ({fmt_pct_num(t_wpd100 - t_wpd30, t_wpd30, 4)}) | vs W24A04={fmt_pct_num(t_wpd100 - t_w24, t_w24, 4)}")
    print(f"  w_p (head 2D diag+off) 30M -> 100M: {dec_S(t_wp2d30, 6)} -> {dec_S(t_wp2d100, 6)} | marginal={dec_S(t_wp2d100 - t_wp2d30, 6)} ({fmt_pct_num(t_wp2d100 - t_wp2d30, t_wp2d30, 4)}) | vs W24A04={fmt_pct_num(t_wp2d100 - t_w24, t_w24, 4)}")
    print(f"SAVED: {out_json}")
    print(f"SHA256(script): {payload['inputs_sha256']['w28b01_q43_47_53_modelb_100m.py']}")
    print(f"SHA256(json)  : {json_sha}")
    print(f"TOTAL RUNTIME : {total_ms} ms ({total_ms / 1000:.2f}s)")
    print("=" * 108)


def finalize_prime(Q, res30, res100, w24a04, w21a02, w26_ref):
    w24_row = next(r for r in w24a04["audit_q11_97_exact_ab_rho"]["rows_q29_97"] if r["q"] == Q)
    w21_row = next(r for r in w21a02["rows"] if r["q"] == Q)
    mb_ref_S = int(w24_row["new_stg_S"])
    w21_ref_S = int(w21_row["stg_modelb_scf_unif_ceil_S"])
    _, _, n2_star, C2 = C_t_lemma(Q, DELTA, 2)

    r30_ref = w26_ref["extended_30M"]
    m30 = res30["m2_decomp_raw"]
    m100 = res100["m2_decomp_raw"]
    ref_m30 = r30_ref["m2_decomposition"]
    ref_ip30 = r30_ref["e2_bounds"]["Ip_dp1_all_sxs_exact_full_diag_sub"]
    ref_wp30 = r30_ref["e2_bounds"]["wp_multiset_dp1_exact_full_diag_sub"]

    parity_checks = {
        "stats_n_gen": res30["stats"]["n_gen"] == int(r30_ref["stats"]["n_gen"]),
        "stats_n_adm": res30["stats"]["n_adm"] == int(r30_ref["stats"]["n_adm"]),
        "stats_n_bad": res30["stats"]["n_bad"] == int(r30_ref["stats"]["n_bad"]),
        "stats_n_bad_c1": res30["stats"]["n_bad_c1_coprime35"] == int(r30_ref["stats"]["n_bad_c1_coprime35"]),
        "stats_n_bad_c2": res30["stats"]["n_bad_c2_div5or7"] == int(r30_ref["stats"]["n_bad_c2_div5or7"]),
        "stats_n_surv": res30["stats"]["n_surv"] == int(r30_ref["stats"]["n_surv"]),
        "stats_tail_d_odd_orders": res30["stats"]["tail_d_odd_orders"] == int(r30_ref["stats"]["tail_d_odd_orders"]),
        "corr_c1_lo_S": m30["corr_c1_lo_S"] == int(ref_m30["corr_c1_lo"]["exact_S"]),
        "corr_c2_lo_S": m30["corr_c2_lo_S"] == int(ref_m30["corr_c2_lo"]["exact_S"]),
        "cross_c1c2_hi_S": m30["cross_c1c2_hi_S"] == int(ref_m30["cross_c1c2_hi"]["exact_S"]),
        "corr_pg_lo_S": m30["corr_pg_lo_S"] == int(ref_m30["corr_pg_lo"]["exact_S"]),
        "q_pg_hi_S": m30["q_pg_hi_S"] == int(ref_m30["q_pg_hi_pre_sxs"]["exact_S"]),
        "comb_mb_all_save_lo_S": m30["comb_mb_all_save_lo_S"] == int(ref_m30["comb_mb_all_save_lo"]["exact_S"]),
        "comb_dp1_all_save_lo_S": m30["comb_dp1_all_save_lo_S"] == int(ref_m30["comb_dp1_all_save_lo"]["exact_S"]),
        "diag_gen_mb_lo_S": m30["diag_gen_mb_lo_S"] == int(ref_m30["diag_gen_mb_lo"]["exact_S"]),
        "diag_mb_aff_hi_S": m30["diag_mb_aff_hi_S"] == int(ref_m30["diag_mb_aff_hi"]["exact_S"]),
        "diag_dp1_aff_hi_S": m30["diag_dp1_aff_hi_S"] == int(ref_m30["diag_dp1_aff_hi"]["exact_S"]),
        "off_gen_mb_lo_S": m30["off_gen_mb_lo_S"] == int(ref_m30["off_gen_mb_lo"]["exact_S"]),
        "off_mb_hi_S": m30["off_mb_hi_S"] == int(ref_m30["off_mb_hi"]["exact_S"]),
        "off_dp1_hi_S": m30["off_dp1_hi_S"] == int(ref_m30["off_dp1_hi"]["exact_S"]),
        "tail_rem_S": m30["tail_rem_S"] == int(ref_m30["tail_rem_e_gt_cutoff_plus_d2rem"]["exact_S"]),
        "Ip_M2_eff_S": int(res30["bounds"]["Ip_dp1_all_sxs_exact_full_diag_sub"]["M2_eff"]["exact_S"]) == int(ref_ip30["M2_eff"]["exact_S"]),
        "Ip_ceil_S": int(res30["bounds"]["Ip_dp1_all_sxs_exact_full_diag_sub"]["C2_E_e2_upper"]["exact_S"]) == int(ref_ip30["C2_times_E_e2_ceil_S"]),
        "wp_w26_M2_eff_S": int(res30["bounds"]["wp_multiset_dp1_exact_full_diag_sub_w26_diag_only"]["M2_eff"]["exact_S"]) == int(ref_wp30["M2_eff"]["exact_S"]),
        "wp_w26_ceil_S": int(res30["bounds"]["wp_multiset_dp1_exact_full_diag_sub_w26_diag_only"]["C2_E_e2_upper"]["exact_S"]) == int(ref_wp30["C2_times_E_e2_ceil_S"]),
    }
    all_pass = all(parity_checks.values())
    if not all_pass:
        failed = [k for k, v in parity_checks.items() if not v]
        raise RuntimeError(f"q={Q} 30M parity FAILED on keys: {failed}")

    ip_30_S = int(res30["bounds"]["Ip_dp1_all_sxs_exact_full_diag_sub"]["C2_E_e2_upper"]["exact_S"])
    ip_100_S = int(res100["bounds"]["Ip_dp1_all_sxs_exact_full_diag_sub"]["C2_E_e2_upper"]["exact_S"])
    wp_w26_30_S = int(res30["bounds"]["wp_multiset_dp1_exact_full_diag_sub_w26_diag_only"]["C2_E_e2_upper"]["exact_S"])
    wp_w26_100_S = int(res100["bounds"]["wp_multiset_dp1_exact_full_diag_sub_w26_diag_only"]["C2_E_e2_upper"]["exact_S"])
    wp_2d_30_S = int(res30["bounds"]["wp_head_2d_dp1_plus_off_dp1"]["C2_E_e2_upper"]["exact_S"])
    wp_2d_100_S = int(res100["bounds"]["wp_head_2d_dp1_plus_off_dp1"]["C2_E_e2_upper"]["exact_S"])
    tail_30_S = m30["tail_rem_S"]
    tail_100_S = m100["tail_rem_S"]

    return {
        "q": Q,
        "C2": frac_str(C2),
        "n2_star": n2_star,
        "q_total_runtime_ms": int(res30["runtime_ms"]) + int(res100["runtime_ms"]),
        "w24a04_modelb_ref": pack_S(mb_ref_S, None, 6),
        "w21a02_modelb_ref": pack_S(w21_ref_S, None, 6),
        "parity_30m_verified": {
            "all_pass": all_pass,
            "num_checks": len(parity_checks),
            "checks": parity_checks,
            "ref_json": W26_REF_JSONS[Q],
            "runtime_ms": res30["runtime_ms"],
            "phase_ms": res30["phase_ms"],
            "stats": res30["stats"],
            "m2_decomposition": {k: pack_S(v, None, 8) if k.endswith("_S") else v for k, v in m30.items()},
            "bounds_30M": res30["bounds"],
        },
        "extended_100m": {
            "cutoff_e": CUTOFF_100M,
            "runtime_ms": res100["runtime_ms"],
            "phase_ms": res100["phase_ms"],
            "stats": res100["stats"],
            "n_d_odd_c1": res100["n_d_odd_c1"],
            "n_d_odd_c2": res100["n_d_odd_c2"],
            "n_std_classes_c1": res100["n_std_classes_c1"],
            "n_std_classes_c2": res100["n_std_classes_c2"],
            "vq_counts": res100["vq_counts"],
            "w26_diag_excess_mb_ceil_S": res100["w26_diag_excess_mb_ceil_S"],
            "m2_decomposition": {k: pack_S(v, None, 8) if k.endswith("_S") else v for k, v in m100.items()},
            "bounds_100M": res100["bounds"],
        },
        "marginal_100m_vs_30m": {
            "n_surv_30M": res30["stats"]["n_surv"],
            "n_surv_100M": res100["stats"]["n_surv"],
            "n_surv_added": res100["stats"]["n_surv"] - res30["stats"]["n_surv"],
            "tail_rem_30M": pack_S(tail_30_S, None, 8),
            "tail_rem_100M": pack_S(tail_100_S, tail_30_S, 8),
            "M2_eff_30M": pack_S(m30["m2_exact_full_diag_sub_S"], None, 8),
            "M2_eff_100M": pack_S(m100["m2_exact_full_diag_sub_S"], m30["m2_exact_full_diag_sub_S"], 8),
            "Ip_30M": pack_S(ip_30_S, None, 6),
            "Ip_100M": pack_S(ip_100_S, ip_30_S, 6),
            "Ip_100M_vs_W24A04": pack_S(ip_100_S, mb_ref_S, 6),
            "wp_w26_diag_only_30M": pack_S(wp_w26_30_S, None, 6),
            "wp_w26_diag_only_100M": pack_S(wp_w26_100_S, wp_w26_30_S, 6),
            "wp_w26_diag_only_100M_vs_W24A04": pack_S(wp_w26_100_S, mb_ref_S, 6),
            "wp_head_2d_30M": pack_S(wp_2d_30_S, None, 6),
            "wp_head_2d_100M": pack_S(wp_2d_100_S, wp_2d_30_S, 6),
            "wp_head_2d_100M_vs_W24A04": pack_S(wp_2d_100_S, mb_ref_S, 6),
        },
    }


def main():
    t_start = perf_counter()
    script_path = os.path.abspath(__file__)
    work_dir = os.path.dirname(script_path)
    args = sys.argv[1:]

    if args == ["--assemble"]:
        with open(W24A04_JSON, "r", encoding="utf-8") as fh:
            w24a04 = json.load(fh)
        with open(W21A02_JSON, "r", encoding="utf-8") as fh:
            w21a02 = json.load(fh)
        results_by_q = {}
        total_ms = 0
        for Q in QS:
            with open(os.path.join(work_dir, f"w28b01_stage_q{Q}_30m.json"), "r", encoding="utf-8") as fh:
                res30 = json.load(fh)
            with open(os.path.join(work_dir, f"w28b01_stage_q{Q}_100m.json"), "r", encoding="utf-8") as fh:
                res100 = json.load(fh)
            with open(W26_REF_JSONS[Q], "r", encoding="utf-8") as fh:
                w26_ref = json.load(fh)
            rq = finalize_prime(Q, res30, res100, w24a04, w21a02, w26_ref)
            results_by_q[str(Q)] = rq
            total_ms += int(rq["q_total_runtime_ms"])
            mm = rq["marginal_100m_vs_30m"]
            print(
                f"q={Q} PARITY={rq['parity_30m_verified']['num_checks']}/{rq['parity_30m_verified']['num_checks']} PASS | "
                f"n_surv={mm['n_surv_30M']}->{mm['n_surv_100M']} | "
                f"tail={mm['tail_rem_100M']['vs_ref_pct']} | "
                f"Ip={mm['Ip_100M']['dec']} ({mm['Ip_100M']['vs_ref_pct']} vs 30M, {mm['Ip_100M_vs_W24A04']['vs_ref_pct']} vs W24A04) | "
                f"wp_W26D={mm['wp_w26_diag_only_100M']['dec']} | wp_H2D={mm['wp_head_2d_100M']['dec']}"
            )
        merge_and_save(results_by_q, total_ms, script_path)
        return

    if args == ["--merge"]:
        results_by_q = {}
        total_ms = 0
        for Q in QS:
            part_path = os.path.join(work_dir, f"w28b01_part_q{Q}.json")
            with open(part_path, "r", encoding="utf-8") as fh:
                rq = json.load(fh)
            results_by_q[str(Q)] = rq
            total_ms += int(rq["q_total_runtime_ms"])
        merge_and_save(results_by_q, total_ms, script_path)
        return

    if len(args) in (4, 6) and args[0] == "--prime" and args[2] == "--cutoff":
        Q = int(args[1])
        tag = args[3]
        phase = args[5] if len(args) == 6 and args[4] == "--phase" else "all"
        need(Q in QS, f"Unsupported prime {Q}")
        need(tag in ("30m", "100m"), f"Unsupported cutoff {tag}")
        need(phase in ("all", "head", "sxs"), f"Unsupported phase {phase}")
        cutoff = CUTOFF_30M if tag == "30m" else CUTOFF_100M

        with open(W24A04_JSON, "r", encoding="utf-8") as fh:
            w24a04 = json.load(fh)
        with open(W21A02_JSON, "r", encoding="utf-8") as fh:
            w21a02 = json.load(fh)
        w24_row = next(r for r in w24a04["audit_q11_97_exact_ab_rho"]["rows_q29_97"] if r["q"] == Q)
        w21_row = next(r for r in w21a02["rows"] if r["q"] == Q)
        mb_ref_S = int(w24_row["new_stg_S"])
        qw_rho_hi_S = int(w21_row["modelb_exact_ball_qw_rho_hi_S"])
        w21_corr_pg_lo_S = int(w21_row["corr_pos_gcd_modelb_lo_S"])
        _, _, _, C2 = C_t_lemma(Q, DELTA, 2)
        half_q2 = F(Q * Q, 2)
        prior_ps = [r for r in h16.primes_upto(Q - 1) if r < Q]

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

        head_path = os.path.join(work_dir, f"w28b01_head_q{Q}_{tag}.json")
        out_stage = os.path.join(work_dir, f"w28b01_stage_q{Q}_{tag}.json")

        if phase == "all":
            res = run_cutoff(
                Q, cutoff, prior_ps, qw_rho_hi_S, w21_corr_pg_lo_S, mb_ref_S, half_q2, C2,
                psi, pref_unpacked, lam_mat, rho_map, {}, {}, {},
            )
            with open(out_stage, "w", encoding="utf-8") as fh:
                json.dump(res, fh)
            print(
                f"STAGE DONE q={Q} {tag}: n_surv={res['stats']['n_surv']} "
                f"runtime={res['runtime_ms']}ms phase={res['phase_ms']} -> {out_stage}",
                flush=True,
            )
            return

        if phase == "head":
            t0 = perf_counter()
            (
                delta_c1, h_c1, d_c1,
                delta_c2, h_c2, d_c2,
                bad_c1_by_um, bad_c2_by_um,
                _, _, survivors, stats,
            ) = compute_head_modelb_mr(Q, M_WHEEL, cutoff, DMAX, rho_map)
            t_enum = perf_counter()
            corr_pg_raw_lo_S, corr_c1_lo_S, corr_c2_lo_S, n_cls_c1, n_cls_c2 = mb.compute_pos_gcd_modelb_lo(
                Q, M_WHEEL, psi, prior_ps,
                d_c1, delta_c1, h_c1,
                d_c2, delta_c2, h_c2,
                pref_unpacked, lam_mat, S_MAX, T_MAX,
            )
            t_d2 = perf_counter()
            cross_c1c2_hi_S = mb.compute_cross_c1c2_hi_S(bad_c1_by_um, bad_c2_by_um, rho_map)
            t_cross = perf_counter()
            corr_pg_lo_S = corr_pg_raw_lo_S - cross_c1c2_hi_S
            need(corr_pg_lo_S >= 0, f"q={Q} cutoff={cutoff}: corr_pg_lo_S < 0")
            head_payload = {
                "q": Q,
                "cutoff": cutoff,
                "stats": stats,
                "n_d_odd_c1": len(d_c1),
                "n_d_odd_c2": len(d_c2),
                "n_std_classes_c1": n_cls_c1,
                "n_std_classes_c2": n_cls_c2,
                "corr_c1_lo_S": str(corr_c1_lo_S),
                "corr_c2_lo_S": str(corr_c2_lo_S),
                "cross_c1c2_hi_S": str(cross_c1c2_hi_S),
                "corr_pg_lo_S": str(corr_pg_lo_S),
                "phase_ms": {
                    "enum_ms": int((t_enum - t0) * 1000),
                    "d2_ms": int((t_d2 - t_enum) * 1000),
                    "cross_ms": int((t_cross - t_d2) * 1000),
                },
            }
            with open(head_path, "w", encoding="utf-8") as fh:
                json.dump(head_payload, fh)
            print(f"HEAD DONE q={Q} {tag}: n_surv={stats['n_surv']} phase={head_payload['phase_ms']} -> {head_path}", flush=True)
            return

        if phase == "sxs":
            with open(head_path, "r", encoding="utf-8") as fh:
                hp = json.load(fh)
            t0 = perf_counter()
            _, _, _, _, _, _, _, _, _, _, survivors, stats = compute_head_modelb_mr(Q, M_WHEEL, cutoff, DMAX, rho_map)
            t_enum = perf_counter()
            sxs = compute_sxs_modelb_dp1_exact_fast(Q, survivors, rho_map, {}, {}, {})
            t_sxs = perf_counter()

            corr_c1_lo_S = int(hp["corr_c1_lo_S"])
            corr_c2_lo_S = int(hp["corr_c2_lo_S"])
            cross_c1c2_hi_S = int(hp["cross_c1c2_hi_S"])
            corr_pg_lo_S = int(hp["corr_pg_lo_S"])
            q_pg_hi_S = qw_rho_hi_S - corr_pg_lo_S
            need(q_pg_hi_S >= 0, f"q={Q} cutoff={cutoff}: q_pg_hi_S < 0")
            m2_mb_rule_S = q_pg_hi_S - sxs["comb_mb_all_save_lo_S"]
            m2_dp1_rule_S = q_pg_hi_S - sxs["comb_dp1_all_save_lo_S"]
            m2_exact_full_diag_sub_S = q_pg_hi_S - sxs["diag_gen_mb_lo_S"] - (sxs["off_gen_mb_lo_S"] - sxs["off_dp1_hi_S"])
            need(m2_exact_full_diag_sub_S >= 0, f"q={Q} cutoff={cutoff}: m2_exact_full_diag_sub_S < 0")
            tail_rem_S = m2_exact_full_diag_sub_S - sxs["off_dp1_hi_S"]
            need(tail_rem_S >= 0, f"q={Q} cutoff={cutoff}: tail_rem_S < 0")

            _, _, exc_mb_w26_fr = compute_vq_excess_w26_diag_only(Q, survivors, rho_map)
            exc_mb_w26_ceil_S = mb.ceil_S_frac(exc_mb_w26_fr)
            m2_wp_w26_diag_only_S = m2_exact_full_diag_sub_S + exc_mb_w26_ceil_S

            exc_d = sxs["vq_diag_excess"]
            e2_diag_exc_D0_S = mb.ceil_S_frac(exc_d["total_vq_vq_minus_1_D0"] / 2)
            e2_diag_exc_tight_S = mb.ceil_S_frac(exc_d["total_vq_vq_minus_1_tight"] / 2)
            e2_off_mult_exc_S = mb.ceil_S_frac(half_q2 * F(sxs["off_mult_excess_dp1_hi_S"], S))
            e2_full_mult_exc_tight_S = e2_diag_exc_tight_S + e2_off_mult_exc_S
            e2_full_mult_exc_D0_S = e2_diag_exc_D0_S + e2_off_mult_exc_S
            e2_head_2d_dp1_exc_S = mb.ceil_S_frac(
                half_q2 * F(sxs["head_diag_vq_exc_2d_dp1_hi_S"] + sxs["head_off_vq_exc_2d_dp1_hi_S"], S)
            )

            bounds = {
                "Ip_mb_rule_no_diag": eval_bound(m2_mb_rule_S, 0, half_q2, C2, mb_ref_S),
                "Ip_dp1_all_sxs_no_diag": eval_bound(m2_dp1_rule_S, 0, half_q2, C2, mb_ref_S),
                "Ip_dp1_all_sxs_exact_full_diag_sub": eval_bound(m2_exact_full_diag_sub_S, 0, half_q2, C2, mb_ref_S),
                "wp_multiset_dp1_exact_full_diag_sub_w26_diag_only": eval_bound(m2_wp_w26_diag_only_S, 0, half_q2, C2, mb_ref_S),
                "wp_full_head_multiset_tight": eval_bound(m2_exact_full_diag_sub_S, e2_full_mult_exc_tight_S, half_q2, C2, mb_ref_S),
                "wp_full_head_multiset_D0": eval_bound(m2_exact_full_diag_sub_S, e2_full_mult_exc_D0_S, half_q2, C2, mb_ref_S),
                "wp_head_2d_dp1_plus_off_dp1": eval_bound(m2_exact_full_diag_sub_S, e2_head_2d_dp1_exc_S, half_q2, C2, mb_ref_S),
            }
            sxs_ms = int((t_sxs - t_enum) * 1000)
            pms = dict(hp["phase_ms"])
            pms["sxs_ms"] = sxs_ms
            total_stage_ms = pms["enum_ms"] + pms["d2_ms"] + pms["cross_ms"] + sxs_ms
            res = {
                "cutoff_e": cutoff,
                "runtime_ms": total_stage_ms,
                "phase_ms": pms,
                "stats": stats,
                "n_d_odd_c1": hp["n_d_odd_c1"],
                "n_d_odd_c2": hp["n_d_odd_c2"],
                "n_std_classes_c1": hp["n_std_classes_c1"],
                "n_std_classes_c2": hp["n_std_classes_c2"],
                "vq_counts": sxs["vq_counts"],
                "w26_diag_excess_mb_ceil_S": str(exc_mb_w26_ceil_S),
                "m2_decomp_raw": {
                    "qw_rho_hi_S": qw_rho_hi_S,
                    "corr_c1_lo_S": corr_c1_lo_S,
                    "corr_c2_lo_S": corr_c2_lo_S,
                    "cross_c1c2_hi_S": cross_c1c2_hi_S,
                    "corr_pg_lo_S": corr_pg_lo_S,
                    "d2p_gain_over_w21_5M_S": corr_pg_lo_S - w21_corr_pg_lo_S,
                    "q_pg_hi_S": q_pg_hi_S,
                    "comb_mb_all_save_lo_S": sxs["comb_mb_all_save_lo_S"],
                    "comb_dp1_all_save_lo_S": sxs["comb_dp1_all_save_lo_S"],
                    "diag_gen_mb_lo_S": sxs["diag_gen_mb_lo_S"],
                    "diag_mb_aff_hi_S": sxs["diag_mb_aff_hi_S"],
                    "diag_dp1_aff_hi_S": sxs["diag_dp1_aff_hi_S"],
                    "diag_dp1_rho_lo_S": sxs["diag_dp1_rho_lo_S"],
                    "diag_dp1_unif_lo_S": sxs["diag_dp1_unif_lo_S"],
                    "off_gen_mb_lo_S": sxs["off_gen_mb_lo_S"],
                    "off_mb_hi_S": sxs["off_mb_hi_S"],
                    "off_dp1_hi_S": sxs["off_dp1_hi_S"],
                    "off_mult_dp1_hi_S": sxs["off_mult_dp1_hi_S"],
                    "off_mult_excess_dp1_hi_S": sxs["off_mult_excess_dp1_hi_S"],
                    "m2_exact_full_diag_sub_S": m2_exact_full_diag_sub_S,
                    "tail_rem_S": tail_rem_S,
                    "n_off_pairs_dp1_aff_wins": sxs["n_off_pairs_dp1_aff_wins"],
                    "n_off_pairs_dp1_rho_wins": sxs["n_off_pairs_dp1_rho_wins"],
                    "n_off_pairs_dir_imp": sxs["n_off_pairs_dir_imp"],
                },
                "bounds": bounds,
            }
            with open(out_stage, "w", encoding="utf-8") as fh:
                json.dump(res, fh)
            print(f"STAGE DONE q={Q} {tag} (split): n_surv={stats['n_surv']} sxs={sxs_ms}ms total={total_stage_ms}ms -> {out_stage}", flush=True)
            return

    target_qs = QS
    single_prime = None
    if len(args) == 2 and args[0] == "--prime":
        single_prime = int(args[1])
        need(single_prime in QS, f"Unsupported prime {single_prime}; expected one of {QS}")
        target_qs = (single_prime,)

    print("=" * 108)
    print(f"WAVE 28B-01: MODEL B-NATIVE 100M CUTOFF EXTENSION FOR q = {list(target_qs)} (0 floats, python3 -O)")
    print("=" * 108, flush=True)

    with open(W24A04_JSON, "r", encoding="utf-8") as fh:
        w24a04 = json.load(fh)
    with open(W21A02_JSON, "r", encoding="utf-8") as fh:
        w21a02 = json.load(fh)
    w26_refs = {}
    for q in target_qs:
        with open(W26_REF_JSONS[q], "r", encoding="utf-8") as fh:
            w26_refs[q] = json.load(fh)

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

    results_by_q = {}
    for Q in target_qs:
        rq = compute_one_prime(Q, w24a04, w21a02, w26_refs[Q], rho_map, lam_mat, psi, pref_unpacked)
        results_by_q[str(Q)] = rq
        if single_prime is not None:
            part_path = os.path.join(work_dir, f"w28b01_part_q{Q}.json")
            with open(part_path, "w", encoding="utf-8") as fh:
                json.dump(rq, fh, indent=2)
            print(f"SAVED PART: {part_path}", flush=True)

    if single_prime is None:
        merge_and_save(results_by_q, int((perf_counter() - t_start) * 1000), script_path)


if __name__ == "__main__":
    main()
