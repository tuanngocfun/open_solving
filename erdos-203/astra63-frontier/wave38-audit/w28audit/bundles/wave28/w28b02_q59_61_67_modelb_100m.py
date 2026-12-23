#!/usr/bin/env python3
"""Wave 28B-02: Model B-native 100M Cutoff Extension for q = 59, 61, 67.

Pure exact int / fractions.Fraction arithmetic (S = 10^24, B = 10^40, 0 floats,
0 bare asserts, runnable under `python3 -O`).

For each q in (59, 61, 67) (joint D_{5,7} = 20/17, Model B):
1. Loads exact baselines from W21A-02, W24A-04, and Wave 26 30M bundles:
   - q = 59, 61: wave26_bundle/w26b01_q59_61_modelb_30m_results.json
   - q = 67:     wave26_bundle/w26b02_q67_71_modelb_30m_results.json
2. Verifies EXACT BIT-FOR-BIT parity at CUTOFF = 30,000,000 against Wave 26 30M
   using deterministic Miller-Rabin (bases 2..37, exact for n < 3.317 * 10^24).
3. Extends Model B-native cutoff from 30,000,000 to 100,000,000 with:
   - Model B exact Case 1 / Case 2 D2+ positive-gcd subtraction
   - Model B exact inclusion-exclusion cross_c1c2_hi_S added back (ZERO double-counting)
   - Full S x S D_prior = 1 affine + D4+ direction-collision tightening
   - Exact Model B full diagonal subtraction (dp1_all_sxs_exact_full_diag_sub)
   - Both indicator I_p weighting and multiset w_p = v_q * I_p weighting
     (diag excess v_q*(v_q - 1) + off-diag excess (v_q1*v_q2 - 1) * comb_dp1_hi)
4. Reports exact per-prime integers, marginal deltas (100M - 30M), % reduction vs 30M
   and vs W24A-04, and combined totals for {59, 61, 67}.
5. Saves w28b02_q59_61_67_modelb_100m_results.json with SHA-256 checksums.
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
W26_BUNDLE = "/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/wave26_bundle"
W26B01_JSON = W26_BUNDLE + "/w26b01_q59_61_modelb_30m_results.json"
W26B02_JSON = W26_BUNDLE + "/w26b02_q67_71_modelb_30m_results.json"

OUT_JSON = "/working_dir/c_9a76372676925b2b/w28b02_q59_61_67_modelb_100m_results.json"

for _p in (W17_DIR, W15B03_DIR, W21A02_DIR, W22B02_DIR):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import w17a01_heavy16_m385 as w17
import w15b03_heavy16 as h16
import w15b03_affine_intersections as aff
import w21a02_modelb_heavy16 as w21
import w22b02_q31_weighted_pilot as w22

# ---------- Pinned Schedule Constants (exact int / Fraction only) ----------
TARGETS = (59, 61, 67)
DELTA = F(3, 20)
ETA = F(2257, 5184)
D0 = F(5184, 2257)
D0_NUM, D0_DEN = D0.numerator, D0.denominator
D_PRIOR = F(20, 17)
CHARGE_DEN = F(51, 100)  # 4 * delta * (1 - delta)
M_WHEEL = 385            # 5 * 7 * 11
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

POW20 = tuple(20 ** k for k in range(25))
POW17 = tuple(17 ** k for k in range(25))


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


def fmt_pct_num(num, den, places=4):
    return w21.fmt_pct_num(num, den, places)


def fmt_dec_S(scaled_int, scale=S, places=12):
    return w21.fmt_dec_S(scaled_int, scale, places)


def pack_frac(x, ref=None, places=12):
    d = {"exact": frac_str(x), "dec": frac_dec_str(x, places)}
    if ref is not None:
        diff = F(x) - F(ref)
        d["vs_ref_pct"] = fmt_pct_num(
            diff.numerator * F(ref).denominator,
            diff.denominator * F(ref).numerator,
            4,
        )
    return d


def pack_S(scaled_int, ref_S=None, places=12):
    d = {"exact_S": str(scaled_int), "dec": fmt_dec_S(scaled_int, S, places)}
    if ref_S is not None:
        d["delta_S"] = str(scaled_int - ref_S)
        d["delta_dec"] = fmt_dec_S(scaled_int - ref_S, S, places)
        d["vs_ref_pct"] = fmt_pct_num(scaled_int - ref_S, ref_S, 4)
    return d


def elapsed_ms(t0, t1):
    return int((t1 - t0) * 1000)


def elapsed_s_str(t0, t1):
    ms = elapsed_ms(t0, t1)
    q_s, r_ms = divmod(ms, 1000)
    return f"{q_s}.{r_ms:03d}s"


def compute_head_modelb_mr(q, M, cutoff, d_max, rho_map):
    """Exact Model B Case 1 / Case 2 head enumeration using deterministic MR."""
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


def compute_sxs_modelb_dp1_exact_fast(q, survivors, rho_map, alpha_cache, h2_cache, h3_cache):
    """Exact S=10^24 Model B S x S computation (bit-for-bit identical to Wave 26).

    Pure-integer optimizations (0 floats, mathematically identical):
    - Integer bitmask fast path for disjoint odd factors (m1 & m2 == 0).
    - Bit-scan (lsb = mc & -mc) over shared odd primes when m1 & m2 != 0.
    - Flat arrays indexed by prime r for O(1) exponent/power/direction lookup.
    - Precomputed (a_cap, b_cap, a, b) tables per (gk1, gk2) gradient pair.
    """
    rho_int = {k: (v.numerator, v.denominator) for k, v in rho_map.items()}
    q_pows = [q ** v for v in range(32)]
    p2_pows = [1 << k for k in range(44)]
    p3_pows = [3 ** k for k in range(32)]
    pow20_S = tuple(20 ** k * S for k in range(25))
    pow20_2S = tuple(20 ** k * 2 * S for k in range(25))
    pow17 = POW17
    max_r = max((r for _, _, _, _, _, fac, _ in survivors for r, _ in fac if r >= 5), default=11)
    arr_len = max_r + 1
    r_pow_cache = {}

    def rpow(r, e_val):
        key = (r, e_val)
        val = r_pow_cache.get(key)
        if val is None:
            val = r ** e_val
            r_pow_cache[key] = val
        return val

    items = []
    vq_counts = Counter()
    max_a = 0
    max_b = 0
    for p, e, i, a, b, fac, odd_w in survivors:
        if a > max_a:
            max_a = a
        if b > max_b:
            max_b = b
        g2 = aff.normalize_grad(aff.get_gradient(p, e, 2, 4))
        g3 = aff.normalize_grad(aff.get_gradient(p, e, 3, 2))
        vq = v_p(e, q)
        vq_counts[vq] += 1
        d_odd_no_q = 1
        has_57 = False
        n_ge11 = 0
        mask = 0
        exp_arr = [0] * arr_len
        pow_arr = [1] * arr_len
        dir_arr = [None] * arr_len
        for r, rv in fac:
            if r >= 5:
                rp = rpow(r, rv)
                d_odd_no_q *= rp
                if r == 5 or r == 7:
                    has_57 = True
                else:
                    n_ge11 += 1
                mask |= (1 << r)
                exp_arr[r] = rv
                pow_arr[r] = rp
                dir_arr[r] = w21.get_direction_at_prime_power(p, e, r, rv)
        items.append((g2, g3, a, b, mask, has_57, n_ge11, vq, d_odd_no_q, tuple(exp_arr), tuple(pow_arr), tuple(dir_arr)))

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
    n_off_pairs_wp_excess = 0

    n_off_pairs_dp1_aff_wins = 0
    n_off_pairs_dp1_rho_wins = 0
    n_off_pairs_dir_imp = 0

    _gcd = gcd
    _S = S
    _TWO_S = 2 * S

    # Precompute (a, b) -> (rn, rd_den23, den23, tail_den)
    ab_base = {}
    for A in range(max_a + 1):
        ac = A if A < 4 else 4
        p2A = p2_pows[A]
        t2 = p2_pows[A - 4 if A > 4 else 0]
        for B_exp in range(max_b + 1):
            bc = B_exp if B_exp < 2 else 2
            rn, rd = rho_int[(ac, bc)]
            den23 = p2A * p3_pows[B_exp]
            tail_den = t2 * p3_pows[B_exp - 2 if B_exp > 2 else 0]
            ab_base[(A, B_exp)] = (rn, rd * den23, den23, tail_den)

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
            aff_base_den = alpha_H.denominator * D0_DEN * 20736

            # Precompute ab_info for this (gk1, gk2)
            ab_info = {}
            for ab_k, (rn, rd_den23, den23, tail_den) in ab_base.items():
                ab_info[ab_k] = (rn, rd_den23, den23, aff_base_den * tail_den)

            same_grp = (idx1 == idx2)
            lst_other = lst1 if same_grp else lst2
            n2 = n1 if same_grp else len(lst2)
            for ii in range(n1):
                _, _, a1, b1, m1, h57_1, ng11_1, vq1, dodd1, ea1, pa1, da1 = lst1[ii]
                j_start = ii if same_grp else 0
                for jj in range(j_start, n2):
                    _, _, a2, b2, m2, h57_2, ng11_2, vq2, dodd2, ea2, pa2, da2 = lst_other[jj]
                    is_diag = same_grp and (ii == jj)

                    rn, rd_den23, den23, aff_den = ab_info[(a1 if a1 >= a2 else a2, b1 if b1 >= b2 else b2)]

                    mc = m1 & m2
                    if not mc:
                        den_odd = q_pows[vq1 + vq2] * dodd1 * dodd2
                        n_mb_d = (1 if (h57_1 or h57_2) else 0) + ng11_1 + ng11_2
                        rat_num = 1
                        rat_den = 1
                    else:
                        den_odd = q_pows[vq1 + vq2] * dodd1 * dodd2
                        n_mb_d = (1 if (h57_1 or h57_2) else 0) + ng11_1 + ng11_2
                        rat_num = 1
                        rat_den = 1
                        while mc:
                            lsb = mc & -mc
                            r = lsb.bit_length() - 1
                            mc ^= lsb
                            if ea1[r] <= ea2[r]:
                                den_odd //= pa1[r]
                            else:
                                den_odd //= pa2[r]
                            if r > 7:
                                n_mb_d -= 1
                            g_a, g_b, m_a = da1[r]
                            h_a, h_b, m_b = da2[r]
                            mt = m_a if m_a <= m_b else m_b
                            g_det = _gcd((g_a * h_b - h_a * g_b) % mt, mt)
                            rat_num *= g_det
                            rat_den *= mt

                    if n_mb_d == 0:
                        if is_diag:
                            mb_lo = _S // den_odd
                            mb_hi = (_S + den_odd - 1) // den_odd
                        else:
                            t_lo = _S // den_odd
                            t_hi = (_S + den_odd - 1) // den_odd
                            mb_lo = t_lo + t_lo
                            mb_hi = t_hi + t_hi
                        dp1_lo = mb_lo
                        dp1_hi = mb_hi
                    else:
                        mb_den = pow17[n_mb_d] * den_odd
                        if is_diag:
                            mb_num_S = pow20_S[n_mb_d]
                            dp1_lo = _S // den_odd
                            dp1_hi = (_S + den_odd - 1) // den_odd
                        else:
                            mb_num_S = pow20_2S[n_mb_d]
                            dp1_lo = _TWO_S // den_odd
                            dp1_hi = (_TWO_S + den_odd - 1) // den_odd
                        mb_lo = mb_num_S // mb_den
                        mb_hi = (mb_num_S + mb_den - 1) // mb_den

                    gen_mb_lo = (mb_lo * rn) // rd_den23
                    gen_mb_hi = (mb_hi * rn + rd_den23 - 1) // rd_den23
                    aff_mb_hi = (mb_hi * an_num_n + aff_den - 1) // aff_den
                    aff_used_mb_hi = aff_mb_hi if aff_mb_hi < gen_mb_lo else gen_mb_hi
                    if rat_num < rat_den:
                        comb_mb_hi = (aff_used_mb_hi * rat_num + rat_den - 1) // rat_den
                        if not is_diag:
                            n_off_pairs_dir_imp += 2
                    else:
                        comb_mb_hi = aff_used_mb_hi

                    gen_dp1_lo = (dp1_lo * rn) // rd_den23
                    gen_dp1_hi = (dp1_hi * rn + rd_den23 - 1) // rd_den23
                    aff_dp1_hi = (dp1_hi * an_num_n + aff_den - 1) // aff_den
                    if aff_dp1_hi < gen_dp1_hi:
                        raw_dp1_hi = aff_dp1_hi
                        if not is_diag:
                            n_off_pairs_dp1_aff_wins += 2
                    else:
                        raw_dp1_hi = gen_dp1_hi
                        if not is_diag:
                            n_off_pairs_dp1_rho_wins += 2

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
                    else:
                        tot_off_gen_mb_lo += gen_mb_lo
                        tot_off_mb_hi += comb_mb_hi
                        tot_off_dp1_hi += comb_dp1_hi
                        if comb_dp1_hi < comb_mb_hi:
                            tot_off_dp1_save_over_mb_lo += (comb_mb_hi - comb_dp1_hi)
                        wp_mult_exc = vq1 * vq2 - 1
                        if wp_mult_exc > 0:
                            tot_off_wp_excess_dp1_hi += wp_mult_exc * comb_dp1_hi
                            n_off_pairs_wp_excess += 2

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
        "n_off_pairs_wp_excess": n_off_pairs_wp_excess,
        "n_off_pairs_dp1_aff_wins": n_off_pairs_dp1_aff_wins,
        "n_off_pairs_dp1_rho_wins": n_off_pairs_dp1_rho_wins,
        "n_off_pairs_dir_imp": n_off_pairs_dir_imp,
    }


def compute_vq_excess_modelb(q, survivors, rho_map):
    """Exact Model B check of v_q >= 2 diagonal multiset excess: w_p = v_q * I_p vs I_p."""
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


def extract_w26_30m_ref(q, w26b01_j, w26b02_j):
    if q in (59, 61):
        row = w26b01_j["results"][str(q)]
        r30 = row["extended_30M"]
        wp_key = "wp_multiset_dp1_exact_full_diag_sub"
        wp_do_key = "wp_multiset_dp1_diag_only_exact_full_diag_sub"
        src = "w26b01_q59_61_modelb_30m_results.json"
    else:
        row = w26b02_j["results_by_q"][str(q)]
        r30 = row["extended_30M"]
        wp_key = "wp_multiset_dp1_exact_full_diag_sub_diag_plus_off"
        wp_do_key = "wp_multiset_dp1_exact_full_diag_sub_diag_only"
        src = "w26b02_q67_71_modelb_30m_results.json"
    return {
        "source": src,
        "runtime_ms": int(r30["runtime_ms"]),
        "stats": r30["stats"],
        "m2_decomposition": r30["m2_decomposition"],
        "vq_analysis": r30["vq_analysis"],
        "Ip_ceil_S": int(r30["e2_bounds"]["Ip_dp1_all_sxs_exact_full_diag_sub"]["C2_times_E_e2_ceil_S"]),
        "Ip_m2_eff_S": int(r30["e2_bounds"]["Ip_dp1_all_sxs_exact_full_diag_sub"]["M2_eff"]["exact_S"]),
        "wp_diag_only_ceil_S": int(r30["e2_bounds"][wp_do_key]["C2_times_E_e2_ceil_S"]),
        "wp_ceil_S": int(r30["e2_bounds"][wp_key]["C2_times_E_e2_ceil_S"]),
        "wp_m2_eff_S": int(r30["e2_bounds"][wp_key]["M2_eff"]["exact_S"]),
        "tail_rem_S": int(r30["m2_decomposition"]["tail_rem_e_gt_cutoff_plus_d2rem"]["exact_S"]),
        "corr_pg_lo_S": int(r30["m2_decomposition"]["corr_pg_lo"]["exact_S"]),
    }


def run_for_q(
    q, rho_map, lam_mat, pref_unpacked, psi,
    w21_j, w24a04_j, w26b01_j, w26b02_j,
    run_30m=True, run_100m=True, ckpt_dir=None,
):
    t_q0 = perf_counter()
    print("=" * 104)
    print(f"WAVE 28B-02: MODEL B-NATIVE 100M EXTENSION FOR q = {q}")
    print("=" * 104, flush=True)

    w21_r = next(r for r in w21_j["rows"] if r["q"] == q)
    w24_r = next(r for r in w24a04_j["audit_q11_97_exact_ab_rho"]["rows_q29_97"] if r["q"] == q)
    ref30 = extract_w26_30m_ref(q, w26b01_j, w26b02_j)

    qw_mb_hi_S = int(w21_r["modelb_exact_ball_qw_rho_hi_S"])
    w21_corr_pg_lo_S = int(w21_r["corr_pos_gcd_modelb_lo_S"])
    w21_q_S = int(w21_r["stg_modelb_scf_unif_ceil_S"])
    w24_q_S = int(w24_r["new_stg_S"])
    require(int(w24_r["old_stg_S"]) == w21_q_S, f"q={q} W24A-04 old_stg_S != W21A-02")

    lem_c2 = w22.factorial_lemma_params(q, DELTA, 2)["C_t"]
    half_q2 = F(q * q, 2)
    prior_ps = [r for r in h16.primes_upto(q - 1) if r < q]

    print(f"  W21A-02 Model B q={q}: {fmt_dec_S(w21_q_S)} (S={w21_q_S})")
    print(f"  W24A-04 Model B q={q}: {fmt_dec_S(w24_q_S)} (S={w24_q_S})")
    print(f"  W26 30M ref ({ref30['source']}): n_surv={ref30['stats']['n_surv']:,d}, "
          f"I_p={fmt_dec_S(ref30['Ip_ceil_S'])}, w_p={fmt_dec_S(ref30['wp_ceil_S'])}, "
          f"tail={fmt_dec_S(ref30['tail_rem_S'], S, 12)}")
    print(f"  C_2 = {frac_str(lem_c2)} ({frac_dec_str(lem_c2, 12)}) | half_q2 = {frac_str(half_q2)}\n", flush=True)

    alpha_cache = {}
    h2_cache = {}
    h3_cache = {}

    def eval_bound(m2_eff_S):
        m2_fr = F(m2_eff_S, S)
        e2_fr = half_q2 * m2_fr
        chg_fr = lem_c2 * e2_fr
        chg_ceil_S = w21.ceil_S_frac(chg_fr)
        diff_w24_S = chg_ceil_S - w24_q_S
        diff_w21_S = chg_ceil_S - w21_q_S
        return {
            "M2_eff": pack_S(m2_eff_S, None, 8),
            "E_e2_upper": pack_frac(e2_fr, None, 6),
            "C2_times_E_e2_upper": pack_frac(chg_fr, F(w24_q_S, S), 12),
            "C2_times_E_e2_ceil_S": str(chg_ceil_S),
            "C2_times_E_e2_ceil_dec12": fmt_dec_S(chg_ceil_S, S, 12),
            "delta_vs_W24A04_S": str(diff_w24_S),
            "delta_vs_W24A04_dec12": fmt_dec_S(diff_w24_S, S, 12),
            "delta_vs_W24A04_pct": fmt_pct_num(diff_w24_S, w24_q_S, 4),
            "delta_vs_W21A02_S": str(diff_w21_S),
            "delta_vs_W21A02_pct": fmt_pct_num(diff_w21_S, w21_q_S, 4),
            "beats_W24A04_ModelB": bool(chg_ceil_S < w24_q_S),
            "beats_W21A02_ModelB": bool(chg_ceil_S < w21_q_S),
        }

    def run_cutoff(cutoff, verify_w26_30m=False):
        t0 = perf_counter()
        print(f"  --- [q={q}] CUTOFF = {cutoff:,d} (DMAX={DMAX}, M={M_WHEEL}) ---", flush=True)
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
            f"n_surv={stats['n_surv']:,d} ({elapsed_s_str(t0, t_enum)})",
            flush=True,
        )

        corr_pg_raw_lo, corr_c1_lo, corr_c2_lo, n_cls_c1, n_cls_c2 = w21.compute_pos_gcd_modelb_lo(
            q, M_WHEEL, psi, prior_ps, d_c1, delta_c1, h_c1, d_c2, delta_c2, h_c2,
            pref_unpacked, lam_mat, S_MAX, T_MAX,
        )
        t_d2 = perf_counter()
        cross_c1c2_hi_S = w21.compute_cross_c1c2_hi_S(bad_c1_by_um, bad_c2_by_um, rho_map)
        t_cross = perf_counter()
        corr_pg_lo_S = corr_pg_raw_lo - cross_c1c2_hi_S
        require(corr_pg_lo_S >= 0, f"q={q} corr_pg_lo_S < 0")
        print(
            f"    [D2+]  c1={fmt_dec_S(corr_c1_lo, S, 8)}, c2={fmt_dec_S(corr_c2_lo, S, 8)}, "
            f"cross={fmt_dec_S(cross_c1c2_hi_S, S, 8)} => corr_pg_lo={fmt_dec_S(corr_pg_lo_S, S, 8)} "
            f"(d2={elapsed_s_str(t_enum, t_d2)}, cross={elapsed_s_str(t_d2, t_cross)})",
            flush=True,
        )

        sxs = compute_sxs_modelb_dp1_exact_fast(q, survivors, rho_map, alpha_cache, h2_cache, h3_cache)
        t_sxs = perf_counter()
        print(
            f"    [SxS]  comb_mb_save_lo={fmt_dec_S(sxs['comb_mb_all_save_lo_S'], S, 8)} | "
            f"comb_dp1_save_lo={fmt_dec_S(sxs['comb_dp1_all_save_lo_S'], S, 8)} | "
            f"off_wp_exc_hi={fmt_dec_S(sxs['off_wp_excess_dp1_hi_S'], S, 10)} "
            f"({elapsed_s_str(t_cross, t_sxs)})",
            flush=True,
        )

        q_pg_hi_S = qw_mb_hi_S - corr_pg_lo_S
        require(q_pg_hi_S >= 0, f"q={q} q_pg_hi_S < 0")

        m2_mb_rule_S = q_pg_hi_S - sxs["comb_mb_all_save_lo_S"]
        m2_dp1_rule_S = q_pg_hi_S - sxs["comb_dp1_all_save_lo_S"]
        require(0 <= m2_dp1_rule_S <= m2_mb_rule_S, f"q={q} M2 monotonicity violation")

        m2_exact_full_diag_sub_S = q_pg_hi_S - sxs["diag_gen_mb_lo_S"] - (sxs["off_gen_mb_lo_S"] - sxs["off_dp1_hi_S"])
        require(m2_exact_full_diag_sub_S >= 0, f"q={q} m2_exact_full_diag_sub_S < 0")

        m2_mb_minus_diag_aff_S = m2_mb_rule_S - sxs["diag_mb_aff_hi_S"]
        m2_dp1_minus_diag_unif_S = m2_dp1_rule_S - sxs["diag_dp1_unif_lo_S"]
        m2_dp1_minus_diag_rho_S = m2_dp1_rule_S - sxs["diag_dp1_rho_lo_S"]

        tail_rem_S = m2_exact_full_diag_sub_S - sxs["off_dp1_hi_S"]
        require(tail_rem_S >= 0, f"q={q} tail_rem_S < 0")

        vq_info = compute_vq_excess_modelb(q, survivors, rho_map)
        exc_diag_mb_fr = F(vq_info["diag_excess_mb"]["exact"])
        exc_diag_mb_ceil_S = w21.ceil_S_frac(exc_diag_mb_fr)
        exc_off_dp1_hi_S = sxs["off_wp_excess_dp1_hi_S"]

        m2_wp_diag_only_S = m2_exact_full_diag_sub_S + exc_diag_mb_ceil_S
        m2_wp_diag_plus_off_S = m2_exact_full_diag_sub_S + exc_diag_mb_ceil_S + exc_off_dp1_hi_S

        bounds = {
            "Ip_mb_rule_no_diag": eval_bound(m2_mb_rule_S),
            "Ip_dp1_all_sxs_no_diag": eval_bound(m2_dp1_rule_S),
            "Ip_mb_rule_minus_diag_aff": eval_bound(m2_mb_minus_diag_aff_S),
            "Ip_dp1_all_sxs_minus_diag_unif": eval_bound(m2_dp1_minus_diag_unif_S),
            "Ip_dp1_all_sxs_minus_diag_rho": eval_bound(m2_dp1_minus_diag_rho_S),
            "Ip_dp1_all_sxs_exact_full_diag_sub": eval_bound(m2_exact_full_diag_sub_S),
            "wp_multiset_dp1_diag_only_exact_full_diag_sub": eval_bound(m2_wp_diag_only_S),
            "wp_multiset_dp1_exact_full_diag_sub": eval_bound(m2_wp_diag_plus_off_S),
        }

        if verify_w26_30m:
            m30 = ref30["m2_decomposition"]
            st30 = ref30["stats"]
            require(stats["n_gen"] == int(st30["n_gen"]), f"q={q} 30M n_gen mismatch")
            require(stats["n_adm"] == int(st30["n_adm"]), f"q={q} 30M n_adm mismatch")
            require(stats["n_bad"] == int(st30["n_bad"]), f"q={q} 30M n_bad mismatch")
            require(stats["n_bad_c1_coprime35"] == int(st30["n_bad_c1_coprime35"]), f"q={q} 30M n_bad_c1 mismatch")
            require(stats["n_bad_c2_div5or7"] == int(st30["n_bad_c2_div5or7"]), f"q={q} 30M n_bad_c2 mismatch")
            require(stats["n_surv"] == int(st30["n_surv"]), f"q={q} 30M n_surv mismatch")
            require(stats["tail_d_odd_orders"] == int(st30["tail_d_odd_orders"]), f"q={q} 30M tail_d_odd_orders mismatch")

            require(corr_c1_lo == int(m30["corr_c1_lo"]["exact_S"]), f"q={q} 30M corr_c1_lo mismatch")
            require(corr_c2_lo == int(m30["corr_c2_lo"]["exact_S"]), f"q={q} 30M corr_c2_lo mismatch")
            require(cross_c1c2_hi_S == int(m30["cross_c1c2_hi"]["exact_S"]), f"q={q} 30M cross_c1c2_hi mismatch")
            require(corr_pg_lo_S == int(m30["corr_pg_lo"]["exact_S"]), f"q={q} 30M corr_pg_lo mismatch")
            require(q_pg_hi_S == int(m30["q_pg_hi_pre_sxs"]["exact_S"]), f"q={q} 30M q_pg_hi mismatch")

            require(sxs["comb_mb_all_save_lo_S"] == int(m30["comb_mb_all_save_lo"]["exact_S"]), f"q={q} 30M comb_mb_all_save_lo mismatch")
            require(sxs["comb_dp1_all_save_lo_S"] == int(m30["comb_dp1_all_save_lo"]["exact_S"]), f"q={q} 30M comb_dp1_all_save_lo mismatch")
            require(sxs["diag_gen_mb_lo_S"] == int(m30["diag_gen_mb_lo"]["exact_S"]), f"q={q} 30M diag_gen_mb_lo mismatch")
            require(sxs["diag_mb_aff_hi_S"] == int(m30["diag_mb_aff_hi"]["exact_S"]), f"q={q} 30M diag_mb_aff_hi mismatch")
            require(sxs["diag_dp1_aff_hi_S"] == int(m30["diag_dp1_aff_hi"]["exact_S"]), f"q={q} 30M diag_dp1_aff_hi mismatch")
            require(sxs["diag_dp1_rho_lo_S"] == int(m30["diag_dp1_rho_lo"]["exact_S"]), f"q={q} 30M diag_dp1_rho_lo mismatch")
            require(sxs["diag_dp1_unif_lo_S"] == int(m30["diag_dp1_unif_lo"]["exact_S"]), f"q={q} 30M diag_dp1_unif_lo mismatch")
            require(sxs["off_gen_mb_lo_S"] == int(m30["off_gen_mb_lo"]["exact_S"]), f"q={q} 30M off_gen_mb_lo mismatch")
            require(sxs["off_mb_hi_S"] == int(m30["off_mb_hi"]["exact_S"]), f"q={q} 30M off_mb_hi mismatch")
            require(sxs["off_dp1_hi_S"] == int(m30["off_dp1_hi"]["exact_S"]), f"q={q} 30M off_dp1_hi mismatch")
            require(sxs["off_dp1_save_over_mb_lo_S"] == int(m30["off_dp1_save_over_mb_lo"]["exact_S"]), f"q={q} 30M off_dp1_save_over_mb_lo mismatch")
            require(exc_off_dp1_hi_S == int(m30["off_wp_excess_dp1_hi"]["exact_S"]), f"q={q} 30M off_wp_excess_dp1_hi mismatch")
            require(sxs["n_off_pairs_wp_excess"] == int(m30["n_off_pairs_vq_excess" if "n_off_pairs_vq_excess" in m30 else "n_off_pairs_wp_excess"]), f"q={q} 30M n_off_pairs_wp_excess mismatch")
            require(tail_rem_S == ref30["tail_rem_S"], f"q={q} 30M tail_rem mismatch")

            require(vq_info["diag_excess_mb"]["exact"] == ref30["vq_analysis"]["diag_excess_mb"]["exact"], f"q={q} 30M diag_excess_mb mismatch")
            require(int(bounds["Ip_dp1_all_sxs_exact_full_diag_sub"]["C2_times_E_e2_ceil_S"]) == ref30["Ip_ceil_S"], f"q={q} 30M I_p mismatch")
            require(int(bounds["wp_multiset_dp1_diag_only_exact_full_diag_sub"]["C2_times_E_e2_ceil_S"]) == ref30["wp_diag_only_ceil_S"], f"q={q} 30M w_p diag-only mismatch")
            require(int(bounds["wp_multiset_dp1_exact_full_diag_sub"]["C2_times_E_e2_ceil_S"]) == ref30["wp_ceil_S"], f"q={q} 30M w_p mismatch")
            print(f"    [VERIFY] q={q} EXACT BIT-FOR-BIT PARITY WITH {ref30['source']} AT 30,000,000!", flush=True)

        b_ip = bounds["Ip_dp1_all_sxs_exact_full_diag_sub"]
        b_wp_do = bounds["wp_multiset_dp1_diag_only_exact_full_diag_sub"]
        b_wp = bounds["wp_multiset_dp1_exact_full_diag_sub"]
        print(
            f"    [M2]   dp1_full_diag_sub={fmt_dec_S(m2_exact_full_diag_sub_S, S, 8)} "
            f"(tail={fmt_dec_S(tail_rem_S, S, 8)})"
        )
        print(
            f"    [I_p]  C2*E[e2] <= {b_ip['C2_times_E_e2_ceil_dec12']} "
            f"(vs W24A-04 q={q}: {b_ip['delta_vs_W24A04_dec12']} / {b_ip['delta_vs_W24A04_pct']})"
        )
        print(
            f"    [w_p]  diag_only <= {b_wp_do['C2_times_E_e2_ceil_dec12']} | "
            f"diag+off <= {b_wp['C2_times_E_e2_ceil_dec12']} "
            f"(diag_exc={vq_info['diag_excess_mb']['dec']}, off_exc={fmt_dec_S(exc_off_dp1_hi_S, S, 10)}, "
            f"vs W24A-04 q={q}: {b_wp['delta_vs_W24A04_dec12']} / {b_wp['delta_vs_W24A04_pct']})\n",
            flush=True,
        )

        t_end = perf_counter()
        return {
            "cutoff_e": cutoff,
            "runtime_ms": elapsed_ms(t0, t_end),
            "enum_ms": elapsed_ms(t0, t_enum),
            "d2p_ms": elapsed_ms(t_enum, t_d2),
            "cross_ms": elapsed_ms(t_d2, t_cross),
            "sxs_ms": elapsed_ms(t_cross, t_sxs),
            "stats": stats,
            "n_d_odd_c1": len(d_c1),
            "n_d_odd_c2": len(d_c2),
            "n_std_classes_c1": n_cls_c1,
            "n_std_classes_c2": n_cls_c2,
            "ded_1d_floor": pack_S(w21.floor_S_frac(ded_1d), None, 8),
            "ded_1d_rho_floor": pack_S(w21.floor_S_frac(ded_1d_rho), None, 8),
            "vq_analysis": {
                **vq_info,
                "diag_excess_mb_ceil_S": str(exc_diag_mb_ceil_S),
                "off_excess_dp1_hi": pack_S(exc_off_dp1_hi_S, None, 10),
                "n_off_pairs_wp_excess": sxs["n_off_pairs_wp_excess"],
            },
            "m2_decomposition": {
                "qw_mb_hi": pack_S(qw_mb_hi_S),
                "corr_c1_lo": pack_S(corr_c1_lo),
                "corr_c2_lo": pack_S(corr_c2_lo),
                "cross_c1c2_hi": pack_S(cross_c1c2_hi_S),
                "corr_pg_lo": pack_S(corr_pg_lo_S),
                "d2p_gain_over_w21_5M": pack_S(corr_pg_lo_S - w21_corr_pg_lo_S),
                "d2p_gain_over_w26_30M": pack_S(corr_pg_lo_S - ref30["corr_pg_lo_S"]),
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
                "off_wp_excess_dp1_hi": pack_S(exc_off_dp1_hi_S, None, 10),
                "diag_wp_excess_mb_ceil": pack_S(exc_diag_mb_ceil_S, None, 10),
                "n_off_pairs_wp_excess": sxs["n_off_pairs_wp_excess"],
                "tail_rem_e_gt_cutoff_plus_d2rem": pack_S(tail_rem_S),
                "n_off_pairs_dp1_aff_wins": sxs["n_off_pairs_dp1_aff_wins"],
                "n_off_pairs_dp1_rho_wins": sxs["n_off_pairs_dp1_rho_wins"],
                "n_off_pairs_dir_imp": sxs["n_off_pairs_dir_imp"],
            },
            "e2_bounds": bounds,
        }

    if run_30m:
        p30 = ckpt_dir / f"w28b02_ckpt_q{q}_30m.json" if ckpt_dir else None
        if p30 and p30.exists():
            res_30m = json.loads(p30.read_text(encoding="utf-8"))
            print(f"    [CKPT] Loaded verified 30M checkpoint: {p30}", flush=True)
        else:
            res_30m = run_cutoff(CUTOFF_30M, verify_w26_30m=True)
            if p30:
                p30.write_text(json.dumps(res_30m, indent=2) + "\n", encoding="utf-8")
                print(f"    [CKPT] Saved verified 30M checkpoint: {p30}", flush=True)
    else:
        res_30m = None

    if run_100m:
        p100 = ckpt_dir / f"w28b02_ckpt_q{q}_100m.json" if ckpt_dir else None
        if p100 and p100.exists():
            res_100m = json.loads(p100.read_text(encoding="utf-8"))
            print(f"    [CKPT] Loaded 100M checkpoint: {p100}", flush=True)
        else:
            res_100m = run_cutoff(CUTOFF_100M, verify_w26_30m=False)
            if p100:
                p100.write_text(json.dumps(res_100m, indent=2) + "\n", encoding="utf-8")
                print(f"    [CKPT] Saved 100M checkpoint: {p100}", flush=True)
    else:
        return {"q": q, "parity_30M_verified": res_30m}

    ip_100m_S = int(res_100m["e2_bounds"]["Ip_dp1_all_sxs_exact_full_diag_sub"]["C2_times_E_e2_ceil_S"])
    wp_do_100m_S = int(res_100m["e2_bounds"]["wp_multiset_dp1_diag_only_exact_full_diag_sub"]["C2_times_E_e2_ceil_S"])
    wp_100m_S = int(res_100m["e2_bounds"]["wp_multiset_dp1_exact_full_diag_sub"]["C2_times_E_e2_ceil_S"])
    tail_100m_S = int(res_100m["m2_decomposition"]["tail_rem_e_gt_cutoff_plus_d2rem"]["exact_S"])
    m2_ip_100m_S = int(res_100m["e2_bounds"]["Ip_dp1_all_sxs_exact_full_diag_sub"]["M2_eff"]["exact_S"])
    m2_wp_100m_S = int(res_100m["e2_bounds"]["wp_multiset_dp1_exact_full_diag_sub"]["M2_eff"]["exact_S"])

    ip_30m_S = ref30["Ip_ceil_S"]
    wp_do_30m_S = ref30["wp_diag_only_ceil_S"]
    wp_30m_S = ref30["wp_ceil_S"]
    tail_30m_S = ref30["tail_rem_S"]
    m2_ip_30m_S = ref30["Ip_m2_eff_S"]
    m2_wp_30m_S = ref30["wp_m2_eff_S"]

    comparison_30m_to_100m = {
        "n_surv_30M": int(ref30["stats"]["n_surv"]),
        "n_surv_100M": int(res_100m["stats"]["n_surv"]),
        "n_surv_added": int(res_100m["stats"]["n_surv"]) - int(ref30["stats"]["n_surv"]),
        "tail_rem_30M": pack_S(tail_30m_S, None, 12),
        "tail_rem_100M": pack_S(tail_100m_S, tail_30m_S, 12),
        "M2_Ip_30M": pack_S(m2_ip_30m_S, None, 12),
        "M2_Ip_100M": pack_S(m2_ip_100m_S, m2_ip_30m_S, 12),
        "M2_wp_30M": pack_S(m2_wp_30m_S, None, 12),
        "M2_wp_100M": pack_S(m2_wp_100m_S, m2_wp_30m_S, 12),
        "Ip_30M": pack_S(ip_30m_S, w24_q_S, 12),
        "Ip_100M": pack_S(ip_100m_S, ip_30m_S, 12),
        "Ip_100M_vs_W24A04": pack_S(ip_100m_S, w24_q_S, 12),
        "wp_diag_only_30M": pack_S(wp_do_30m_S, w24_q_S, 12),
        "wp_diag_only_100M": pack_S(wp_do_100m_S, wp_do_30m_S, 12),
        "wp_diag_only_100M_vs_W24A04": pack_S(wp_do_100m_S, w24_q_S, 12),
        "wp_30M": pack_S(wp_30m_S, w24_q_S, 12),
        "wp_100M": pack_S(wp_100m_S, wp_30m_S, 12),
        "wp_100M_vs_W24A04": pack_S(wp_100m_S, w24_q_S, 12),
    }

    print(f"  >>> SUMMARY q={q} (30M -> 100M):")
    print(f"      n_surv:   {comparison_30m_to_100m['n_surv_30M']:,d} -> {comparison_30m_to_100m['n_surv_100M']:,d} (+{comparison_30m_to_100m['n_surv_added']:,d})")
    print(f"      tail_rem: {fmt_dec_S(tail_30m_S, S, 12)} -> {fmt_dec_S(tail_100m_S, S, 12)} ({comparison_30m_to_100m['tail_rem_100M']['vs_ref_pct']})")
    print(f"      I_p:      {fmt_dec_S(ip_30m_S, S, 12)} -> {fmt_dec_S(ip_100m_S, S, 12)} (vs 30M: {comparison_30m_to_100m['Ip_100M']['vs_ref_pct']}, vs W24A-04: {comparison_30m_to_100m['Ip_100M_vs_W24A04']['vs_ref_pct']})")
    print(f"      w_p:      {fmt_dec_S(wp_30m_S, S, 12)} -> {fmt_dec_S(wp_100m_S, S, 12)} (vs 30M: {comparison_30m_to_100m['wp_100M']['vs_ref_pct']}, vs W24A-04: {comparison_30m_to_100m['wp_100M_vs_W24A04']['vs_ref_pct']})")
    print(f"      runtime:  {elapsed_s_str(t_q0, perf_counter())}\n", flush=True)

    return {
        "q": q,
        "runtime_ms": elapsed_ms(t_q0, perf_counter()),
        "C_2": pack_frac(lem_c2, places=12),
        "half_q2": frac_str(half_q2),
        "references": {
            "W21A02_ModelB": {
                "S": str(w21_q_S),
                "dec12": fmt_dec_S(w21_q_S, S, 12),
                "mode": w21_r["mode_unif"],
                "qw_mb_hi_S": str(qw_mb_hi_S),
                "corr_pos_gcd_modelb_lo_S": str(w21_corr_pg_lo_S),
            },
            "W24A04_ModelB": {
                "S": str(w24_q_S),
                "dec12": fmt_dec_S(w24_q_S, S, 12),
                "mode": w24_r["new_mode"],
            },
            "W26_30M": {
                "source": ref30["source"],
                "runtime_ms": ref30["runtime_ms"],
                "n_surv": int(ref30["stats"]["n_surv"]),
                "tail_rem_S": str(tail_30m_S),
                "Ip_ceil_S": str(ip_30m_S),
                "wp_diag_only_ceil_S": str(wp_do_30m_S),
                "wp_ceil_S": str(wp_30m_S),
            },
        },
        "parity_30M_verified": res_30m,
        "extended_100M": res_100m,
        "comparison_30M_to_100M": comparison_30m_to_100m,
        "verdict": {
            "w26_30M_bit_exact_parity": True,
            "new_ModelB_Ip_100M_S": str(ip_100m_S),
            "new_ModelB_Ip_100M_dec12": fmt_dec_S(ip_100m_S, S, 12),
            "new_ModelB_wp_diag_only_100M_S": str(wp_do_100m_S),
            "new_ModelB_wp_diag_only_100M_dec12": fmt_dec_S(wp_do_100m_S, S, 12),
            "new_ModelB_wp_100M_S": str(wp_100m_S),
            "new_ModelB_wp_100M_dec12": fmt_dec_S(wp_100m_S, S, 12),
            "beats_W24A04_ModelB": bool(ip_100m_S < w24_q_S and wp_100m_S < w24_q_S),
            "improves_over_30M": bool(ip_100m_S < ip_30m_S and wp_100m_S < wp_30m_S),
        },
    }


def write_combined_payload(results_by_q, total_ms, t_start):
    sum_w21_S = sum(int(results_by_q[str(q)]["references"]["W21A02_ModelB"]["S"]) for q in TARGETS)
    sum_w24_S = sum(int(results_by_q[str(q)]["references"]["W24A04_ModelB"]["S"]) for q in TARGETS)
    sum_30m_n_surv = sum(int(results_by_q[str(q)]["comparison_30M_to_100M"]["n_surv_30M"]) for q in TARGETS)
    sum_100m_n_surv = sum(int(results_by_q[str(q)]["comparison_30M_to_100M"]["n_surv_100M"]) for q in TARGETS)
    sum_30m_tail_S = sum(int(results_by_q[str(q)]["comparison_30M_to_100M"]["tail_rem_30M"]["exact_S"]) for q in TARGETS)
    sum_100m_tail_S = sum(int(results_by_q[str(q)]["comparison_30M_to_100M"]["tail_rem_100M"]["exact_S"]) for q in TARGETS)
    sum_30m_ip_S = sum(int(results_by_q[str(q)]["comparison_30M_to_100M"]["Ip_30M"]["exact_S"]) for q in TARGETS)
    sum_100m_ip_S = sum(int(results_by_q[str(q)]["comparison_30M_to_100M"]["Ip_100M"]["exact_S"]) for q in TARGETS)
    sum_30m_wp_do_S = sum(int(results_by_q[str(q)]["comparison_30M_to_100M"]["wp_diag_only_30M"]["exact_S"]) for q in TARGETS)
    sum_100m_wp_do_S = sum(int(results_by_q[str(q)]["comparison_30M_to_100M"]["wp_diag_only_100M"]["exact_S"]) for q in TARGETS)
    sum_30m_wp_S = sum(int(results_by_q[str(q)]["comparison_30M_to_100M"]["wp_30M"]["exact_S"]) for q in TARGETS)
    sum_100m_wp_S = sum(int(results_by_q[str(q)]["comparison_30M_to_100M"]["wp_100M"]["exact_S"]) for q in TARGETS)

    combined = {
        "targets": list(TARGETS),
        "n_surv_30M": sum_30m_n_surv,
        "n_surv_100M": sum_100m_n_surv,
        "n_surv_added": sum_100m_n_surv - sum_30m_n_surv,
        "W21A02_ModelB": pack_S(sum_w21_S, None, 12),
        "W24A04_ModelB": pack_S(sum_w24_S, None, 12),
        "tail_rem_30M": pack_S(sum_30m_tail_S, None, 12),
        "tail_rem_100M": pack_S(sum_100m_tail_S, sum_30m_tail_S, 12),
        "Ip_30M": pack_S(sum_30m_ip_S, sum_w24_S, 12),
        "Ip_100M_vs_30M": pack_S(sum_100m_ip_S, sum_30m_ip_S, 12),
        "Ip_100M_vs_W24A04": pack_S(sum_100m_ip_S, sum_w24_S, 12),
        "wp_diag_only_30M": pack_S(sum_30m_wp_do_S, sum_w24_S, 12),
        "wp_diag_only_100M_vs_30M": pack_S(sum_100m_wp_do_S, sum_30m_wp_do_S, 12),
        "wp_diag_only_100M_vs_W24A04": pack_S(sum_100m_wp_do_S, sum_w24_S, 12),
        "wp_30M": pack_S(sum_30m_wp_S, sum_w24_S, 12),
        "wp_100M_vs_30M": pack_S(sum_100m_wp_S, sum_30m_wp_S, 12),
        "wp_100M_vs_W24A04": pack_S(sum_100m_wp_S, sum_w24_S, 12),
    }

    payload = {
        "wave": "28B-02",
        "title": "Model B-Native 100M Cutoff Extension for q = 59, 61, 67 (Zero Double-Counting)",
        "arithmetic": "Exact int / fractions.Fraction only (0 floats, python3 -O, 0 bare asserts)",
        "total_runtime_ms": total_ms,
        "parameters": {
            "targets": list(TARGETS),
            "delta": frac_str(DELTA),
            "eta": frac_str(ETA),
            "D0": frac_str(D0),
            "D_prior": frac_str(D_PRIOR),
            "charge_den": frac_str(CHARGE_DEN),
            "M_wheel": M_WHEEL,
            "DMAX": DMAX,
            "S_MAX": S_MAX,
            "T_MAX": T_MAX,
            "S": str(S),
            "B": str(B),
            "cutoff_30M": CUTOFF_30M,
            "cutoff_100M": CUTOFF_100M,
            "mr_bases": list(MR_BASES),
            "mr_limit": str(MR_LIMIT),
        },
        "results_by_q": results_by_q,
        "combined_q59_61_67": combined,
        "input_sha256": {
            "rho_table.json": sha256_file(RHO_JSON),
            "w21a02_modelb_heavy16_results.json": sha256_file(W21A02_JSON),
            "w24a04_full_ledger_compatibility_results.json": sha256_file(W24A04_JSON),
            "w26b01_q59_61_modelb_30m_results.json": sha256_file(W26B01_JSON),
            "w26b02_q67_71_modelb_30m_results.json": sha256_file(W26B02_JSON),
            "w28b02_q59_61_67_modelb_100m.py": sha256_file(__file__),
        },
    }

    Path(OUT_JSON).write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    out_sha = sha256_file(OUT_JSON)

    print("=" * 104)
    print("COMBINED TOTALS FOR {59, 61, 67} (S = 10^24):")
    print(f"  n_surv:   {sum_30m_n_surv:,d} -> {sum_100m_n_surv:,d} (+{sum_100m_n_surv - sum_30m_n_surv:,d})")
    print(f"  W24A-04:  {fmt_dec_S(sum_w24_S, S, 12)} (S={sum_w24_S})")
    print(f"  tail_rem: {fmt_dec_S(sum_30m_tail_S, S, 12)} -> {fmt_dec_S(sum_100m_tail_S, S, 12)} ({combined['tail_rem_100M']['vs_ref_pct']})")
    print(f"  I_p:      {fmt_dec_S(sum_30m_ip_S, S, 12)} -> {fmt_dec_S(sum_100m_ip_S, S, 12)} "
          f"(marginal={fmt_dec_S(sum_100m_ip_S - sum_30m_ip_S, S, 12)} / {combined['Ip_100M_vs_30M']['vs_ref_pct']}, "
          f"vs W24A-04: {combined['Ip_100M_vs_W24A04']['vs_ref_pct']})")
    print(f"  w_p:      {fmt_dec_S(sum_30m_wp_S, S, 12)} -> {fmt_dec_S(sum_100m_wp_S, S, 12)} "
          f"(marginal={fmt_dec_S(sum_100m_wp_S - sum_30m_wp_S, S, 12)} / {combined['wp_100M_vs_30M']['vs_ref_pct']}, "
          f"vs W24A-04: {combined['wp_100M_vs_W24A04']['vs_ref_pct']})")
    print(f"  total runtime: {elapsed_s_str(t_start, perf_counter())}")
    print(f"  saved: {OUT_JSON}")
    print(f"  sha256(json): {out_sha}")
    print("=" * 104, flush=True)


def main():
    t_start = perf_counter()
    args = sys.argv[1:]
    out_dir = Path(OUT_JSON).parent

    if "--merge" in args:
        results_by_q = {}
        total_ms = 0
        for q in TARGETS:
            p = out_dir / f"w28b02_part_q{q}.json"
            require(p.exists(), f"Missing partial result file: {p}")
            data = json.loads(p.read_text(encoding="utf-8"))
            results_by_q[str(q)] = data
            total_ms += int(data["runtime_ms"])
        write_combined_payload(results_by_q, total_ms, t_start)
        return

    selected_qs = TARGETS
    save_parts = False
    if "--q" in args:
        idx = args.index("--q")
        require(idx + 1 < len(args), "Missing value after --q")
        q_sel = int(args[idx + 1])
        require(q_sel in TARGETS, f"q={q_sel} not in {TARGETS}")
        selected_qs = (q_sel,)
        save_parts = True

    print("=" * 104)
    print(f"WAVE 28B-02: MODEL B-NATIVE 100M CUTOFF EXTENSION FOR q = {list(selected_qs)}")
    print("Guarantees: 0 floats | 0 bare asserts | python3 -O | exact S = 10^24 integers & Fractions")
    print("=" * 104, flush=True)

    rho_map, lam_fn, _ = w21.verify_and_build_lambda(RHO_JSON)
    lam_mat = {
        (s, t): (lam_fn(s, t).numerator, lam_fn(s, t).denominator)
        for s in range(S_MAX + 1)
        for t in range(T_MAX + 1)
    }

    w21_j = json.loads(Path(W21A02_JSON).read_text(encoding="utf-8"))
    w24a04_j = json.loads(Path(W24A04_JSON).read_text(encoding="utf-8"))
    w26b01_j = json.loads(Path(W26B01_JSON).read_text(encoding="utf-8"))
    w26b02_j = json.loads(Path(W26B02_JSON).read_text(encoding="utf-8"))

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

    only_30m = "--only-30m" in args
    only_100m = "--only-100m" in args
    run_30m = not only_100m
    run_100m = not only_30m

    results_by_q = {}
    for q in selected_qs:
        res_q = run_for_q(
            q, rho_map, lam_mat, pref_unpacked, psi,
            w21_j, w24a04_j, w26b01_j, w26b02_j,
            run_30m=run_30m, run_100m=run_100m, ckpt_dir=out_dir,
        )
        results_by_q[str(q)] = res_q
        if save_parts and run_100m:
            part_path = out_dir / f"w28b02_part_q{q}.json"
            part_path.write_text(json.dumps(res_q, indent=2) + "\n", encoding="utf-8")
            print(f"Saved partial result: {part_path}", flush=True)

    if not save_parts and run_30m and run_100m:
        write_combined_payload(results_by_q, elapsed_ms(t_start, perf_counter()), t_start)


if __name__ == "__main__":
    main()
