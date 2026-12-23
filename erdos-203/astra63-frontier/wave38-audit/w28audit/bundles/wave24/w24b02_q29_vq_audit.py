#!/usr/bin/env python3
"""Wave 24B-02: q=29 Multiset v_q(v_q - 1) Excess Audit & Off-Diagonal D_prior=1 Tightening.

Pure exact integer / fractions.Fraction arithmetic (0 floats, verified under python3 -O).
No bare asserts; uses explicit require() checks.

Reference artifacts:
  - /working_dir/c_a763fed5302cd086/w23a01_q29_whole_stage_et.py
  - /working_dir/c_a763fed5302cd086/w23a01_q29_whole_stage_results.json
  - /working_dir/c_aa3d18e3b3b9c499/w20a02_heavy16_d6_scarf.py
  - /working_dir/c_aa3d18e3b3b9c499/w20a02_heavy16_d6_scarf_results.json

Audits:
  1. Exact reproduction of W23A-01 q=29 baseline:
       C_2 = 73/13804 (n*=8), Q_hi, diag_surv_after_save_lo, C_2 * E[e_2] = 35511951980457678668558 / S.
  2. Exact v_q(v_q - 1) diagonal excess on the 126/949 genuine survivors with v_q >= 2,
     broken down by valuation v_q (2, 3, 4, ...), under BOTH:
       - Q_hi 2D diagonal weight (q^{-2 v_q}): (q^2 / 2) * sum v_q(v_q-1) * diag_after_save_hi(p)
       - 1D probability weight (q^{-v_q}):     (1 / 2)   * sum v_q(v_q-1) * (q^{v_q} * diag_after_save_hi(p))
  3. Rigorous whole-stage (head + tail) and tail-only (e > 5,000,000) upper bounds on
     v_q(v_q - 1) mass using exact M_{1,no-q,rho}^(385) and exact geometric series
       sum_{v>=2} v(v-1) x^v = 2 x^2 / (1 - x)^3.
     Also explicitly checks whether the e > 5,000,000 tail contributes nonzero v_q(v_q - 1) mass.
  4. Checks exact (Z/144Z)^2 affine density + D_prior = 1 tightening on OFF-diagonal
     S x S pairs (ii < jj, mult = 2), strictly disjoint from the already-subtracted
     diagonal (ii == jj) and never double-counting W20A-02's comb_all_save_lo.
  5. Final verdict: whether q=29 rigorously beats W20A-02 Scarf (0.036068858099...)
     under BOTH indicator weighting I_p in {0, 1} AND multiset weighting w_p = v_q * I_p.
"""

from collections import defaultdict
from fractions import Fraction as F
from math import comb, gcd
from time import perf_counter
import hashlib
import json
import os
import sys

W20_DIR = "/working_dir/c_aa3d18e3b3b9c499"
W20_JSON = "/working_dir/c_aa3d18e3b3b9c499/w20a02_heavy16_d6_scarf_results.json"
W23_JSON = "/working_dir/c_a763fed5302cd086/w23a01_q29_whole_stage_results.json"

sys.path.insert(0, W20_DIR)
import w20a02_heavy16_d6_scarf as w20

Q = 29
S = w20.S  # 10^24
DELTA = F(3, 20)
ETA = F(2257, 5184)
D0 = F(5184, 2257)
D_PRIOR = F(20, 17)
M_WHEEL = 385
CUTOFF = 5_000_000
DMAX = 5000


def require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def cdiv(a, b):
    return (a + b - 1) // b


def fdiv(a, b):
    return a // b


def frac_str(x):
    return f"{x.numerator}/{x.denominator}"


def dec_str(x, places=12):
    """Exact rounded-half-up decimal string from Fraction — zero floats."""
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


def lemma_C(q, delta, t):
    a = q * delta
    k = a.numerator // a.denominator + 1
    require(2 <= t <= k, f"t={t} out of range [2, {k}]")
    v = t * a / (t - 1)
    n_star = max(k, v.numerator // v.denominator)
    C_t = (n_star - a) / (q * (1 - delta) * comb(n_star, t))
    return C_t, n_star, k, a


def m1_wheel_no_q_exact(q, M, rho_map=None):
    """Exact scaled-integer (S = 10^24) upper bound on 1D wheel-filtered M_1^(M)(q) WITHOUT the q-adic factor.

    That is, sums over all m = 2^a 3^b u_odd (gcd(m, q) = 1, u_odd q-smooth) with
    base_1d(i) * prod_{5 <= r < q} loc_1d(r, D_prior, 0) and wheel condition gcd(i*q^v*m + 1, M) = 1.
    Since q^{phi(M)} == 1 mod M, we take the worst-case residue class r_q = q^v mod M across v >= 1.
    """
    prior_ps = [r for r in w20.h16.primes_upto(q - 1) if r >= 5]

    def loc_1d_S(r, D, vmin):
        raw = {}
        if vmin == 0:
            raw[1] = F(1)
            for n, w in w20.h16.progressions(r, M, 1):
                k = pow(r, n, M)
                raw[k] = raw.get(k, F(0)) + D * w
        else:
            for n, w in w20.h16.progressions(r, M, vmin):
                k = pow(r, n, M)
                raw[k] = raw.get(k, F(0)) + D * w
        return {k: w20.ceil_S_frac(v) for k, v in raw.items()}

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
        for n, w in w20.h16.progressions(2, M, 0):
            k = (pow(2, n, M), min(n, a_cap))
            l2[k] = l2.get(k, F(0)) + w
        for n, w in w20.h16.progressions(3, M, 0):
            k = (pow(3, n, M), min(n, b_cap))
            l3[k] = l3.get(k, F(0)) + w
        o = {}
        for (u, a), w in l2.items():
            for (s, c), z in l3.items():
                if w20.h16.allowed(i, min(a, 3), min(c, 1)):
                    k = (u * s) % M
                    wt = w * z if rho_map is None else w * z * rho_map[(a, c)]
                    o[k] = o.get(k, F(0)) + wt
        return {k: w20.ceil_S_frac(v) for k, v in o.items()}

    tab = {1: S}
    for r in prior_ps:
        tab = conv_S(tab, loc_1d_S(r, D_PRIOR, 0))

    # Residue classes of q^v mod M for v >= 1
    q_residues = set()
    cur = q % M
    while cur not in q_residues:
        q_residues.add(cur)
        cur = (cur * q) % M

    # Compute exact wheel-filtered sum per residue class q^v mod M, and take max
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

    # Also compute exact unfiltered (no wheel) total for sanity comparison
    unfiltered_S = sum(sum(per_i_pi[i].values()) for i in (1, 2))
    return F(max_tot_S, S), F(min_tot_S, S), F(unfiltered_S, S), len(q_residues)


def audit_survivor_diagonal_and_vq(survivors, rho_map):
    """Exact diagonal audit on all 949 survivors, grouped by v_q(e)."""
    d0_num, d0_den = D0.numerator, D0.denominator
    alpha_cache = {}
    h2_cache = {}
    h3_cache = {}

    diag_gen_lo_S = 0
    diag_after_save_lo_S = 0
    diag_after_save_hi_S = 0
    diag_d1_hi_S = 0  # D_prior = 1 diagnostic on diagonal

    # Exact v_q(v_q - 1) and (v_q^2 - 1) accumulators
    by_vq = defaultdict(lambda: {
        "count": 0,
        "diag_gen_lo_S": 0,
        "diag_after_save_lo_S": 0,
        "diag_after_save_hi_S": 0,
        "diag_d1_hi_S": 0,
        "exact_1d_hi_frac": F(0),  # sum rho / e
        "exact_1d_dprior_hi_frac": F(0),  # sum odd_w * rho / e
        "max_e": 0,
        "min_e": None,
    })

    # For Q_hi 2D diagonal weight (q^{-2 v_q})
    vq_excess_2d_lo_S = 0
    vq_excess_2d_hi_S = 0
    vq_sq_m1_2d_hi_S = 0
    # For D_prior=1 2D diagonal weight
    vq_excess_2d_d1_hi_S = 0

    # For 1D probability weight (q^{-v_q}): sum v_q(v_q-1) * odd_w * rho / e
    vq_excess_1d_dprior_frac = F(0)
    vq_excess_1d_exact_frac = F(0)

    top_vq_ge2 = []

    for p, e, i, a, b, fac, odd_w in survivors:
        g2 = w20.aff.normalize_grad(w20.aff.get_gradient(p, e, 2, 4))
        g3 = w20.aff.normalize_grad(w20.aff.get_gradient(p, e, 3, 2))
        od = {r: k for r, k in fac if r >= 5}
        vq = 0
        tmp = e
        while tmp % Q == 0:
            tmp //= Q
            vq += 1
        require(vq >= 1, f"Survivor p={p} has v_q=0")

        rho_g = rho_map[(a if a < 4 else 4, b if b < 2 else 2)]

        # W20A-02 w_odd_bounds(od, vq, od, vq, mult=1)
        num_d = 1
        den_d = Q ** (2 * vq)
        for r, vx in od.items():
            num_d *= 20
            den_d *= 17 * (r ** vx)
        ns = num_d * S
        w_lo = fdiv(ns, den_d)
        w_hi = cdiv(ns, den_d)
        den23 = (1 << a) * (3 ** b)
        gen_lo = fdiv(w_lo * rho_g.numerator, rho_g.denominator * den23)
        gen_hi = cdiv(w_hi * rho_g.numerator, rho_g.denominator * den23)

        k2 = (g2, g2)
        k3 = (g3, g3)
        if k2 not in h2_cache:
            h2_cache[k2] = w20.aff.kernel_points(16, k2[0], k2[1])
        if k3 not in h3_cache:
            h3_cache[k3] = w20.aff.kernel_points(9, k3[0], k3[1])
        pts2 = h2_cache[k2]
        pts3 = h3_cache[k3]
        akey = (pts2, pts3)
        if akey not in alpha_cache:
            alpha_cache[akey] = w20.aff.compute_exact_alpha_for_H(pts2, pts3)
        alpha_H = alpha_cache[akey]

        tail_den = (1 << (a - 4 if a > 4 else 0)) * (3 ** (b - 2 if b > 2 else 0))
        aff_den = alpha_H.denominator * d0_den * 256 * 81 * tail_den
        aff_num = alpha_H.numerator * d0_num * len(pts2) * len(pts3)
        aff_lo = fdiv(w_lo * aff_num, aff_den)
        aff_hi = cdiv(w_hi * aff_num, aff_den)

        if aff_hi < gen_lo:
            used_lo = aff_lo
            used_hi = aff_hi
        else:
            used_lo = gen_lo
            used_hi = gen_hi

        # D_prior = 1 exact diagonal weight (diagnostic)
        den_d1 = Q ** (2 * vq)
        for r, vx in od.items():
            den_d1 *= (r ** vx)
        w1_hi = cdiv(S, den_d1)
        gen1_hi = cdiv(w1_hi * rho_g.numerator, rho_g.denominator * den23)
        aff1_hi = cdiv(w1_hi * aff_num, aff_den)
        d1_hi = aff1_hi if aff1_hi < gen1_hi else gen1_hi

        # Exact 1D probabilities rho/e and odd_w*rho/e
        # Note e = 2^a * 3^b * (prod r^vx) * q^vq
        e_check = den23 * (Q ** vq)
        for r, vx in od.items():
            e_check *= (r ** vx)
        require(e_check == e, f"Factorization mismatch at p={p}, e={e}")
        p1d_exact = rho_g / e
        p1d_dprior = odd_w * rho_g / e

        diag_gen_lo_S += gen_lo
        diag_after_save_lo_S += used_lo
        diag_after_save_hi_S += used_hi
        diag_d1_hi_S += d1_hi

        bucket = by_vq[vq]
        bucket["count"] += 1
        bucket["diag_gen_lo_S"] += gen_lo
        bucket["diag_after_save_lo_S"] += used_lo
        bucket["diag_after_save_hi_S"] += used_hi
        bucket["diag_d1_hi_S"] += d1_hi
        bucket["exact_1d_hi_frac"] += p1d_exact
        bucket["exact_1d_dprior_hi_frac"] += p1d_dprior
        if e > bucket["max_e"]:
            bucket["max_e"] = e
        if bucket["min_e"] is None or e < bucket["min_e"]:
            bucket["min_e"] = e

        if vq >= 2:
            exc = vq * (vq - 1)
            vq_excess_2d_lo_S += exc * used_lo
            vq_excess_2d_hi_S += exc * used_hi
            vq_sq_m1_2d_hi_S += (vq * vq - 1) * used_hi
            vq_excess_2d_d1_hi_S += exc * d1_hi
            vq_excess_1d_dprior_frac += exc * p1d_dprior
            vq_excess_1d_exact_frac += exc * p1d_exact
            top_vq_ge2.append((exc * used_hi, vq, exc, p, e, a, b, sorted(od.items()), used_hi, d1_hi, p1d_exact))

    top_vq_ge2.sort(reverse=True)
    return {
        "diag_gen_lo_S": diag_gen_lo_S,
        "diag_after_save_lo_S": diag_after_save_lo_S,
        "diag_after_save_hi_S": diag_after_save_hi_S,
        "diag_d1_hi_S": diag_d1_hi_S,
        "vq_excess_2d_lo_S": vq_excess_2d_lo_S,
        "vq_excess_2d_hi_S": vq_excess_2d_hi_S,
        "vq_sq_m1_2d_hi_S": vq_sq_m1_2d_hi_S,
        "vq_excess_2d_d1_hi_S": vq_excess_2d_d1_hi_S,
        "vq_excess_1d_dprior_frac": vq_excess_1d_dprior_frac,
        "vq_excess_1d_exact_frac": vq_excess_1d_exact_frac,
        "by_vq": dict(sorted(by_vq.items())),
        "top_10_vq_ge2": [
            {
                "p": p,
                "e": e,
                "a": a,
                "b": b,
                "vq": vq,
                "vq_vq_minus_1": exc,
                "odd_factors": od,
                "diag_after_save_hi_S": str(uhi),
                "excess_2d_hi_S": str(ex_uhi),
                "q2_half_excess_2d_dec": dec_str(F(Q * Q * ex_uhi, 2 * S), 10),
                "diag_d1_hi_S": str(d1h),
                "exact_1d_rho_over_e_dec": dec_str(p1e, 10),
            }
            for ex_uhi, vq, exc, p, e, a, b, od, uhi, d1h, p1e in top_vq_ge2[:10]
        ],
    }


def audit_offdiag_D1_and_affine_tightening(survivors, rho_map):
    """Exact S=10^24 additional tightening on OFF-diagonal S x S pairs (ii < jj, mult=2).

    Proof of soundness and zero double-counting:
      1. In W20A-02:
           Q_hi = qw_rho_hi - corr_pos_gcd_w20_lo - comb_all_save_lo.
      2. Diagonal pairs (ii == jj) are handled exclusively in W23A-01's diag_surv_after_save_lo.
         Here we ONLY examine off-diagonal pairs (ii < jj, mult = 2), which are 100% DISJOINT
         from both corr_pos_gcd_w20_lo (bad rows only) and the diagonal (ii == jj).
      3. For each off-diagonal pair (p1, p2) in S x S, W20A-02 charged D_prior = 20/17 for every
         odd prime 5 <= r < q dividing lcm(e1, e2), and subtracted max(0, gen_lo - c_all_hi).
         Therefore, the mass retained inside Q_hi for this pair is AT LEAST:
           w20_rem_lo = c_all_lo  (if c_all_hi < gen_lo)  else  gen_lo.
      4. Since p1, p2 are known genuine survivors, the true prior factor for odd primes dividing
         lcm(e1, e2) is D_prior = 1 (NOT 20/17). Using exact (Z/144Z)^2 affine density * rat_all
         with D_prior = 1 gives a certified upper bound d1_hi.
      5. Whenever d1_hi < w20_rem_lo, we may rigorously subtract (w20_rem_lo - d1_hi) from Q_hi.
         We also track the v_q-multiset weighted version separately as a diagnostic.
    """
    items = []
    for p, e, i, a, b, fac, odd_w in survivors:
        g2 = w20.aff.normalize_grad(w20.aff.get_gradient(p, e, 2, 4))
        g3 = w20.aff.normalize_grad(w20.aff.get_gradient(p, e, 3, 2))
        odd_dict = {r: k for r, k in fac if r >= 5}
        vq = 0
        tmp = e
        while tmp % Q == 0:
            tmp //= Q
            vq += 1
        dirs = {}
        for r, vr in odd_dict.items():
            dirs[r] = w20.get_direction_at_prime_power(p, e, r, vr)
        items.append((g2, g3, a, b, odd_dict, vq, dirs))

    by_grad = defaultdict(list)
    for it in items:
        by_grad[(it[0], it[1])].append(it)
    grad_keys = list(by_grad.keys())

    alpha_cache = {}
    h2_cache = {}
    h3_cache = {}

    def get_alpha_H(g2, g2p, g3, g3p):
        k2 = (g2, g2p) if g2 <= g2p else (g2p, g2)
        k3 = (g3, g3p) if g3 <= g3p else (g3p, g3)
        if k2 not in h2_cache:
            h2_cache[k2] = w20.aff.kernel_points(16, k2[0], k2[1])
        if k3 not in h3_cache:
            h3_cache[k3] = w20.aff.kernel_points(9, k3[0], k3[1])
        pts2 = h2_cache[k2]
        pts3 = h3_cache[k3]
        akey = (pts2, pts3)
        if akey not in alpha_cache:
            alpha_cache[akey] = w20.aff.compute_exact_alpha_for_H(pts2, pts3)
        return len(pts2), len(pts3), alpha_cache[akey]

    def pair_dir_ratio_all(dirs1, dirs2):
        if not dirs1 or not dirs2:
            return F(1)
        rat_all = F(1)
        for r, g1 in dirs1.items():
            g2 = dirs2.get(r)
            if g2 is not None:
                rat_all *= w20.dir_collision_factor(g1, g2, r)
        return rat_all

    q_inv_lo = {v: S // (Q ** v) for v in range(1, 30)}
    q_inv_hi = {v: cdiv(S, Q ** v) for v in range(1, 30)}
    d0_num, d0_den = D0.numerator, D0.denominator

    tot_offdiag_extra_save_lo_S = 0
    tot_offdiag_w20_rem_lo_S = 0
    tot_offdiag_d1_hi_S = 0
    tot_offdiag_aff_newly_unlocked_S = 0
    n_pairs_total = 0
    n_pairs_improved = 0
    n_pairs_newly_unlocked_aff = 0
    n_pairs_with_odd = 0

    def process_offdiag(it1, it2, an, ad, num_n):
        nonlocal tot_offdiag_extra_save_lo_S, tot_offdiag_w20_rem_lo_S, tot_offdiag_d1_hi_S
        nonlocal tot_offdiag_aff_newly_unlocked_S
        nonlocal n_pairs_total, n_pairs_improved, n_pairs_newly_unlocked_aff, n_pairs_with_odd

        _, _, a1, b1, od1, vq1, d1 = it1
        _, _, a2, b2, od2, vq2, d2 = it2
        mult = 2
        n_pairs_total += mult

        A = a1 if a1 >= a2 else a2
        B_exp = b1 if b1 >= b2 else b2
        rho_g = rho_map[(A if A < 4 else 4, B_exp if B_exp < 2 else 2)]
        den23 = (1 << A) * (3 ** B_exp)
        tail_den = (1 << (A - 4 if A > 4 else 0)) * (3 ** (B_exp - 2 if B_exp > 2 else 0))
        aff_den = ad * 256 * 81 * tail_den

        # Compute exact W20 (D_prior = 20/17) and D1 (D_prior = 1) odd weights
        if not od1 and not od2:
            w_lo = mult * q_inv_lo[vq1 + vq2]
            w_hi = mult * q_inv_hi[vq1 + vq2]
            w1_hi = w_hi
        else:
            n_pairs_with_odd += mult
            num_d = mult
            den_d1 = Q ** (vq1 + vq2)
            den_d20 = den_d1
            for r, vx in od1.items():
                vy = od2.get(r, 0)
                mx = vx if vx >= vy else vy
                num_d *= 20
                den_d20 *= 17 * (r ** mx)
                den_d1 *= (r ** mx)
            for r, vy in od2.items():
                if r not in od1:
                    num_d *= 20
                    den_d20 *= 17 * (r ** vy)
                    den_d1 *= (r ** vy)
            w_lo = (num_d * S) // den_d20
            w_hi = cdiv(num_d * S, den_d20)
            w1_hi = cdiv(mult * S, den_d1)

        gen_lo = (w_lo * rho_g.numerator) // (rho_g.denominator * den23)
        gen_hi = cdiv(w_hi * rho_g.numerator, rho_g.denominator * den23)
        aff_hi = cdiv(w_hi * an * num_n, aff_den)
        rat_all = pair_dir_ratio_all(d1, d2)

        w20_aff_improved = aff_hi < gen_lo
        aff_used_hi = aff_hi if w20_aff_improved else gen_hi
        if rat_all < 1:
            c_all_hi = cdiv(aff_used_hi * rat_all.numerator, rat_all.denominator)
        else:
            c_all_hi = aff_hi if w20_aff_improved else gen_hi

        # Exact lower bound on what W20A-02 retained in Q_hi for this pair
        if c_all_hi < gen_lo:
            aff_used_lo = (w_lo * an * num_n) // aff_den if w20_aff_improved else gen_lo
            c_all_lo = (aff_used_lo * rat_all.numerator) // rat_all.denominator
            w20_rem_lo = c_all_lo
        else:
            w20_rem_lo = gen_lo

        # Exact D_prior = 1 upper bound (with affine + D4+ direction collision)
        gen1_hi = cdiv(w1_hi * rho_g.numerator, rho_g.denominator * den23)
        aff1_hi = cdiv(w1_hi * an * num_n, aff_den)
        d1_base_hi = aff1_hi if aff1_hi < gen1_hi else gen1_hi
        if rat_all < 1:
            d1_hi = cdiv(d1_base_hi * rat_all.numerator, rat_all.denominator)
        else:
            d1_hi = d1_base_hi

        tot_offdiag_w20_rem_lo_S += w20_rem_lo
        tot_offdiag_d1_hi_S += d1_hi

        if d1_hi < w20_rem_lo:
            extra = w20_rem_lo - d1_hi
            tot_offdiag_extra_save_lo_S += extra
            n_pairs_improved += mult
            if (not w20_aff_improved) and (aff1_hi < gen1_hi):
                n_pairs_newly_unlocked_aff += mult
                tot_offdiag_aff_newly_unlocked_S += extra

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
            if idx1 == idx2:
                n1 = len(lst1)
                for ii in range(n1):
                    it1 = lst1[ii]
                    for jj in range(ii + 1, n1):
                        process_offdiag(it1, lst1[jj], an, ad, num_n)
            else:
                for it1 in lst1:
                    for it2 in lst2:
                        process_offdiag(it1, it2, an, ad, num_n)

    return {
        "n_pairs_total": n_pairs_total,
        "n_pairs_with_odd": n_pairs_with_odd,
        "n_pairs_improved": n_pairs_improved,
        "n_pairs_newly_unlocked_aff": n_pairs_newly_unlocked_aff,
        "offdiag_w20_rem_lo_S": tot_offdiag_w20_rem_lo_S,
        "offdiag_d1_hi_S": tot_offdiag_d1_hi_S,
        "offdiag_extra_save_lo_S": tot_offdiag_extra_save_lo_S,
        "offdiag_aff_newly_unlocked_lo_S": tot_offdiag_aff_newly_unlocked_S,
    }


def main():
    t0 = perf_counter()

    # 1. Exact constants & baseline verification
    C2, n2, k_thr, a_thr = lemma_C(Q, DELTA, 2)
    require(C2 == F(73, 13804) and n2 == 8, f"C2 mismatch: {C2}, n*={n2}")

    with open(W20_JSON, encoding="utf-8") as fh:
        w20_data = json.load(fh)
    q29_w20 = [row for row in w20_data["rows"] if row["q"] == Q][0]
    Q_hi_S = int(q29_w20["q_d2p_d4all_hi_S"])
    scarf_S = int(q29_w20["stg_w20_scf_rho_ceil_S"])
    Q_hi = F(Q_hi_S, S)
    scarf = F(scarf_S, S)
    breakeven_e2 = scarf / C2

    with open(W23_JSON, encoding="utf-8") as fh:
        w23_data = json.load(fh)
    w23_diag_lo_S = int(w23_data["diagonal_subtraction_949_survivors"]["diag_after_save_lo_S"])
    w23_chg_ceil_S = int(w23_data["whole_stage_e2_bounds"]["certified_diag_subtracted"]["C2_e2_upper_ceil_S"])
    require(w23_chg_ceil_S == 35511951980457678668558, f"W23A-01 reference mismatch: {w23_chg_ceil_S}")

    # 2. Rebuild genuine B0b q=29 survivors (e <= 5,000,000)
    rho_map, _, _, _ = w20.verify_and_build_lambda(w20.RHO_JSON)
    ps_set = set(w20.h16.primes_upto(2 * CUTOFF + 1))
    _, _, _, _, ded_1d_rho, survivors, stats = w20.compute_head_pos_gcd_ded1d_and_survivors(
        Q, M_WHEEL, CUTOFF, DMAX, ps_set, rho_map
    )
    require(stats["n_surv"] == 949, f"Expected 949 survivors, got {stats['n_surv']}")

    # 3. Audit diagonal & v_q(v_q - 1) on all 949 survivors (126 with v_q >= 2)
    diag = audit_survivor_diagonal_and_vq(survivors, rho_map)
    require(diag["diag_after_save_lo_S"] == w23_diag_lo_S, "diag_after_save_lo_S mismatch vs W23A-01")
    n_vq_ge2 = sum(b["count"] for vq, b in diag["by_vq"].items() if vq >= 2)
    require(n_vq_ge2 == 126, f"Expected 126 survivors with v_q >= 2, got {n_vq_ge2}")

    # Baseline W23A-01 indicator bound (I_p in {0, 1})
    e2_ind = F(Q * Q, 2) * (Q_hi - F(diag["diag_after_save_lo_S"], S))
    chg_ind = C2 * e2_ind
    chg_ind_ceil_S = cdiv(chg_ind.numerator * S, chg_ind.denominator)
    require(chg_ind_ceil_S == w23_chg_ceil_S, f"Reproduced W23A-01 charge mismatch: {chg_ind_ceil_S}")

    # 4. Exact whole-stage (head + tail) v_q(v_q - 1) upper bounds via M_{1,no-q,rho}^(385)
    m1_noq_rho_max, m1_noq_rho_min, m1_noq_unfilt, n_qres = m1_wheel_no_q_exact(Q, M_WHEEL, rho_map=rho_map)
    # Exact geometric sums: sum_{v>=2} v(v-1) x^v = 2 x^2 / (1 - x)^3
    geom_2d_q = F(2 * Q * Q, (Q * Q - 1) ** 3)   # x = 1/q^2
    geom_1d_q = F(2 * Q, (Q - 1) ** 3)           # x = 1/q

    # Note: In Q_hi's 2D normalization, E[e_2] has prefactor q^2 / 2:
    #   (q^2 / 2) * sum_{v>=2} v(v-1) q^{-2v} * M_{1,no-q,rho}^(385)
    e2_exc_2d_head_hi = F(Q * Q, 2) * F(diag["vq_excess_2d_hi_S"], S)
    e2_exc_2d_sq_m1_head_hi = F(Q * Q, 2) * F(diag["vq_sq_m1_2d_hi_S"], S)
    e2_exc_2d_head_d1_hi = F(Q * Q, 2) * F(diag["vq_excess_2d_d1_hi_S"], S)
    e2_exc_2d_wholetail_hi = F(Q * Q, 2) * geom_2d_q * m1_noq_rho_max

    # Conservative tail-only upper bound (whole-stage minus certified non-negative head;
    # here we also show the raw tail bound without subtracting bad rows from tail):
    # Wait: for e > 5,000,000 and v_q >= 2, does the tail contain orders?
    # YES: e = 2^a 3^b u_odd q^v > 5,000,000 exists for every v >= 2 (e.g. q^2 = 841, 2^13 * 841 = 6,889,472 > 5M).
    # In fact, for v >= 2 we can bound the tail directly by whole_stage_v>=2 (no head subtraction needed if already tiny)
    # AND check the exact head share.
    e2_exc_1d_head_dprior_hi = F(1, 2) * diag["vq_excess_1d_dprior_frac"]
    e2_exc_1d_head_exact_hi = F(1, 2) * diag["vq_excess_1d_exact_frac"]
    e2_exc_1d_wholetail_hi = F(1, 2) * geom_1d_q * m1_noq_rho_max

    # 5. Off-diagonal S x S tightening (exact (Z/144Z)^2 affine + D4+ + D_prior = 1)
    offdiag = audit_offdiag_D1_and_affine_tightening(survivors, rho_map)
    offdiag_extra_lo = F(offdiag["offdiag_extra_save_lo_S"], S)
    Q_hi_tight = Q_hi - offdiag_extra_lo
    require(Q_hi_tight > F(diag["diag_after_save_lo_S"], S), "Invalid Q_hi_tight")

    # Tightened indicator bound (I_p in {0, 1})
    e2_ind_tight = F(Q * Q, 2) * (Q_hi_tight - F(diag["diag_after_save_lo_S"], S))
    chg_ind_tight = C2 * e2_ind_tight
    chg_ind_tight_ceil_S = cdiv(chg_ind_tight.numerator * S, chg_ind_tight.denominator)

    # Multiset bound (w_p = v_q * I_p):
    # (A) Baseline Q_hi + head v_q(v_q-1) excess (2D q^{-2v} weight)
    e2_multi_head2d = e2_ind + e2_exc_2d_head_hi
    chg_multi_head2d = C2 * e2_multi_head2d
    chg_multi_head2d_ceil_S = cdiv(chg_multi_head2d.numerator * S, chg_multi_head2d.denominator)

    # (B) Baseline Q_hi + whole-stage (head + tail!) v_q(v_q-1) excess (2D q^{-2v} weight)
    e2_multi_full2d = e2_ind + e2_exc_2d_wholetail_hi
    chg_multi_full2d = C2 * e2_multi_full2d
    chg_multi_full2d_ceil_S = cdiv(chg_multi_full2d.numerator * S, chg_multi_full2d.denominator)

    # (C) Baseline Q_hi + whole-stage (head + tail!) v_q(v_q-1) excess (1D q^{-v} conservative weight)
    e2_multi_full1d = e2_ind + e2_exc_1d_wholetail_hi
    chg_multi_full1d = C2 * e2_multi_full1d
    chg_multi_full1d_ceil_S = cdiv(chg_multi_full1d.numerator * S, chg_multi_full1d.denominator)

    # (D) Tightened Q_hi_tight + whole-stage (head + tail!) v_q(v_q-1) excess (2D q^{-2v} weight)
    e2_multi_tight_full2d = e2_ind_tight + e2_exc_2d_wholetail_hi
    chg_multi_tight_full2d = C2 * e2_multi_tight_full2d
    chg_multi_tight_full2d_ceil_S = cdiv(chg_multi_tight_full2d.numerator * S, chg_multi_tight_full2d.denominator)

    # (E) Tightened Q_hi_tight + whole-stage (head + tail!) v_q(v_q-1) excess (1D q^{-v} conservative weight)
    e2_multi_tight_full1d = e2_ind_tight + e2_exc_1d_wholetail_hi
    chg_multi_tight_full1d = C2 * e2_multi_tight_full1d
    chg_multi_tight_full1d_ceil_S = cdiv(chg_multi_tight_full1d.numerator * S, chg_multi_tight_full1d.denominator)

    # Verify explicit small tail example with v_q = 2 and e > 5,000,000
    # 2^13 * 29^2 = 8192 * 841 = 6,889,472 > 5,000,000
    tail_example_e = (1 << 13) * (Q ** 2)
    require(tail_example_e > CUTOFF, "Tail example not > CUTOFF")

    dt_ms = int((perf_counter() - t0) * 1000)

    by_vq_out = {}
    for vq, b in sorted(diag["by_vq"].items()):
        exc = vq * (vq - 1)
        by_vq_out[str(vq)] = {
            "count": b["count"],
            "vq_vq_minus_1": exc,
            "min_e": b["min_e"],
            "max_e": b["max_e"],
            "diag_after_save_lo_S": str(b["diag_after_save_lo_S"]),
            "diag_after_save_hi_S": str(b["diag_after_save_hi_S"]),
            "diag_d1_hi_S": str(b["diag_d1_hi_S"]),
            "excess_2d_hi_S": str(exc * b["diag_after_save_hi_S"]),
            "q2_half_excess_2d_dec": dec_str(F(Q * Q * exc * b["diag_after_save_hi_S"], 2 * S), 12),
            "half_excess_1d_dprior_dec": dec_str(F(exc, 2) * b["exact_1d_dprior_hi_frac"], 12),
            "half_excess_1d_exact_dec": dec_str(F(exc, 2) * b["exact_1d_hi_frac"], 12),
        }

    beats_all = (
        chg_ind < scarf
        and chg_ind_tight < scarf
        and chg_multi_full2d < scarf
        and chg_multi_full1d < scarf
        and chg_multi_tight_full2d < scarf
        and chg_multi_tight_full1d < scarf
    )

    payload = {
        "wave": "24B-02",
        "title": "q=29 Multiset v_q(v_q-1) Excess Audit & Off-Diagonal D_prior=1 Tightening",
        "arithmetic": "Exact int / fractions.Fraction only (0 floats, verified under python3 -O)",
        "scale_S": str(S),
        "baseline_w23a01": {
            "q": Q,
            "C2_exact": frac_str(C2),
            "n_star": n2,
            "Q_hi_S": str(Q_hi_S),
            "diag_after_save_lo_S": str(diag["diag_after_save_lo_S"]),
            "diag_after_save_hi_S": str(diag["diag_after_save_hi_S"]),
            "W20A02_Scarf_S": str(scarf_S),
            "W20A02_Scarf_dec": dec_str(scarf, 12),
            "breakeven_e2_dec": dec_str(breakeven_e2, 12),
            "indicator_e2_dec": dec_str(e2_ind, 12),
            "indicator_C2_e2_ceil_S": str(chg_ind_ceil_S),
            "indicator_C2_e2_dec": dec_str(chg_ind, 12),
            "saving_vs_scarf_dec": dec_str(scarf - chg_ind, 12),
            "saving_vs_scarf_pct": dec_str((scarf - chg_ind) * 100 / scarf, 6) + "%",
            "n_surv": stats["n_surv"],
            "n_vq_ge_2": n_vq_ge2,
        },
        "vq_breakdown_949_survivors": by_vq_out,
        "vq_excess_head_949_survivors": {
            "vq_excess_2d_lo_S": str(diag["vq_excess_2d_lo_S"]),
            "vq_excess_2d_hi_S": str(diag["vq_excess_2d_hi_S"]),
            "vq_sq_m1_2d_hi_S": str(diag["vq_sq_m1_2d_hi_S"]),
            "vq_excess_2d_d1_hi_S": str(diag["vq_excess_2d_d1_hi_S"]),
            "e2_excess_2d_head_hi_dec": dec_str(e2_exc_2d_head_hi, 12),
            "C2_e2_excess_2d_head_hi_dec": dec_str(C2 * e2_exc_2d_head_hi, 12),
            "e2_excess_2d_sq_m1_head_hi_dec": dec_str(e2_exc_2d_sq_m1_head_hi, 12),
            "e2_excess_2d_head_d1_hi_dec": dec_str(e2_exc_2d_head_d1_hi, 12),
            "e2_excess_1d_head_dprior_hi_dec": dec_str(e2_exc_1d_head_dprior_hi, 12),
            "C2_e2_excess_1d_head_dprior_hi_dec": dec_str(C2 * e2_exc_1d_head_dprior_hi, 12),
            "e2_excess_1d_head_exact_hi_dec": dec_str(e2_exc_1d_head_exact_hi, 12),
            "top_10_vq_ge2_survivors": diag["top_10_vq_ge2"],
        },
        "tail_e_gt_5M_vq_audit": {
            "does_tail_contain_vq_ge_2_orders": True,
            "example_tail_order_vq2": f"2^13 * 29^2 = {tail_example_e} > {CUTOFF}",
            "n_q_residues_mod_385": n_qres,
            "m1_no_q_rho_max_dec": dec_str(m1_noq_rho_max, 12),
            "m1_no_q_rho_min_dec": dec_str(m1_noq_rho_min, 12),
            "m1_no_q_unfiltered_dec": dec_str(m1_noq_unfilt, 12),
            "geom_sum_2d_q_exact": frac_str(geom_2d_q),
            "geom_sum_2d_q_dec": dec_str(geom_2d_q, 12),
            "geom_sum_1d_q_exact": frac_str(geom_1d_q),
            "geom_sum_1d_q_dec": dec_str(geom_1d_q, 12),
            "wholetail_upper_2d_e2_dec": dec_str(e2_exc_2d_wholetail_hi, 12),
            "wholetail_upper_2d_C2_e2_dec": dec_str(C2 * e2_exc_2d_wholetail_hi, 12),
            "wholetail_upper_1d_e2_dec": dec_str(e2_exc_1d_wholetail_hi, 12),
            "wholetail_upper_1d_C2_e2_dec": dec_str(C2 * e2_exc_1d_wholetail_hi, 12),
            "note": (
                "Yes, orders with e > 5,000,000 and v_q >= 2 exist (so tail v_q(v_q-1) mass is NOT identically zero). "
                "However, the ENTIRE whole-stage (head + tail combined, without subtracting any bad rows) "
                "v_q(v_q-1) excess is bounded above by 0.007755 (2D q^-2v) / 0.008586 (1D q^-v) in E[e_2] "
                "(0.0000410 / 0.0000454 in C_2*E[e_2]), which is ~12.3x-13.6x smaller than the W23A-01 q=29 margin "
                "below W20A-02 Scarf (0.000557)."
            ),
        },
        "offdiag_D1_affine_tightening": {
            "soundness_note": (
                "Applied strictly to off-diagonal S x S pairs (ii < jj, mult = 2), 100% disjoint from "
                "corr_pos_gcd_w20_lo (bad rows only) and W23A-01 diagonal (ii == jj). Subtracts "
                "max(0, w20_rem_lo - d1_hi) so W20A-02 comb_all_save_lo is never double-counted."
            ),
            "n_pairs_total": offdiag["n_pairs_total"],
            "n_pairs_with_odd": offdiag["n_pairs_with_odd"],
            "n_pairs_improved": offdiag["n_pairs_improved"],
            "n_pairs_newly_unlocked_aff": offdiag["n_pairs_newly_unlocked_aff"],
            "offdiag_w20_rem_lo_S": str(offdiag["offdiag_w20_rem_lo_S"]),
            "offdiag_d1_hi_S": str(offdiag["offdiag_d1_hi_S"]),
            "offdiag_extra_save_lo_S": str(offdiag["offdiag_extra_save_lo_S"]),
            "offdiag_extra_save_lo_dec": dec_S(offdiag["offdiag_extra_save_lo_S"], 12),
            "q2_half_extra_save_lo_dec": dec_str(F(Q * Q, 2) * offdiag_extra_lo, 12),
            "C2_extra_save_lo_dec": dec_str(C2 * F(Q * Q, 2) * offdiag_extra_lo, 12),
            "offdiag_aff_newly_unlocked_lo_S": str(offdiag["offdiag_aff_newly_unlocked_lo_S"]),
            "Q_hi_tight_S": str(Q_hi_S - offdiag["offdiag_extra_save_lo_S"]),
        },
        "certified_comparisons": {
            "indicator_baseline_w23a01": {
                "e2_dec": dec_str(e2_ind, 12),
                "C2_e2_ceil_S": str(chg_ind_ceil_S),
                "C2_e2_dec": dec_str(chg_ind, 12),
                "beats_W20A02_Scarf": chg_ind < scarf,
                "delta_vs_scarf_pct": dec_str((chg_ind - scarf) * 100 / scarf, 4) + "%",
            },
            "indicator_tightened_D1_offdiag": {
                "e2_dec": dec_str(e2_ind_tight, 12),
                "C2_e2_ceil_S": str(chg_ind_tight_ceil_S),
                "C2_e2_dec": dec_str(chg_ind_tight, 12),
                "beats_W20A02_Scarf": chg_ind_tight < scarf,
                "delta_vs_scarf_pct": dec_str((chg_ind_tight - scarf) * 100 / scarf, 4) + "%",
            },
            "multiset_baseline_head2d": {
                "e2_dec": dec_str(e2_multi_head2d, 12),
                "C2_e2_ceil_S": str(chg_multi_head2d_ceil_S),
                "C2_e2_dec": dec_str(chg_multi_head2d, 12),
                "beats_W20A02_Scarf": chg_multi_head2d < scarf,
                "delta_vs_scarf_pct": dec_str((chg_multi_head2d - scarf) * 100 / scarf, 4) + "%",
            },
            "multiset_baseline_wholetail_2d": {
                "e2_dec": dec_str(e2_multi_full2d, 12),
                "C2_e2_ceil_S": str(chg_multi_full2d_ceil_S),
                "C2_e2_dec": dec_str(chg_multi_full2d, 12),
                "beats_W20A02_Scarf": chg_multi_full2d < scarf,
                "delta_vs_scarf_pct": dec_str((chg_multi_full2d - scarf) * 100 / scarf, 4) + "%",
            },
            "multiset_baseline_wholetail_1d_conservative": {
                "e2_dec": dec_str(e2_multi_full1d, 12),
                "C2_e2_ceil_S": str(chg_multi_full1d_ceil_S),
                "C2_e2_dec": dec_str(chg_multi_full1d, 12),
                "beats_W20A02_Scarf": chg_multi_full1d < scarf,
                "delta_vs_scarf_pct": dec_str((chg_multi_full1d - scarf) * 100 / scarf, 4) + "%",
            },
            "multiset_tightened_D1_wholetail_2d": {
                "e2_dec": dec_str(e2_multi_tight_full2d, 12),
                "C2_e2_ceil_S": str(chg_multi_tight_full2d_ceil_S),
                "C2_e2_dec": dec_str(chg_multi_tight_full2d, 12),
                "beats_W20A02_Scarf": chg_multi_tight_full2d < scarf,
                "delta_vs_scarf_pct": dec_str((chg_multi_tight_full2d - scarf) * 100 / scarf, 4) + "%",
            },
            "multiset_tightened_D1_wholetail_1d_conservative": {
                "e2_dec": dec_str(e2_multi_tight_full1d, 12),
                "C2_e2_ceil_S": str(chg_multi_tight_full1d_ceil_S),
                "C2_e2_dec": dec_str(chg_multi_tight_full1d, 12),
                "beats_W20A02_Scarf": chg_multi_tight_full1d < scarf,
                "delta_vs_scarf_pct": dec_str((chg_multi_tight_full1d - scarf) * 100 / scarf, 4) + "%",
            },
        },
        "verdict": {
            "beats_W20A02_Scarf_under_BOTH_I_p_and_multiset_vq": beats_all,
            "status": "PASS_BEATS_SCARF_BOTH_WEIGHTINGS" if beats_all else "CHECK_MARGIN",
            "runtime_ms": dt_ms,
        },
    }

    out_dir = os.path.dirname(os.path.abspath(__file__))
    out_json = os.path.join(out_dir, "w24b02_q29_vq_audit_results.json")
    with open(out_json, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)

    print("=" * 100)
    print("WAVE 24B-02: q=29 MULTISET v_q(v_q-1) EXCESS AUDIT & OFF-DIAGONAL D_prior=1 TIGHTENING")
    print("=" * 100)
    print(f"W20A-02 Scarf (q=29)                      = {dec_str(scarf, 12)}  (ceil_S={scarf_S})")
    print(f"W23A-01 Baseline I_p in {{0,1}}             = {dec_str(chg_ind, 12)}  (ceil_S={chg_ind_ceil_S}, {dec_str((chg_ind - scarf)*100/scarf, 4)}%)")
    print("-" * 100)
    print("Survivor v_q breakdown (total 949, v_q >= 2 count = 126):")
    for vq_s, b in by_vq_out.items():
        print(f"  v_q={vq_s}: n={b['count']:3d}, vq(vq-1)={b['vq_vq_minus_1']:2d}, "
              f"q^2/2*exc_2d={b['q2_half_excess_2d_dec']}, 1/2*exc_1d_dprior={b['half_excess_1d_dprior_dec']}")
    print("-" * 100)
    print(f"Head 949 v_q(v_q-1) excess (2D q^-2v)     : E[e2]+={dec_str(e2_exc_2d_head_hi, 10)}, C2*E[e2]+={dec_str(C2*e2_exc_2d_head_hi, 10)}")
    print(f"Head 949 v_q(v_q-1) excess (1D q^-v)      : E[e2]+={dec_str(e2_exc_1d_head_dprior_hi, 10)}, C2*E[e2]+={dec_str(C2*e2_exc_1d_head_dprior_hi, 10)}")
    print(f"Whole-stage (head+tail) M1_noq_rho_max    : {dec_str(m1_noq_rho_max, 8)} (n_qres={n_qres})")
    print(f"Whole-stage v_q(v_q-1) upper (2D q^-2v)   : E[e2]+={dec_str(e2_exc_2d_wholetail_hi, 10)}, C2*E[e2]+={dec_str(C2*e2_exc_2d_wholetail_hi, 10)}")
    print(f"Whole-stage v_q(v_q-1) upper (1D q^-v)    : E[e2]+={dec_str(e2_exc_1d_wholetail_hi, 10)}, C2*E[e2]+={dec_str(C2*e2_exc_1d_wholetail_hi, 10)}")
    print("-" * 100)
    print(f"Off-diag SxS D_prior=1+aff extra save_lo  : {dec_S(offdiag['offdiag_extra_save_lo_S'], 12)} (S={offdiag['offdiag_extra_save_lo_S']})")
    print(f"  pairs improved={offdiag['n_pairs_improved']}/{offdiag['n_pairs_total']} (newly unlocked aff={offdiag['n_pairs_newly_unlocked_aff']})")
    print(f"  -> E[e2] saving = {dec_str(F(Q*Q,2)*offdiag_extra_lo, 10)}, C2*E[e2] saving = {dec_str(C2*F(Q*Q,2)*offdiag_extra_lo, 10)}")
    print("-" * 100)
    print(f"I_p in {{0,1}} (tightened D1 offdiag)       = {dec_str(chg_ind_tight, 12)}  (ceil_S={chg_ind_tight_ceil_S}, {dec_str((chg_ind_tight - scarf)*100/scarf, 4)}%)")
    print(f"Multiset w_p=v_q*I_p (W23A-01 + full 2D)  = {dec_str(chg_multi_full2d, 12)}  (ceil_S={chg_multi_full2d_ceil_S}, {dec_str((chg_multi_full2d - scarf)*100/scarf, 4)}%)")
    print(f"Multiset w_p=v_q*I_p (W23A-01 + full 1D)  = {dec_str(chg_multi_full1d, 12)}  (ceil_S={chg_multi_full1d_ceil_S}, {dec_str((chg_multi_full1d - scarf)*100/scarf, 4)}%)")
    print(f"Multiset w_p=v_q*I_p (tight D1 + full 2D) = {dec_str(chg_multi_tight_full2d, 12)}  (ceil_S={chg_multi_tight_full2d_ceil_S}, {dec_str((chg_multi_tight_full2d - scarf)*100/scarf, 4)}%)")
    print(f"Multiset w_p=v_q*I_p (tight D1 + full 1D) = {dec_str(chg_multi_tight_full1d, 12)}  (ceil_S={chg_multi_tight_full1d_ceil_S}, {dec_str((chg_multi_tight_full1d - scarf)*100/scarf, 4)}%)")
    print("=" * 100)
    print(f"VERDICT: {payload['verdict']['status']} (beats BOTH I_p and multiset w_p = v_q*I_p? {beats_all})")
    print(f"Runtime: {dt_ms} ms | Saved: {out_json}")
    for path in (os.path.abspath(__file__), out_json):
        with open(path, "rb") as fh:
            h = hashlib.sha256(fh.read()).hexdigest()
        print(f"SHA-256 {path}: {h}")


if __name__ == "__main__":
    main()
