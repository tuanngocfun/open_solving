#!/usr/bin/env python3
"""Wave 18A-06: Coupled-Base Positive GCD Decomposition (D2) + Deterministic Direction Buckets (D4).

Implements on diagnostics q in {29, 83, 503, 1009} under ONE pinned schedule
(delta = 3/20, D_r = 20/17, charge_den = 4*delta*(1-delta) = 51/100, M = 385 = 5*7*11):
  1. Exact verification of the 15 base mixed differences lambda(s,t) >= 0 from rho_table.json
     and exact geometric telescoping reconstruction (45 cases).
  2. Section D2: Coupled-base positive mixed-difference + odd-coordinate gcd convolution
       Sum_{s,t,d_odd} lambda(s,t) * h_odd(d_odd) * Delta(s,t,d_odd) * (2*M_lo(s,t,d_odd) - Delta(s,t,d_odd))
     with exact integer complex ball arithmetic at B = 10^40 and output scale S = 10^24.
     Zero float64 enters any certified bound; zero bare assert statements.
  3. Section D4: Deterministic direction-collision buckets at prime-power depth for r in {5, 7, 11}:
       (a) Exact telescoping formula on known surviving primes e <= e_cut with exact gcd(det_r, r^{t_r})
           combined cleanly with exact (Z/144Z)^2 affine savings via CRT (zero double counting,
           zero D_r squaring).
       (b) Exact mod-r direction bucket summary Sum K_c^2 + 2*U*max(K_c) + U^2 (zero uniform-gradient assumption).

Note: All certified upper bounds round UP (cdiv); all subtracted lower bounds round DOWN (fdiv).
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt
from time import perf_counter
import argparse
import hashlib
import json
import os
import sys

# Reuse exact ball arithmetic, character basis, and smooth-order/affine helpers from Wave 17/15.
W17_DIR = "/working_dir/c_f1747e554a7d588a/wave17_pkg/03_cardinality_free_wave17"
W15B03_DIR = "/working_dir/c_57752a0240576781/master/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine"
RHO_JSON = "/working_dir/c_f1747e554a7d588a/wave18_council/rho_table.json"
W17_HEAVY_JSON = os.path.join(W17_DIR, "w17a01_heavy16_results.json")
W17_MID_JSON = os.path.join(W17_DIR, "w17a02_midband_results.json")

sys.path.insert(0, W17_DIR)
sys.path.insert(0, W15B03_DIR)

import w17a01_heavy16_m385 as w17
import w15b03_heavy16 as h16
import w15b03_affine_intersections as aff

# ---------- Pinned Schedule Constants ----------
S = 10 ** 24
B = 10 ** 40
DELTA = F(3, 20)
D_PRIOR = F(20, 17)
CHARGE_DEN = F(51, 100)  # 4 * delta * (1 - delta)
D0 = F(5184, 2257)
M_WHEEL = 385  # 5 * 7 * 11
DIR_PRIMES = (5, 7, 11)

BALL_ZERO = w17.BALL_ZERO
BALL_ONE = w17.BALL_ONE
b_add = w17.b_add
b_sub = w17.b_sub
b_mul = w17.b_mul
b_pow = w17.b_pow
b_scale_frac = w17.b_scale_frac
cdiv = w17.cdiv
fdiv = w17.fdiv


def check(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def fmt_dec(scaled_int, scale=S, places=8):
    """Exact decimal string formatting from scaled integer — zero float64."""
    neg = scaled_int < 0
    v = -scaled_int if neg else scaled_int
    q, r = divmod(v, scale)
    frac_scaled = (r * (10 ** places)) // scale
    return f"{'-' if neg else ''}{q}.{frac_scaled:0{places}d}"


def fmt_pct_num(num, den, places=4):
    """Exact percentage string formatting (100 * num / den) — zero float64."""
    if den == 0:
        return "0." + "0" * places + "%"
    neg = (num < 0) ^ (den < 0)
    an = -num if num < 0 else num
    ad = -den if den < 0 else den
    scaled = (an * 100 * (10 ** places)) // ad
    q, r = divmod(scaled, 10 ** places)
    return f"{'-' if neg else ''}{q}.{r:0{places}d}%"


def verify_and_build_lambda(rho_path):
    """Load rho_table.json, verify all 15 mixed differences lambda(s,t) >= 0 and 45 telescoping cases."""
    data = json.loads(open(rho_path).read())
    rho = {(x["A"], x["B"]): F(x["rho_exact"]) for x in data["buckets"].values()}
    check(set(rho.keys()) == set(product(range(5), range(3))), "rho grid incomplete")

    def f_base(a, b):
        return rho[(min(a, 4), min(b, 2))] / (F(2) ** a) / (F(3) ** b)

    def lam_fn(s, t):
        return f_base(s, t) - f_base(s + 1, t) - f_base(s, t + 1) + f_base(s + 1, t + 1)

    lam_base = {}
    for s in range(5):
        for t in range(3):
            lv = lam_fn(s, t)
            check(lv >= 0, f"Negative mixed difference at ({s},{t}): {lv}")
            lam_base[(s, t)] = lv

    # Exact geometric telescoping check across (A, B) in [0..8] x [0..4] (45 cases)
    n_cases = 0
    for A, B_exp in product(range(9), range(5)):
        acc = F(0)
        for a in range(A, max(A, 4) + 1):
            for b in range(B_exp, max(B_exp, 2) + 1):
                acc += lam_fn(a, b) * (2 if a >= 4 else 1) * (F(3, 2) if b >= 2 else 1)
        check(acc == f_base(A, B_exp), f"Telescoping mismatch at ({A},{B_exp})")
        n_cases += 1

    return rho, lam_base, lam_fn, n_cases


def odd_divisor_weights(fac_odd, d_max):
    """Yield (d_odd, h_odd(d_odd)) for odd divisors d_odd <= d_max of u_odd(e).

    Exact multiplicative odd-coordinate gcd-convolution weights with D_r = 20/17:
      h_odd(1) = 1
      h_odd(r^1) = r / D_r - 1 = 17*r/20 - 1
      h_odd(r^v) = (r^v - r^{v-1}) / D_r  (v >= 2)
    """
    items = [(r, v) for r, v in fac_odd if r >= 5]
    out = [(1, F(1))]
    inv_D = F(1) / D_PRIOR  # 17/20
    for r, v_max in items:
        opts = []
        p_pow = 1
        for v in range(1, v_max + 1):
            prev_pow = p_pow
            p_pow *= r
            if p_pow > d_max:
                break
            if v == 1:
                hv = inv_D * r - 1
            else:
                hv = inv_D * (p_pow - prev_pow)
            check(hv > 0, f"Nonpositive h_odd at {r}^{v}: {hv}")
            opts.append((p_pow, hv))
        if not opts:
            continue
        new_out = list(out)
        for d_cur, h_cur in out:
            for r_pow, h_r in opts:
                nd = d_cur * r_pow
                if nd <= d_max:
                    new_out.append((nd, h_cur * h_r))
        out = new_out
    return out


def build_base_prefix_vectors_ball(psi, c1, c2, s_max, t_max):
    """Precompute exact ball 1D DFT vectors B_{a<=s, b<=t}[c] for 0 <= s <= s_max, 0 <= t <= t_max.

    Built via 2D prefix sums over exact point vectors B_{a==a0, b==b0}[c], so every
    (s, t) vector is an exact finite sum with zero geometric tail approximation.
    """
    M = len(psi)
    # Point vectors for (a, b) with 0 <= a <= s_max, 0 <= b <= t_max
    # i=1 allowed iff a >= 1 and not (a >= 3 and b >= 1)
    # i=2 allowed iff (a == 0 and b == 0) or (a >= 2 and b >= 1)
    # Build 2D prefix sum table: pref[(s, t)] is list of length M
    pref = {}
    for a in range(s_max + 1):
        for b in range(t_max + 1):
            has_i1 = (a >= 1) and not (a >= 3 and b >= 1)
            has_i2 = (a == 0 and b == 0) or (a >= 2 and b >= 1)
            if has_i1 or has_i2:
                # 2^{-A} * 3^{-B} is carried inside lambda(s,t); do NOT divide by 2^a * 3^b here!
                pt = [BALL_ZERO] * M
                for c in range(M):
                    acc = BALL_ZERO
                    f2 = b_pow(psi[c][2], a) if a > 0 else BALL_ONE
                    f3 = b_pow(psi[c][3], b) if b > 0 else BALL_ONE
                    f23 = b_mul(f2, f3)
                    if has_i1:
                        acc = b_add(acc, b_mul(c1[c], f23))
                    if has_i2:
                        acc = b_add(acc, b_mul(c2[c], f23))
                    pt[c] = acc
            else:
                pt = None

            if a == 0 and b == 0:
                pref[(0, 0)] = pt if pt is not None else [BALL_ZERO] * M
            elif a == 0:
                prev = pref[(0, b - 1)]
                pref[(0, b)] = prev if pt is None else [b_add(prev[c], pt[c]) for c in range(M)]
            elif b == 0:
                prev = pref[(a - 1, 0)]
                pref[(a, 0)] = prev if pt is None else [b_add(prev[c], pt[c]) for c in range(M)]
            else:
                p1 = pref[(a - 1, b)]
                p2 = pref[(a, b - 1)]
                p12 = pref[(a - 1, b - 1)]
                if pt is None:
                    pref[(a, b)] = [b_sub(b_add(p1[c], p2[c]), p12[c]) for c in range(M)]
                else:
                    pref[(a, b)] = [b_add(b_sub(b_add(p1[c], p2[c]), p12[c]), pt[c]) for c in range(M)]
    return pref


def get_direction_at_prime_power(p, e, r, v):
    """Exact projective direction (g0, g1) in P^1(Z/r^v Z) for line L(k, l) = 0 mod r^v.

    For genuine order e with v = v_r(e) >= 1:
      a = 2^{e/r^v} mod p, b = 3^{e/r^v} mod p have joint order r^v.
      Returns normalized (1, lam) if ord(a) == r^v, else (mu, 1) with r | mu.
    """
    mod = r ** v
    step = e // mod
    a = pow(2, step, p)
    b = pow(3, step, p)
    if pow(a, mod // r, p) != 1:
        # a generates the cyclic subgroup of order r^v; solve a^lam == b (mod p) via Pohlig-Hellman
        lam = discrete_log_prime_power(a, b, r, v, p)
        return (1, lam, mod)
    else:
        # b must generate the cyclic subgroup of order r^v; solve b^mu == a (mod p)
        mu = discrete_log_prime_power(b, a, r, v, p)
        return (mu, 1, mod)


def discrete_log_prime_power(gen, target, r, v, p):
    """Exact discrete log x in [0, r^v - 1] with gen^x == target (mod p), ord_p(gen) = r^v."""
    # Baby table for order r
    g_base = pow(gen, r ** (v - 1), p)
    tbl = {}
    cur = 1
    for d in range(r):
        tbl[cur] = d
        cur = (cur * g_base) % p
    x = 0
    g_inv = pow(gen, p - 2, p)
    cur_t = target
    r_pow = 1
    for k in range(v):
        h = pow(cur_t, r ** (v - 1 - k), p)
        if h not in tbl:
            raise RuntimeError(f"dlog failed for p={p}, r={r}, v={v}, k={k}")
        d = tbl[h]
        x += d * r_pow
        if d:
            cur_t = (cur_t * pow(g_inv, d * r_pow, p)) % p
        r_pow *= r
    check(pow(gen, x, p) == target, f"dlog verify failed for p={p}, r={r}, v={v}")
    return x


def dir_collision_factor(g1, g2, r):
    """Exact rational ratio r^{-t} * gcd(det(g1, g2), r^t) for two directions at prime r.

    g1 = (a1, b1, r^v1), g2 = (a2, b2, r^v2). Let t = min(v1, v2).
    """
    a1, b1, m1 = g1
    a2, b2, m2 = g2
    mt = m1 if m1 <= m2 else m2
    det = (a1 * b2 - a2 * b1) % mt
    g = gcd(det, mt)
    return F(g, mt)


def compute_head_pos_gcd_and_survivors(q, M, cutoff, d_max, ps_set):
    """Exact rational Delta(s, t, d_odd), h_odd(d_odd), and genuine surviving primes."""
    delta_std = defaultdict(F)       # keyed by (s, t, d_odd) -> sum of w_odd * k_bad / e (NO s,t prefix yet; exact (a,b,d_odd))
    delta_abd = defaultdict(F)       # keyed by (a, b, d_odd)
    h_odd_map = {1: F(1)}
    survivors = []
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
            if p not in ps_set:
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
        if a > max_a_bad:
            max_a_bad = a
        if b > max_b_bad:
            max_b_bad = b
        u_odd = e // ((1 << a) * (3 ** b))
        # 2^{-A} * 3^{-B} is carried inside lambda(s,t), so row weight is k_bad * odd_w / u_odd.
        w = F(k_bad, u_odd) * odd_w
        dlist = odd_divisor_weights(fac, d_max)
        # Check if any odd divisor exceeded d_max
        if u_odd > d_max:
            tail_d_odd_orders += 1
        for d_odd, hd in dlist:
            delta_abd[(a, b, d_odd)] += w
            h_odd_map[d_odd] = hd
            d_odd_set.add(d_odd)

    return delta_abd, h_odd_map, sorted(d_odd_set), survivors, {
        "n_gen": n_gen,
        "n_adm": n_adm,
        "n_bad": n_bad,
        "n_surv": len(survivors),
        "tail_d_odd_orders": tail_d_odd_orders,
        "max_a_bad": max_a_bad,
        "max_b_bad": max_b_bad,
    }


def compute_pos_gcd_correction_lo(q, M, psi, prior_ps, d_odd_list, delta_abd, h_odd_map,
                                  pref_vecs, lam_fn, s_max, t_max):
    """Compute exact certified S=10^24 LOWER bound on Section D2 positive-gcd subtraction:

        corr_pos_gcd_lo = Sum_{s=0}^{s_max} Sum_{t=0}^{t_max} Sum_{d_odd in d_odd_list}
                            lambda(s,t) * h_odd(d_odd) * Delta(s,t,d_odd) * (2*M_lo(s,t,d_odd) - Delta(s,t,d_odd))

    with exact ball arithmetic for M_lo(s, t, d_odd) and zero double subtraction.
    """
    odd_ps = [r for r in prior_ps if r >= 5]
    f0_cache = {}
    full_odd = [BALL_ONE] * M
    for r in odd_ps:
        rmod = r % M
        arr = [w17.local_f_1d_ball(r, 0, psi[c][rmod], D_PRIOR) for c in range(M)]
        f0_cache[r] = arr
        for c in range(M):
            full_odd[c] = b_mul(full_odd[c], arr[c])
    qmod = q % M
    fq = [w17.local_f_1d_q_ball(q, psi[c][qmod]) for c in range(M)]
    full_odd_q = [b_mul(full_odd[c], fq[c]) for c in range(M)]

    rest_cache = {(): full_odd_q}
    fv_cache = {}

    # Organize delta_abd by d_odd for fast 2D prefix sums
    by_d = defaultdict(list)
    for (a, b, d_odd), w in delta_abd.items():
        if a <= s_max and b <= t_max:
            by_d[d_odd].append((a, b, w))

    # Precompute lam(s, t) matrix
    lam_mat = {(s, t): lam_fn(s, t) for s in range(s_max + 1) for t in range(t_max + 1)}

    total_corr_lo = 0
    n_classes_used = 0
    for d_odd in d_odd_list:
        pts = by_d.get(d_odd)
        if not pts:
            continue
        # Build exact Delta(s, t, d_odd) as 2D prefix sum over (a <= s, b <= t)
        delta_grid = [[F(0)] * (t_max + 1) for _ in range(s_max + 1)]
        for a, b, w in pts:
            delta_grid[a][b] += w
        for s in range(s_max + 1):
            for t in range(t_max + 1):
                val = delta_grid[s][t]
                if s > 0:
                    val += delta_grid[s - 1][t]
                if t > 0:
                    val += delta_grid[s][t - 1]
                if s > 0 and t > 0:
                    val -= delta_grid[s - 1][t - 1]
                delta_grid[s][t] = val

        # Build odd 1D DFT vector tab[c] for d_odd (exact ball)
        if d_odd == 1:
            tab = full_odd_q
        else:
            fac = dict(h16.factors(d_odd))
            odd_items = tuple(sorted(fac.items()))
            odd_primes = tuple(r for r, _ in odd_items)
            if odd_primes not in rest_cache:
                excl = set(odd_primes)
                tvec = list(fq)
                for r in odd_ps:
                    if r not in excl:
                        arr = f0_cache[r]
                        for c in range(M):
                            tvec[c] = b_mul(tvec[c], arr[c])
                rest_cache[odd_primes] = tvec
            tab = list(rest_cache[odd_primes])
            for r, v in odd_items:
                if (r, v) not in fv_cache:
                    rmod = r % M
                    fv_cache[(r, v)] = [w17.local_f_1d_ball(r, v, psi[c][rmod], D_PRIOR) for c in range(M)]
                arr = fv_cache[(r, v)]
                for c in range(M):
                    tab[c] = b_mul(tab[c], arr[c])

        hd = h_odd_map[d_odd]
        h_num, h_den = hd.numerator, hd.denominator
        d_acc = 0
        for s in range(s_max + 1):
            for t in range(t_max + 1):
                d_frac = delta_grid[s][t]
                if d_frac == 0:
                    continue
                d_lo = (d_frac.numerator * S) // d_frac.denominator
                bvec = pref_vecs[(s, t)]
                re_sum = 0
                rad_sum = 0
                for c in range(M):
                    prod_ball = b_mul(bvec[c], tab[c])
                    re_sum += prod_ball[0]
                    rad_sum += prod_ball[2]
                m_lo = fdiv((re_sum - rad_sum) * S, B)
                if d_lo > m_lo:
                    raise RuntimeError(
                        f"Invalid D2 subtraction q={q} d_odd={d_odd} ({s},{t}): d_lo={d_lo} > m_lo={m_lo}"
                    )
                lam_st = lam_mat[(s, t)]
                # Exact floor of lam(s,t) * d_lo * (2*m_lo - d_lo) / S
                num_term = lam_st.numerator * d_lo * (2 * m_lo - d_lo)
                den_term = lam_st.denominator * S
                d_acc += num_term // den_term
                n_classes_used += 1
        total_corr_lo += (h_num * d_acc) // h_den

    return total_corr_lo, n_classes_used


def compute_affine_and_dir_kk_exact(q, survivors, rho_map, alpha_cache, h2_cache, h3_cache):
    """Compute exact S=10^24 surviving-head savings with BOTH:
      - Wave 17 affine-only savings (Z/144Z)^2
      - Wave 18 D4 deterministic direction-collision savings on r in {5, 7, 11} (exact gcd(det_r, r^{t_r}))
      - Combined CRT affine + deterministic direction-collision savings (NO double counting!)
      - Per-prime r in {5, 7, 11} mod-r direction bucket diagnostics (K_c, sum K_c^2, max K_c)

    Returns dict of exact scaled S=10^24 integers and bucket stats.
    """
    if not survivors:
        return {
            "gen_lo_S": 0,
            "aff_save_lo_S": 0,
            "dir_only_save_lo_S": 0,
            "comb_save_lo_S": 0,
            "dir_incr_over_aff_lo_S": 0,
            "n_pairs_aff_imp": 0,
            "n_pairs_dir_imp": 0,
            "buckets_r": {},
        }

    items = []
    for p, e, i, a, b, fac, odd_w in survivors:
        g2 = aff.normalize_grad(aff.get_gradient(p, e, 2, 4))
        g3 = aff.normalize_grad(aff.get_gradient(p, e, 3, 2))
        odd_dict = {r: k for r, k in fac if r >= 5}
        vq = 0
        tmp = e
        while tmp % q == 0:
            tmp //= q
            vq += 1
        # Exact prime-power directions at r in {5, 7, 11}
        dirs = {}
        for r in DIR_PRIMES:
            vr = odd_dict.get(r, 0)
            if vr >= 1:
                dirs[r] = get_direction_at_prime_power(p, e, r, vr)
        items.append((g2, g3, a, b, odd_dict, vq, dirs))

    # Group by (g2, g3) for affine alpha_H caching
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

    q_inv_lo = {v: S // (q ** v) for v in range(1, 30)}
    q_inv_hi = {v: cdiv(S, q ** v) for v in range(1, 30)}

    def w_odd_bounds(od1, vq1, od2, vq2, mult):
        if not od1 and not od2:
            return mult * q_inv_lo[vq1 + vq2], mult * q_inv_hi[vq1 + vq2]
        num_d = mult
        den_d = q ** (vq1 + vq2)
        for r, vx in od1.items():
            vy = od2.get(r, 0)
            mx = vx if vx >= vy else vy
            num_d *= 20
            den_d *= 17 * (r ** mx)
        for r, vy in od2.items():
            if r not in od1:
                num_d *= 20
                den_d *= 17 * (r ** vy)
        ns = num_d * S
        return ns // den_d, cdiv(ns, den_d)

    def pair_dir_ratio(dirs1, dirs2):
        if not dirs1 or not dirs2:
            return F(1)
        rat = F(1)
        for r in DIR_PRIMES:
            g1 = dirs1.get(r)
            g2 = dirs2.get(r)
            if g1 is not None and g2 is not None:
                rat *= dir_collision_factor(g1, g2, r)
        return rat

    d0_num, d0_den = D0.numerator, D0.denominator
    tot_gen_lo = 0
    tot_aff_save_lo = 0
    tot_dir_only_save_lo = 0
    tot_comb_save_lo = 0
    tot_dir_incr_lo = 0
    n_aff_imp = 0
    n_dir_imp = 0

    def process_pair(it1, it2, mult, an, ad, num_n):
        nonlocal tot_gen_lo, tot_aff_save_lo, tot_dir_only_save_lo
        nonlocal tot_comb_save_lo, tot_dir_incr_lo, n_aff_imp, n_dir_imp
        _, _, a1, b1, od1, vq1, d1 = it1
        _, _, a2, b2, od2, vq2, d2 = it2
        A = a1 if a1 >= a2 else a2
        B_exp = b1 if b1 >= b2 else b2
        rho_g = rho_map[(A if A < 4 else 4, B_exp if B_exp < 2 else 2)]
        w_lo, w_hi = w_odd_bounds(od1, vq1, od2, vq2, mult)
        den23 = (1 << A) * (3 ** B_exp)

        gen_lo = (w_lo * rho_g.numerator) // (rho_g.denominator * den23)
        gen_hi = cdiv(w_hi * rho_g.numerator, rho_g.denominator * den23)
        tail_den = (1 << (A - 4 if A > 4 else 0)) * (3 ** (B_exp - 2 if B_exp > 2 else 0))
        aff_den = ad * 256 * 81 * tail_den
        aff_hi = cdiv(w_hi * an * num_n, aff_den)
        dir_rat = pair_dir_ratio(d1, d2)

        tot_gen_lo += gen_lo
        aff_used_hi = aff_hi if aff_hi < gen_lo else gen_hi
        if aff_hi < gen_lo:
            tot_aff_save_lo += (gen_lo - aff_hi)
            n_aff_imp += mult

        if dir_rat < 1:
            n_dir_imp += mult
            dir_only_hi = cdiv(gen_hi * dir_rat.numerator, dir_rat.denominator)
            if dir_only_hi < gen_lo:
                tot_dir_only_save_lo += (gen_lo - dir_only_hi)
            comb_hi = cdiv(aff_used_hi * dir_rat.numerator, dir_rat.denominator)
            if comb_hi < gen_lo:
                tot_comb_save_lo += (gen_lo - comb_hi)
            # Certified incremental gain strictly on top of affine-used bound
            aff_used_lo = (w_lo * an * num_n) // aff_den if aff_hi < gen_lo else gen_lo
            if comb_hi < aff_used_lo:
                tot_dir_incr_lo += (aff_used_lo - comb_hi)
        else:
            if aff_hi < gen_lo:
                tot_comb_save_lo += (gen_lo - aff_hi)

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
                    for jj in range(ii, n1):
                        process_pair(it1, lst1[jj], 1 if ii == jj else 2, an, ad, num_n)
            else:
                for it1 in lst1:
                    for it2 in lst2:
                        process_pair(it1, it2, 2, an, ad, num_n)

    # Exact mod-r deterministic direction-bucket diagnostics (Codex Section D4: Sum K_c^2 + 2 U max K_c + U^2)
    # Note: D_r = 20/17 is factored out ONCE per prime r (NOT squared!).
    buckets_r = {}
    for r in DIR_PRIMES:
        k_by_c = defaultdict(F)
        cnt_by_c = defaultdict(int)
        for p, e, i, a, b, fac, odd_w in survivors:
            v = dict(fac)
            vr = v.get(r, 0)
            if vr < 1:
                continue
            g0, g1, _ = get_direction_at_prime_power(p, e, r, vr)
            c_mod_r = (g0 % r, g1 % r)
            # Active weight with D_r factored out once: w_r = (1/e) * prod_{l>=5, l!=r} D_l
            # (wait: include r^{-vr} inside 1/e, so pair weight is D_r * r^{-max} <= D_r * r^{-vr - vr' + min})
            k_by_c[c_mod_r] += F(1, e)
            cnt_by_c[c_mod_r] += 1
        k_tot = sum(k_by_c.values(), F(0))
        sum_k2 = sum((v * v for v in k_by_c.values()), F(0))
        max_k = max(k_by_c.values()) if k_by_c else F(0)
        # D4 KK telescoping saving with D_r factored ONCE:
        #   D_r * (r - 1) * (K^2 - Sum K_c^2)
        # Here K_c sums 1/e (without D_r), so scaling by D_r uses D_r ONCE.
        kk_sav = D_PRIOR * (r - 1) * (k_tot * k_tot - sum_k2)
        coll_ratio = (sum_k2 / (k_tot * k_tot)) if k_tot > 0 else F(0)
        buckets_r[str(r)] = {
            "n_surv_active": sum(cnt_by_c.values()),
            "n_buckets_occupied": len(k_by_c),
            "n_buckets_total": r + 1,
            "K_total_S": str((k_tot.numerator * S) // k_tot.denominator),
            "max_K_c_S": str((max_k.numerator * S) // max_k.denominator),
            "sum_K_c2_S": str((sum_k2.numerator * S) // sum_k2.denominator),
            "K_total2_S": str(((k_tot * k_tot).numerator * S) // (k_tot * k_tot).denominator),
            "collision_ratio_S": str((coll_ratio.numerator * S) // coll_ratio.denominator),
            "max_bucket_share_S": str(((max_k / k_tot).numerator * S) // (max_k / k_tot).denominator) if k_tot > 0 else "0",
            "D4_KK_telescoping_D_once_q_S": str((kk_sav.numerator * S) // kk_sav.denominator),
            "D4_KK_note": "Exact D_r*(r-1)*(K^2 - Sum K_c^2) with K_c=Sum_{r|e,dir=c}(1/e); D_r counted ONCE.",
        }

    return {
        "gen_lo_S": tot_gen_lo,
        "aff_save_lo_S": tot_aff_save_lo,
        "dir_only_save_lo_S": tot_dir_only_save_lo,
        "comb_save_lo_S": tot_comb_save_lo,
        "dir_incr_over_aff_lo_S": tot_dir_incr_lo,
        "n_pairs_aff_imp": n_aff_imp,
        "n_pairs_dir_imp": n_dir_imp,
        "buckets_r": buckets_r,
    }


def load_w17_baselines():
    """Load exact Wave 17 M=385 baseline rows for q in {29, 83, 503, 1009}."""
    baselines = {}
    h16_j = json.loads(open(W17_HEAVY_JSON).read())
    for row in h16_j["rows"]:
        if row["q"] in (29, 83):
            baselines[row["q"]] = {
                "source": "w17a01_heavy16_results.json",
                "cutoff": 5_000_000,
                "dmax": 1000,
                "qw_rho_hi_S": int(row["qw_rho_hi_S"]),
                "corr_rho_lo_S": int(row["corr_rho_lo_S"]),
                "q_comb_rho_hi_S": int(row["q_comb_rho_hi_S"]),
                "aff_save_lo_S": int(row["aff_save_lo_S"]),
                "gen_head_lo_S": int(row["gen_head_lo_S"]),
                "tail_hi_S": int(row["tail_hi_S"]),
                "q_final_hi_S": int(row["q_final_hi_S"]),
                "stg_rho_noaff_hi_S": int(row["stg_rho_noaff_hi_S"]),
                "stg_fin_hi_S": int(row["stg_fin_hi_S"]),
                "tail_stg_hi_S": int(row["tail_stg_hi_S"]),
            }
    mid_j = json.loads(open(W17_MID_JSON).read())
    for row in mid_j["rows_500_2000"]:
        if row["q"] in (503, 1009):
            qw = int(row["qw_rho_hi_S"])
            cr = int(row["corr_rho_lo_S"])
            qc = int(row["q_comb_rho_hi_S"])
            af = int(row["aff_save_lo_S"])
            gh = int(row["gen_head_hi_S"])
            qf = int(row["q_final_hi_S"])
            tail = qc - gh
            baselines[row["q"]] = {
                "source": "w17a02_midband_results.json",
                "cutoff": int(row["cutoff"]),
                "dmax": int(row["dmax"]),
                "qw_rho_hi_S": qw,
                "corr_rho_lo_S": cr,
                "q_comb_rho_hi_S": qc,
                "aff_save_lo_S": af,
                "gen_head_lo_S": gh,
                "tail_hi_S": tail,
                "q_final_hi_S": qf,
                "stg_rho_noaff_hi_S": int(row["stg_rho_hi_S"]),
                "stg_fin_hi_S": int(row["stg_fin_hi_S"]),
                "tail_stg_hi_S": cdiv(tail * CHARGE_DEN.denominator, CHARGE_DEN.numerator),
            }
    return baselines


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--q", nargs="+", type=int, default=[29, 83, 503, 1009])
    ap.add_argument("--s-max", type=int, default=12)
    ap.add_argument("--t-max", type=int, default=7)
    ap.add_argument("--out-json", type=str, default="w18a06_pos_gcd_dir_results.json")
    args = ap.parse_args()

    t_start = perf_counter()
    print("=== WAVE 18A-06: COUPLED-BASE POSITIVE GCD (D2) + DETERMINISTIC DIR BUCKETS (D4) ===")
    print(f"Pinned schedule: delta={DELTA}, D_r={D_PRIOR}, charge_den={CHARGE_DEN}, D0={D0}, M={M_WHEEL}")
    print(f"Diagnostics: q={args.q}, s_max={args.s_max}, t_max={args.t_max}, S=10^24, B=10^40")
    print("Zero float64 in certified bounds; zero bare assert statements.\n")

    # Task 1: Verify 15 lambda(s,t) >= 0 and 45 telescoping cases
    rho_map, lam_base, lam_fn, n_tele = verify_and_build_lambda(RHO_JSON)
    print(f"[Task 1] Verified 15/15 base lambda(s,t) >= 0 and {n_tele}/45 telescoping reconstructions PASS.")

    baselines = load_w17_baselines()
    max_cut = max(baselines[q]["cutoff"] for q in args.q)
    t_sieve = perf_counter()
    ps_set = set(h16.primes_upto(2 * max_cut + 1))
    print(f"Sieved primes up to {2 * max_cut + 1:,} in {perf_counter() - t_sieve:.2f}s ({len(ps_set):,} primes)")

    t_dft = perf_counter()
    psi, c1, c2 = w17.build_mod_basis_ball([5, 7, 11])
    idx2, idx3, t2, t3 = w17.precompute_23_blocks(psi)
    _, B_rho = w17.compute_B_matrices_ball(t2, t3, idx2, idx3, c1, c2, M_WHEEL)
    pref_vecs = build_base_prefix_vectors_ball(psi, c1, c2, args.s_max, args.t_max)
    print(f"Built exact B=10^40 DFT basis + B_rho + prefix base vectors in {perf_counter() - t_dft:.2f}s\n", flush=True)

    all_ps = h16.primes_upto(max(args.q))
    prod_2d = [[BALL_ONE] * M_WHEEL for _ in range(M_WHEEL)]
    odd_lt_first = [r for r in all_ps if 5 <= r < min(args.q)]
    for r in odd_lt_first:
        ridx, rtab = w17.build_local_2d_table(psi, r, is_q=False)
        for i in range(M_WHEEL):
            ri = ridx[i]
            row = prod_2d[i]
            trow = rtab[ri]
            for j in range(M_WHEEL):
                row[j] = b_mul(row[j], trow[ridx[j]])
    last_q = min(args.q)

    alpha_cache = {}
    h2_cache = {}
    h3_cache = {}
    c_num, c_den = CHARGE_DEN.numerator, CHARGE_DEN.denominator

    def q_to_stg_hi(q_S):
        return cdiv(q_S * c_den, c_num)

    def q_to_stg_lo(q_S):
        return (q_S * c_den) // c_num

    rows_out = []
    hdr = (
        f"{'q':>4s} | {'w17_fin':>10s} | {'pos_gcd':>10s} | {'pg+dir':>10s} | "
        f"{'tot_gain':>9s} | {'tail_w17':>10s} | {'tail_pg':>10s} | {'tail_gain':>9s} | {'t_s':>5s}"
    )
    print(hdr)
    print("-" * len(hdr))

    for q in sorted(args.q):
        t0 = perf_counter()
        bl = baselines[q]
        cutoff = bl["cutoff"]
        dmax = bl["dmax"]

        # Advance 2D ball DFT product to q
        for r in all_ps:
            if last_q <= r < q:
                ridx, rtab = w17.build_local_2d_table(psi, r, is_q=False)
                for i in range(M_WHEEL):
                    ri = ridx[i]
                    row = prod_2d[i]
                    trow = rtab[ri]
                    for j in range(M_WHEEL):
                        row[j] = b_mul(row[j], trow[ridx[j]])
        last_q = q

        qidx, qtab = w17.build_local_2d_table(psi, q, is_q=True)
        re_r = rad_r = 0
        for i in range(M_WHEEL):
            qi = qidx[i]
            prow = prod_2d[i]
            qtrow = qtab[qi]
            brrow = B_rho[i]
            for j in range(M_WHEEL):
                m_ij = b_mul(prow[j], qtrow[qidx[j]])
                tr = b_mul(brrow[j], m_ij)
                re_r += tr[0]
                rad_r += tr[2]
        qw_rho_hi = cdiv((re_r + rad_r) * S, B)

        prior_ps = [r for r in all_ps if r < q]
        delta_abd, h_odd_map, d_odd_list, survivors, stats = compute_head_pos_gcd_and_survivors(
            q, M_WHEEL, cutoff, dmax, ps_set
        )
        corr_pg_lo, n_cls = compute_pos_gcd_correction_lo(
            q, M_WHEEL, psi, prior_ps, d_odd_list, delta_abd, h_odd_map,
            pref_vecs, lam_fn, args.s_max, args.t_max
        )
        q_pg_hi = qw_rho_hi - corr_pg_lo
        check(q_pg_hi >= 0, f"q={q}: q_pg_hi < 0")

        # Affine + D4 deterministic direction buckets on surviving primes
        kk = compute_affine_and_dir_kk_exact(q, survivors, rho_map, alpha_cache, h2_cache, h3_cache)
        aff_save_lo = kk["aff_save_lo_S"]
        comb_save_lo = kk["comb_save_lo_S"]
        gen_head_lo = kk["gen_lo_S"]

        # Positive-GCD-only (with W17 affine, no D4 dir buckets)
        q_pg_aff_hi = q_pg_hi - aff_save_lo
        # Positive-GCD + D4 deterministic direction buckets (with CRT affine)
        q_pg_dir_hi = q_pg_hi - comb_save_lo
        check(q_pg_aff_hi >= 0 and q_pg_dir_hi >= 0, f"q={q}: negative final charge")

        # Tail bounds (after subtracting surviving head generic lower bound)
        check(q_pg_hi >= gen_head_lo, f"q={q}: gen_head_lo > q_pg_hi")
        tail_pg_hi = q_pg_hi - gen_head_lo

        # Stage charges (divided by CHARGE_DEN = 51/100)
        stg_w17_fin_hi = bl["stg_fin_hi_S"]
        stg_w17_tail_hi = bl["tail_stg_hi_S"]
        stg_pg_noaff_hi = q_to_stg_hi(q_pg_hi)
        stg_pg_aff_hi = q_to_stg_hi(q_pg_aff_hi)
        stg_pg_dir_hi = q_to_stg_hi(q_pg_dir_hi)
        stg_pg_tail_hi = q_to_stg_hi(tail_pg_hi)
        stg_dir_incr_lo = q_to_stg_lo(kk["dir_incr_over_aff_lo_S"])

        # Exact differences vs Wave 17
        pg_vs_w17_tot = stg_pg_aff_hi - stg_w17_fin_hi
        pg_dir_vs_w17_tot = stg_pg_dir_hi - stg_w17_fin_hi
        pg_vs_w17_tail = stg_pg_tail_hi - stg_w17_tail_hi
        dt = perf_counter() - t0

        print(
            f"{q:4d} | {fmt_dec(stg_w17_fin_hi, S, 7):>10s} | {fmt_dec(stg_pg_aff_hi, S, 7):>10s} | "
            f"{fmt_dec(stg_pg_dir_hi, S, 7):>10s} | {fmt_pct_num(pg_dir_vs_w17_tot, stg_w17_fin_hi, 3):>9s} | "
            f"{fmt_dec(stg_w17_tail_hi, S, 7):>10s} | {fmt_dec(stg_pg_tail_hi, S, 7):>10s} | "
            f"{fmt_pct_num(pg_vs_w17_tail, stg_w17_tail_hi, 3):>9s} | {dt:4.1f}s",
            flush=True,
        )

        rows_out.append({
            "q": q,
            "cutoff": cutoff,
            "dmax_odd": dmax,
            "s_max": args.s_max,
            "t_max": args.t_max,
            "w17_baseline": {k: (str(v) if isinstance(v, int) else v) for k, v in bl.items()},
            "exact_ball_qw_rho_hi_S": str(qw_rho_hi),
            "dft_rad_rho_B": str(rad_r),
            "corr_pos_gcd_lo_S": str(corr_pg_lo),
            "n_d_odd": len(d_odd_list),
            "n_std_classes_used": n_cls,
            "q_pos_gcd_noaff_hi_S": str(q_pg_hi),
            "aff_save_lo_S": str(aff_save_lo),
            "dir_only_save_lo_S": str(kk["dir_only_save_lo_S"]),
            "comb_aff_dir_save_lo_S": str(comb_save_lo),
            "dir_incr_over_aff_lo_S": str(kk["dir_incr_over_aff_lo_S"]),
            "q_pos_gcd_aff_hi_S": str(q_pg_aff_hi),
            "q_pos_gcd_dir_hi_S": str(q_pg_dir_hi),
            "gen_head_lo_S": str(gen_head_lo),
            "tail_pos_gcd_hi_S": str(tail_pg_hi),
            "stg_pos_gcd_noaff_hi_S": str(stg_pg_noaff_hi),
            "stg_pos_gcd_aff_hi_S": str(stg_pg_aff_hi),
            "stg_pos_gcd_dir_hi_S": str(stg_pg_dir_hi),
            "stg_pos_gcd_tail_hi_S": str(stg_pg_tail_hi),
            "stg_dir_incr_over_aff_lo_S": str(stg_dir_incr_lo),
            "delta_pg_vs_w17_tot_S": str(pg_vs_w17_tot),
            "delta_pg_dir_vs_w17_tot_S": str(pg_dir_vs_w17_tot),
            "delta_pg_vs_w17_tail_S": str(pg_vs_w17_tail),
            "pct_pg_vs_w17_tot": fmt_pct_num(pg_vs_w17_tot, stg_w17_fin_hi, 4),
            "pct_pg_dir_vs_w17_tot": fmt_pct_num(pg_dir_vs_w17_tot, stg_w17_fin_hi, 4),
            "pct_pg_vs_w17_tail": fmt_pct_num(pg_vs_w17_tail, stg_w17_tail_hi, 4),
            "n_pairs_aff_imp": kk["n_pairs_aff_imp"],
            "n_pairs_dir_imp": kk["n_pairs_dir_imp"],
            "stats": stats,
            "dir_buckets_mod_r": kk["buckets_r"],
            "runtime_s": str(int(dt * 1000)) + "ms",
        })

    print("-" * len(hdr))
    total_time = perf_counter() - t_start
    print(f"\nCompleted in {total_time:.2f}s (unique H cached: {len(alpha_cache)}).")

    out = {
        "wave": "18A-06",
        "constants": {
            "S": str(S),
            "B": str(B),
            "DELTA": str(DELTA),
            "D_PRIOR": str(D_PRIOR),
            "CHARGE_DEN": str(CHARGE_DEN),
            "D0": str(D0),
            "M_WHEEL": M_WHEEL,
            "DIR_PRIMES": list(DIR_PRIMES),
            "s_max": args.s_max,
            "t_max": args.t_max,
        },
        "lambda_verification": {
            "all_15_nonnegative": True,
            "telescoping_cases_passed": n_tele,
            "lambda_base": {f"({s},{t})": str(v) for (s, t), v in sorted(lam_base.items())},
        },
        "rows": rows_out,
    }
    out_path = os.path.abspath(args.out_json)
    with open(out_path, "w") as fh:
        json.dump(out, fh, indent=2)
    sha = hashlib.sha256(open(out_path, "rb").read()).hexdigest()
    print(f"Saved {out_path}\nSHA-256: {sha}")


if __name__ == "__main__":
    main()
