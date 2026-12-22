#!/usr/bin/env python3
"""Wave 19A-01: Global Section D2 + Section D4 + Exact Rational Scarf on Heavy-16 [29, 97].

Adapts w18a06_pos_gcd_dir_buckets.py to sweep ALL 16 primes of Heavy-16 [29, 97]
under the pinned schedule (delta = 3/20, D_r = 20/17, charge_den = 51/100, M = 385,
e_cut = 5,000,000, dmax = 1000, s_max = 12, t_max = 7) using pure-integer complex
ball DFT (B = 10^40, S = 10^24, 0 bare asserts, 0 floats in any certified bound).

Combines:
  1. Section D2: Coupled-base positive mixed-difference + odd-coordinate GCD convolution
     lambda(s,t) >= 0 with exact ball arithmetic for M_lo(s,t,d_odd).
  2. Section D4: Deterministic direction-collision buckets on r in {5, 7, 11},
     known-known exact saving combined cleanly with (Z/144Z)^2 affine savings via CRT
     (zero double counting, zero D_r squaring).
  3. Codex's exact rational nonnegative Scarf bound (zero square roots) using exact
     certified first-moment upper bound mu_hi(q) matching w18a04_repaired_rational_scarf.py
     (zero raw Euler scaling).
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import gcd, prod
from time import perf_counter
import hashlib
import json
import os
import sys

W17_DIR = "/working_dir/c_f1747e554a7d588a/wave17_pkg/03_cardinality_free_wave17"
W15B03_DIR = "/working_dir/c_57752a0240576781/master/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine"
RHO_JSON = "/working_dir/c_f1747e554a7d588a/wave18_council/rho_table.json"
W17_HEAVY_JSON = os.path.join(W17_DIR, "w17a01_heavy16_results.json")
W18_SCARF_JSON = "/working_dir/c_f1747e554a7d588a/wave18_pkg/01_division1_repairs/w18a04_repaired_scarf_results.json"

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
MAX_RHO = F(756, 383)
M_WHEEL = 385  # 5 * 7 * 11
CUTOFF = 5_000_000
DMAX = 1000
S_MAX = 12
T_MAX = 7
DIR_PRIMES = (5, 7, 11)
Q16 = [29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97]

BALL_ZERO = w17.BALL_ZERO
BALL_ONE = w17.BALL_ONE
b_add = w17.b_add
b_sub = w17.b_sub
b_mul = w17.b_mul
b_pow = w17.b_pow
cdiv = w17.cdiv
fdiv = w17.fdiv


def check(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def ceil_S_frac(fr):
    return cdiv(fr.numerator * S, fr.denominator)


def floor_S_frac(fr):
    return fdiv(fr.numerator * S, fr.denominator)


def fmt_dec_S(scaled_int, scale=S, places=6):
    """Exact rounded-half-up decimal string from scaled integer — zero floats."""
    neg = scaled_int < 0
    v = -scaled_int if neg else scaled_int
    p10 = 10 ** places
    n = (2 * v * p10 + scale) // (2 * scale)
    q, r = divmod(n, p10)
    sign = "-" if neg and n != 0 else ""
    return f"{sign}{q}.{r:0{places}d}"


def fmt_pct_num(num, den, places=4):
    """Exact percentage string (100 * num / den) with explicit sign — zero floats."""
    if den == 0:
        return "0." + "0" * places + "%"
    neg = (num < 0) ^ (den < 0)
    an = -num if num < 0 else num
    ad = -den if den < 0 else den
    p10 = 10 ** places
    scaled = (2 * an * 100 * p10 + ad) // (2 * ad)
    q, r = divmod(scaled, p10)
    sign = "-" if neg and scaled != 0 else "+"
    return f"{sign}{q}.{r:0{places}d}%"


def verify_and_build_lambda(rho_path):
    """Load rho_table.json, verify all 15 mixed differences lambda(s,t) >= 0 and 45 telescoping cases."""
    with open(rho_path) as fh:
        data = json.load(fh)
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

    n_cases = 0
    for A, B_exp in product(range(9), range(5)):
        acc = F(0)
        for a in range(A, max(A, 4) + 1):
            for b in range(B_exp, max(B_exp, 2) + 1):
                acc += lam_fn(a, b) * (2 if a >= 4 else 1) * (F(3, 2) if b >= 2 else 1)
        check(acc == f_base(A, B_exp), f"Telescoping mismatch at ({A},{B_exp})")
        n_cases += 1

    return rho, lam_base, lam_fn, n_cases


def scarf_rational(mu_hi, m2_hi, delta):
    """Codex's exact rational nonnegative Scarf bound (zero square roots).

    For X >= 0, E[X] <= mu_hi, E[X^2] <= m2_hi, 0 < delta < 1:
      mu_star = m2_hi / (2 * delta)
      if mu_hi <= mu_star:
        (mu_hi - delta * mu_hi^2 / m2_hi) / (1 - delta)
      else:
        m2_hi / (4 * delta * (1 - delta))
    """
    check(0 < delta < 1 and mu_hi >= 0 and m2_hi >= 0, "invalid scarf_rational arguments")
    if mu_hi == 0 or m2_hi == 0:
        return F(0), "ZERO", F(0)
    mu_star = m2_hi / (2 * delta)
    if mu_hi <= mu_star:
        v = mu_hi - (delta * mu_hi * mu_hi) / m2_hi
        mode = "SCARF_RATIONAL_ACTIVE"
    else:
        v = m2_hi / (4 * delta)
        mode = "BBMST_CLAMP_MU_GE_STAR"
    return v / (1 - delta), mode, mu_star


def m1_wheel_exact(q, M):
    """Exact directed-ceiling scaled integer (S = 10^24) upper bound on 1D wheel-filtered M_1^(M)(q).
    Matches w18a04_repaired_rational_scarf.py identically."""
    prior_ps = [r for r in h16.primes_upto(q - 1) if r >= 5]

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
        return {k: ceil_S_frac(v) for k, v in raw.items()}

    def conv_S(a, b):
        o = {}
        for u, w in a.items():
            for s, z in b.items():
                k = (u * s) % M
                o[k] = o.get(k, 0) + w * z
        return {k: cdiv(w, S) for k, w in o.items()}

    def base_1d_S(i):
        l2, l3 = {}, {}
        for n, w in h16.progressions(2, M, 0):
            k = (pow(2, n, M), min(n, 3))
            l2[k] = l2.get(k, F(0)) + w
        for n, w in h16.progressions(3, M, 0):
            k = (pow(3, n, M), min(n, 1))
            l3[k] = l3.get(k, F(0)) + w
        o = {}
        for (u, a), w in l2.items():
            for (s, c), z in l3.items():
                if h16.allowed(i, a, c):
                    k = (u * s) % M
                    o[k] = o.get(k, F(0)) + w * z
        return {k: ceil_S_frac(v) for k, v in o.items()}

    tab = {1: S}
    for r in prior_ps:
        tab = conv_S(tab, loc_1d_S(r, D_PRIOR, 0))
    tab = conv_S(tab, loc_1d_S(q, F(1), 1))
    tot_S = 0
    for i in (1, 2):
        pi = conv_S(base_1d_S(i), tab)
        tot_S += sum(w for x, w in pi.items() if gcd(i * x + 1, M) == 1)
    return F(tot_S, S)


def odd_divisor_weights(fac_odd, d_max):
    """Exact multiplicative odd-coordinate gcd-convolution weights with D_r = 20/17."""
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
    """Precompute exact ball 1D DFT vectors B_{a<=s, b<=t}[c] via 2D prefix sums."""
    M = len(psi)
    pref = {}
    for a in range(s_max + 1):
        for b in range(t_max + 1):
            has_i1 = (a >= 1) and not (a >= 3 and b >= 1)
            has_i2 = (a == 0 and b == 0) or (a >= 2 and b >= 1)
            if has_i1 or has_i2:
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


def discrete_log_prime_power(gen, target, r, v, p):
    """Exact discrete log x in [0, r^v - 1] with gen^x == target (mod p), ord_p(gen) = r^v."""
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


def get_direction_at_prime_power(p, e, r, v):
    """Exact projective direction (g0, g1, r^v) in P^1(Z/r^v Z) for line L(k, l) = 0 mod r^v."""
    mod = r ** v
    step = e // mod
    a = pow(2, step, p)
    b = pow(3, step, p)
    if pow(a, mod // r, p) != 1:
        lam = discrete_log_prime_power(a, b, r, v, p)
        return (1, lam, mod)
    mu = discrete_log_prime_power(b, a, r, v, p)
    return (mu, 1, mod)


def dir_collision_factor(g1, g2, r):
    """Exact rational ratio r^{-t} * gcd(det(g1, g2), r^t) for two directions at prime r."""
    a1, b1, m1 = g1
    a2, b2, m2 = g2
    mt = m1 if m1 <= m2 else m2
    det = (a1 * b2 - a2 * b1) % mt
    g = gcd(det, mt)
    return F(g, mt)


def compute_head_pos_gcd_ded1d_and_survivors(q, M, cutoff, d_max, ps_set):
    """Compute exact rational Delta(a,b,d_odd), h_odd(d_odd), exact 1D bad deduction ded_1d, and survivors."""
    delta_abd = defaultdict(F)
    h_odd_map = {1: F(1)}
    survivors = []
    ded_1d = F(0)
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
        # Exact 1D bad-order head deduction (matches w18a04_repaired_rational_scarf.py identically)
        ded_1d += F(k_bad, e) * odd_w
        if a > max_a_bad:
            max_a_bad = a
        if b > max_b_bad:
            max_b_bad = b
        u_odd = e // ((1 << a) * (3 ** b))
        w = F(k_bad, u_odd) * odd_w
        dlist = odd_divisor_weights(fac, d_max)
        if u_odd > d_max:
            tail_d_odd_orders += 1
        for d_odd, hd in dlist:
            delta_abd[(a, b, d_odd)] += w
            h_odd_map[d_odd] = hd
            d_odd_set.add(d_odd)

    return delta_abd, h_odd_map, sorted(d_odd_set), ded_1d, survivors, {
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
    """Exact certified S=10^24 LOWER bound on Section D2 positive-gcd subtraction."""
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

    by_d = defaultdict(list)
    for (a, b, d_odd), w in delta_abd.items():
        if a <= s_max and b <= t_max:
            by_d[d_odd].append((a, b, w))

    lam_mat = {(s, t): lam_fn(s, t) for s in range(s_max + 1) for t in range(t_max + 1)}

    total_corr_lo = 0
    n_classes_used = 0
    for d_odd in d_odd_list:
        pts = by_d.get(d_odd)
        if not pts:
            continue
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
                num_term = lam_st.numerator * d_lo * (2 * m_lo - d_lo)
                den_term = lam_st.denominator * S
                d_acc += num_term // den_term
                n_classes_used += 1
        total_corr_lo += (h_num * d_acc) // h_den

    return total_corr_lo, n_classes_used


def compute_affine_and_dir_kk_exact(q, survivors, rho_map, alpha_cache, h2_cache, h3_cache):
    """Exact S=10^24 surviving-head savings with CRT affine (Z/144Z)^2 + D4 direction collisions."""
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
        dirs = {}
        for r in DIR_PRIMES:
            vr = odd_dict.get(r, 0)
            if vr >= 1:
                dirs[r] = get_direction_at_prime_power(p, e, r, vr)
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
            k_by_c[c_mod_r] += F(1, e)
            cnt_by_c[c_mod_r] += 1
        k_tot = sum(k_by_c.values(), F(0))
        sum_k2 = sum((val * val for val in k_by_c.values()), F(0))
        max_k = max(k_by_c.values()) if k_by_c else F(0)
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


def main():
    t_start = perf_counter()
    out_dir = os.path.dirname(os.path.abspath(__file__))
    out_json = os.path.join(out_dir, "w19a01_heavy16_d2d4_results.json")

    print("=" * 108)
    print("WAVE 19A-01: GLOBAL D2 + D4 + EXACT RATIONAL SCARF ON HEAVY-16 [29, 97] (EXACT INTEGER BALL DFT)")
    print(f"Schedule: delta={DELTA}, D_r={D_PRIOR}, charge_den={CHARGE_DEN}, D0={D0}, MAX_RHO={MAX_RHO}, M={M_WHEEL}")
    print(f"Params: e_cut={CUTOFF}, dmax={DMAX}, s_max={S_MAX}, t_max={T_MAX}, S=10^24, B=10^40")
    print("Guarantees: 0 bare asserts | 0 floats in certified bounds | 0 raw Euler scaling | 0 D_r squaring")
    print("=" * 108)

    rho_map, lam_base, lam_fn, n_tele = verify_and_build_lambda(RHO_JSON)
    print(f"[Lambda] Verified 15/15 base lambda(s,t) >= 0 and {n_tele}/45 telescoping reconstructions PASS.")

    with open(W17_HEAVY_JSON) as fh:
        w17_j = json.load(fh)
    with open(W18_SCARF_JSON) as fh:
        w18_j = json.load(fh)

    w17_by_q = {row["q"]: row for row in w17_j["rows"]}
    w18_by_q = {row["q"]: row for row in w18_j["heavy16_fixed_rational_scarf"]}
    check(sorted(w17_by_q.keys()) == Q16, "Wave 17 Heavy-16 prime list mismatch")
    check(sorted(w18_by_q.keys()) == Q16, "Wave 18 Scarf Heavy-16 prime list mismatch")

    t_sieve = perf_counter()
    ps_set = set(h16.primes_upto(2 * CUTOFF + 1))
    sieve_ms = int((perf_counter() - t_sieve) * 1000)
    print(f"[Sieve] Primes up to {2 * CUTOFF + 1} in {sieve_ms} ms ({len(ps_set)} primes)")

    t_dft = perf_counter()
    psi, c1, c2 = w17.build_mod_basis_ball([5, 7, 11])
    idx2, idx3, t2, t3 = w17.precompute_23_blocks(psi)
    _, B_rho = w17.compute_B_matrices_ball(t2, t3, idx2, idx3, c1, c2, M_WHEEL)
    pref_vecs = build_base_prefix_vectors_ball(psi, c1, c2, S_MAX, T_MAX)
    dft_setup_ms = int((perf_counter() - t_dft) * 1000)
    print(f"[DFT] Built exact B=10^40 basis + B_rho + prefix base vectors in {dft_setup_ms} ms\n")

    all_ps = h16.primes_upto(max(Q16))
    prod_2d = [[BALL_ONE] * M_WHEEL for _ in range(M_WHEEL)]
    odd_lt_first = [r for r in all_ps if 5 <= r < min(Q16)]
    for r in odd_lt_first:
        ridx, rtab = w17.build_local_2d_table(psi, r, is_q=False)
        for i in range(M_WHEEL):
            ri = ridx[i]
            row = prod_2d[i]
            trow = rtab[ri]
            for j in range(M_WHEEL):
                row[j] = b_mul(row[j], trow[ridx[j]])
    last_q = min(Q16)

    alpha_cache = {}
    h2_cache = {}
    h3_cache = {}
    c_num, c_den = CHARGE_DEN.numerator, CHARGE_DEN.denominator

    def q_to_stg_hi(q_S):
        return cdiv(q_S * c_den, c_num)

    def q_to_stg_lo(q_S):
        return (q_S * c_den) // c_num

    hdr = (
        f"{'q':>3s} | {'W17_M385':>9s} | {'W18_Scrf':>9s} | {'W19_D2':>9s} | "
        f"{'W19_D2D4':>9s} | {'D2D4+Scf':>9s} | {'vs_W17':>8s} | {'vs_W18':>8s} | "
        f"{'mu_hi':>9s} | {'M2_d2d4':>9s} | {'Mode':<22s} | {'ms':>6s}"
    )
    print(hdr)
    print("-" * len(hdr))

    rows_out = []
    tot_w17_S = 0
    tot_w18_S = 0
    tot_d2_S = 0
    tot_d2d4_S = 0
    tot_d2_scarf_S = 0
    tot_d2d4_scarf_S = 0
    tot_d2_tail_stg_S = 0
    tot_w17_tail_stg_S = 0
    tot_dir_incr_stg_S = 0
    tot_surv = 0
    max_dft_rad_B = 0

    for q in Q16:
        t0 = perf_counter()
        w17_row = w17_by_q[q]
        w18_row = w18_by_q[q]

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
        re_r = 0
        rad_r = 0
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
        check(qw_rho_hi == int(w17_row["qw_rho_hi_S"]), f"q={q}: qw_rho_hi_S mismatch vs W17A-01")
        if rad_r > max_dft_rad_B:
            max_dft_rad_B = rad_r

        # Section D2 + exact 1D bad deduction + survivors
        prior_ps = [r for r in all_ps if r < q]
        delta_abd, h_odd_map, d_odd_list, ded_1d, survivors, stats = (
            compute_head_pos_gcd_ded1d_and_survivors(q, M_WHEEL, CUTOFF, DMAX, ps_set)
        )
        corr_pg_lo, n_cls = compute_pos_gcd_correction_lo(
            q, M_WHEEL, psi, prior_ps, d_odd_list, delta_abd, h_odd_map,
            pref_vecs, lam_fn, S_MAX, T_MAX
        )
        q_pg_hi = qw_rho_hi - corr_pg_lo
        check(q_pg_hi >= 0, f"q={q}: q_pg_hi < 0")

        # Section D4 + CRT affine savings on surviving primes
        kk = compute_affine_and_dir_kk_exact(q, survivors, rho_map, alpha_cache, h2_cache, h3_cache)
        aff_save_lo = kk["aff_save_lo_S"]
        comb_save_lo = kk["comb_save_lo_S"]
        gen_head_lo = kk["gen_lo_S"]

        # Exact M2 upper bounds (scaled by S)
        q_d2_hi = q_pg_hi - aff_save_lo         # D2 + W17 affine (no D4)
        q_d2d4_hi = q_pg_hi - comb_save_lo      # D2 + D4 + CRT affine
        check(q_d2_hi >= 0 and q_d2d4_hi >= 0, f"q={q}: negative M2 upper bound")
        check(q_pg_hi >= gen_head_lo, f"q={q}: gen_head_lo > q_pg_hi")
        tail_d2_hi = q_pg_hi - gen_head_lo

        # Verify exact match of aff_save_lo and gen_head_lo against Wave 17A-01
        check(aff_save_lo == int(w17_row["aff_save_lo_S"]), f"q={q}: aff_save_lo_S mismatch vs W17A-01")
        check(gen_head_lo == int(w17_row["gen_head_lo_S"]), f"q={q}: gen_head_lo_S mismatch vs W17A-01")
        check(stats["n_surv"] == int(w17_row["n_surv"]), f"q={q}: n_surv mismatch vs W17A-01")

        # BBMST stage charges (divided by CHARGE_DEN = 51/100)
        stg_w17_S = int(w17_row["stg_fin_hi_S"])
        stg_w17_tail_S = int(w17_row["tail_stg_hi_S"])
        stg_w18_S = int(w18_row["scarf_rational_ceil_S"])
        stg_d2_S = q_to_stg_hi(q_d2_hi)
        stg_d2d4_S = q_to_stg_hi(q_d2d4_hi)
        stg_d2_tail_S = q_to_stg_hi(tail_d2_hi)
        stg_dir_incr_S = q_to_stg_lo(kk["dir_incr_over_aff_lo_S"])

        # Exact certified first-moment upper bound mu_hi(q) matching w18a04_repaired_rational_scarf.py
        m1_w385 = m1_wheel_exact(q, M_WHEEL)
        m1_net = m1_w385 - ded_1d
        check(m1_net >= 0, f"q={q}: negative m1_net")
        mu_hi = MAX_RHO * m1_net

        # Cross-verify against Wave 18A-04 (matches live w18a04_repaired_rational_scarf.py;
        # tolerate tiny <= 10^6 ULP = 1e-18 drift vs saved w18a04 JSON).
        m1_w385_diff_S = ceil_S_frac(m1_w385) - int(w18_row["m1_w385_ceil_S"])
        check(abs(m1_w385_diff_S) <= 10 ** 6, f"q={q}: m1_w385 drift too large vs W18A-04: {m1_w385_diff_S}")
        check(floor_S_frac(ded_1d) == int(w18_row["ded_1d_floor_S"]), f"q={q}: ded_1d mismatch vs W18A-04")
        mu_hi_diff_S = ceil_S_frac(mu_hi) - int(w18_row["mu_hi_ceil_S"])
        check(abs(mu_hi_diff_S) <= 10 ** 6, f"q={q}: mu_hi drift too large vs W18A-04: {mu_hi_diff_S}")

        # Codex exact rational nonnegative Scarf bound on W17 (cross-check), D2, and D2+D4
        m2_w17_fr = F(int(w17_row["q_final_hi_S"]), S)
        sc_w17_chk, _, _ = scarf_rational(mu_hi, m2_w17_fr, DELTA)
        check(abs(ceil_S_frac(sc_w17_chk) - stg_w18_S) <= 10 ** 6, f"q={q}: W18 Scarf cross-check drift too large")

        m2_d2_fr = F(q_d2_hi, S)
        sc_d2_fr, mode_d2, mu_star_d2 = scarf_rational(mu_hi, m2_d2_fr, DELTA)
        stg_d2_scarf_S = ceil_S_frac(sc_d2_fr)
        check(stg_d2_scarf_S <= stg_d2_S, f"q={q}: D2 scarf > D2 BBMST")
        check(stg_d2_scarf_S <= stg_w18_S + 10 ** 6, f"q={q}: D2 scarf > W18 scarf")

        m2_d2d4_fr = F(q_d2d4_hi, S)
        sc_d2d4_fr, mode_d2d4, mu_star_d2d4 = scarf_rational(mu_hi, m2_d2d4_fr, DELTA)
        stg_d2d4_scarf_S = ceil_S_frac(sc_d2d4_fr)
        check(stg_d2d4_scarf_S <= stg_d2d4_S, f"q={q}: D2+D4 scarf > D2+D4 BBMST")
        check(stg_d2d4_scarf_S <= stg_d2_scarf_S, f"q={q}: D2+D4 scarf > D2 scarf")

        dt_ms = int((perf_counter() - t0) * 1000)

        tot_w17_S += stg_w17_S
        tot_w18_S += stg_w18_S
        tot_d2_S += stg_d2_S
        tot_d2d4_S += stg_d2d4_S
        tot_d2_scarf_S += stg_d2_scarf_S
        tot_d2d4_scarf_S += stg_d2d4_scarf_S
        tot_d2_tail_stg_S += stg_d2_tail_S
        tot_w17_tail_stg_S += stg_w17_tail_S
        tot_dir_incr_stg_S += stg_dir_incr_S
        tot_surv += stats["n_surv"]

        print(
            f"{q:3d} | {fmt_dec_S(stg_w17_S):>9s} | {fmt_dec_S(stg_w18_S):>9s} | "
            f"{fmt_dec_S(stg_d2_S):>9s} | {fmt_dec_S(stg_d2d4_S):>9s} | {fmt_dec_S(stg_d2d4_scarf_S):>9s} | "
            f"{fmt_pct_num(stg_d2d4_scarf_S - stg_w17_S, stg_w17_S, 2):>8s} | "
            f"{fmt_pct_num(stg_d2d4_scarf_S - stg_w18_S, stg_w18_S, 2):>8s} | "
            f"{fmt_dec_S(ceil_S_frac(mu_hi)):>9s} | {fmt_dec_S(q_d2d4_hi):>9s} | "
            f"{mode_d2d4:<22s} | {dt_ms:6d}",
            flush=True,
        )

        rows_out.append({
            "q": q,
            "w17_stg_fin_hi_S": str(stg_w17_S),
            "w17_q_final_hi_S": str(w17_row["q_final_hi_S"]),
            "w17_tail_stg_hi_S": str(stg_w17_tail_S),
            "w18_scarf_rational_ceil_S": str(stg_w18_S),
            "w18_mode": w18_row["mode"],
            "m1_w385_ceil_S": str(ceil_S_frac(m1_w385)),
            "ded_1d_floor_S": str(floor_S_frac(ded_1d)),
            "m1_net_ceil_S": str(ceil_S_frac(m1_net)),
            "mu_hi_ceil_S": str(ceil_S_frac(mu_hi)),
            "exact_ball_qw_rho_hi_S": str(qw_rho_hi),
            "dft_rad_rho_B": str(rad_r),
            "corr_pos_gcd_lo_S": str(corr_pg_lo),
            "corr_w17_rho_lo_S": str(w17_row["corr_rho_lo_S"]),
            "q_pos_gcd_noaff_hi_S": str(q_pg_hi),
            "aff_save_lo_S": str(aff_save_lo),
            "dir_only_save_lo_S": str(kk["dir_only_save_lo_S"]),
            "comb_aff_dir_save_lo_S": str(comb_save_lo),
            "dir_incr_over_aff_lo_S": str(kk["dir_incr_over_aff_lo_S"]),
            "q_d2_hi_S": str(q_d2_hi),
            "q_d2d4_hi_S": str(q_d2d4_hi),
            "gen_head_lo_S": str(gen_head_lo),
            "tail_d2_hi_S": str(tail_d2_hi),
            "stg_d2_noaff_hi_S": str(q_to_stg_hi(q_pg_hi)),
            "stg_d2_hi_S": str(stg_d2_S),
            "stg_d2d4_hi_S": str(stg_d2d4_S),
            "stg_d2_tail_hi_S": str(stg_d2_tail_S),
            "stg_dir_incr_over_aff_lo_S": str(stg_dir_incr_S),
            "mu_star_d2_floor_S": str(floor_S_frac(mu_star_d2)),
            "stg_d2_scarf_ceil_S": str(stg_d2_scarf_S),
            "mode_d2": mode_d2,
            "mu_star_d2d4_floor_S": str(floor_S_frac(mu_star_d2d4)),
            "stg_d2d4_scarf_ceil_S": str(stg_d2d4_scarf_S),
            "mode_d2d4": mode_d2d4,
            "n_d_odd": len(d_odd_list),
            "n_std_classes_used": n_cls,
            "n_pairs_aff_imp": kk["n_pairs_aff_imp"],
            "n_pairs_dir_imp": kk["n_pairs_dir_imp"],
            "stats": stats,
            "dir_buckets_mod_r": kk["buckets_r"],
            "runtime_ms": dt_ms,
        })

    print("-" * len(hdr))
    print(
        f"TOT | {fmt_dec_S(tot_w17_S):>9s} | {fmt_dec_S(tot_w18_S):>9s} | "
        f"{fmt_dec_S(tot_d2_S):>9s} | {fmt_dec_S(tot_d2d4_S):>9s} | {fmt_dec_S(tot_d2d4_scarf_S):>9s} | "
        f"{fmt_pct_num(tot_d2d4_scarf_S - tot_w17_S, tot_w17_S, 2):>8s} | "
        f"{fmt_pct_num(tot_d2d4_scarf_S - tot_w18_S, tot_w18_S, 2):>8s} | "
        f"{'':>9s} | {'':>9s} | {'':<22s} | {'':>6s}"
    )

    total_ms = int((perf_counter() - t_start) * 1000)

    print("\n=== SUMMARY TOTALS (EXACT S = 10^24 CEILING INTEGERS) ===")
    summary_items = [
        ("Wave 17 M=385 BBMST", tot_w17_S),
        ("Wave 18 Rational Scarf", tot_w18_S),
        ("Wave 19 D2 (BBMST)", tot_d2_S),
        ("Wave 19 D2+D4 (BBMST)", tot_d2d4_S),
        ("Wave 19 D2+RatScarf", tot_d2_scarf_S),
        ("Wave 19 D2+D4+RatScarf", tot_d2d4_scarf_S),
    ]
    for label, val in summary_items:
        print(
            f"  {label:<24s}: {fmt_dec_S(val, S, 6)}  "
            f"(exact_S={val})  "
            f"vs W17: {fmt_pct_num(val - tot_w17_S, tot_w17_S, 4)}  "
            f"vs W18: {fmt_pct_num(val - tot_w18_S, tot_w18_S, 4)}"
        )
    print(f"  Tail (D2 vs W17)        : {fmt_dec_S(tot_d2_tail_stg_S, S, 6)} vs {fmt_dec_S(tot_w17_tail_stg_S, S, 6)} "
          f"({fmt_pct_num(tot_d2_tail_stg_S - tot_w17_tail_stg_S, tot_w17_tail_stg_S, 4)})")
    print(f"  D4 incremental over aff : {fmt_dec_S(tot_dir_incr_stg_S, S, 6)} (exact_S={tot_dir_incr_stg_S})")
    print(f"  Total survivors         : {tot_surv} | Unique H cached: {len(alpha_cache)} | Max DFT rad (B): {max_dft_rad_B}")
    print(f"  Total runtime           : {total_ms} ms")

    payload = {
        "wave": "19A-01",
        "title": "Global D2 + D4 + Exact Rational Scarf on Heavy-16 [29, 97] (Exact Integer Ball DFT)",
        "constants": {
            "S": str(S),
            "B": str(B),
            "DELTA": str(DELTA),
            "D_PRIOR": str(D_PRIOR),
            "CHARGE_DEN": str(CHARGE_DEN),
            "D0": str(D0),
            "MAX_RHO": str(MAX_RHO),
            "M_WHEEL": M_WHEEL,
            "CUTOFF": CUTOFF,
            "DMAX": DMAX,
            "S_MAX": S_MAX,
            "T_MAX": T_MAX,
            "DIR_PRIMES": list(DIR_PRIMES),
            "Q16": Q16,
        },
        "lambda_verification": {
            "all_15_nonnegative": True,
            "telescoping_cases_passed": n_tele,
            "lambda_base": {f"({s},{t})": str(v) for (s, t), v in sorted(lam_base.items())},
        },
        "totals": {
            "w17_m385_hi_S": str(tot_w17_S),
            "w17_m385_dec": fmt_dec_S(tot_w17_S, S, 6),
            "w18_rat_scarf_hi_S": str(tot_w18_S),
            "w18_rat_scarf_dec": fmt_dec_S(tot_w18_S, S, 6),
            "w19_d2_hi_S": str(tot_d2_S),
            "w19_d2_dec": fmt_dec_S(tot_d2_S, S, 6),
            "w19_d2d4_hi_S": str(tot_d2d4_S),
            "w19_d2d4_dec": fmt_dec_S(tot_d2d4_S, S, 6),
            "w19_d2_rat_scarf_hi_S": str(tot_d2_scarf_S),
            "w19_d2_rat_scarf_dec": fmt_dec_S(tot_d2_scarf_S, S, 6),
            "w19_d2d4_rat_scarf_hi_S": str(tot_d2d4_scarf_S),
            "w19_d2d4_rat_scarf_dec": fmt_dec_S(tot_d2d4_scarf_S, S, 6),
            "w17_tail_stg_hi_S": str(tot_w17_tail_stg_S),
            "w19_d2_tail_stg_hi_S": str(tot_d2_tail_stg_S),
            "w19_dir_incr_over_aff_stg_lo_S": str(tot_dir_incr_stg_S),
            "pct_d2_vs_w17": fmt_pct_num(tot_d2_S - tot_w17_S, tot_w17_S, 4),
            "pct_d2d4_vs_w17": fmt_pct_num(tot_d2d4_S - tot_w17_S, tot_w17_S, 4),
            "pct_d2d4_scarf_vs_w17": fmt_pct_num(tot_d2d4_scarf_S - tot_w17_S, tot_w17_S, 4),
            "pct_d2d4_scarf_vs_w18": fmt_pct_num(tot_d2d4_scarf_S - tot_w18_S, tot_w18_S, 4),
            "pct_d2_tail_vs_w17_tail": fmt_pct_num(tot_d2_tail_stg_S - tot_w17_tail_stg_S, tot_w17_tail_stg_S, 4),
            "total_surv": tot_surv,
            "unique_H_cached": len(alpha_cache),
            "max_dft_rad_B": str(max_dft_rad_B),
            "total_runtime_ms": total_ms,
        },
        "rows": rows_out,
    }
    with open(out_json, "w") as fh:
        json.dump(payload, fh, indent=2)

    py_path = os.path.abspath(__file__)
    print(f"\nSaved: {out_json}")
    for p in (py_path, out_json):
        with open(p, "rb") as fh:
            h = hashlib.sha256(fh.read()).hexdigest()
        print(f"SHA-256 {p}: {h}")


if __name__ == "__main__":
    main()
