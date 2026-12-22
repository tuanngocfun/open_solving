#!/usr/bin/env python3
"""Wave 20A-02: Heavy-16 [29, 97] Extended Pure-Integer-Ball D2+ / D4+ / Stratified Rational Scarf.

Builds strictly on W19A-01 (w19a01_heavy16_d2d4.py, 0.509040 S=10^24 pure-integer-ball RELEASE)
under the pinned schedule (delta = 3/20, D_r = 20/17, charge_den = 51/100, D0 = 5184/2257,
MAX_RHO = 756/383, M = 385, e_cut = 5,000,000, B = 10^40, S = 10^24).

Upgrades in Wave 20A-02 (0 bare asserts, 0 floats in any certified bound):
  1. Expanded Section D2+ (Extended Positive-GCD Basis):
       DMAX: 1000 -> 5000, (S_MAX, T_MAX): (12, 7) -> (16, 10)
       All mixed differences lambda(s,t) >= 0 and telescoping identities verified exactly.
       Exact bit-for-bit equivalent integer complex ball inner product (B = 10^40).
  2. Expanded Section D4+ (Full Odd-Prime Known-Known Direction Collisions):
       DIR_PRIMES: {5, 7, 11} -> ALL odd primes 5 <= r < q dividing gcd(e_1, e_2).
       100% rigorous CRT factorization (gcd(r, 144) = 1, pairwise coprime, w_odd_bounds
       conservatively assumes full collision at every 5 <= r < q dividing gcd(e_1, e_2)).
       Excludes r = q (already at exact q^{-(v_1 + v_2)} independence in w_odd_bounds).
  3. Exact Rational Scarf (both modes reported transparently):
       - Conservative W19-compatible mu_hi = MAX_RHO * (M_1^(385) - ded_1d)
       - Exact (a, b)-stratified mu_rho_hi = M_{1,rho}^(385) - ded_{1d,rho}
         using rho_table[(min(a, 4), min(b, 2))] (replaces global MAX_RHO = 756/383
         on every (a, b) valuation class; checks unlocking of the 3 clamped primes {29, 41, 83}).

Every prime cross-checks exact equality of qw_rho_hi_S, aff_save_lo_S, gen_head_lo_S,
n_surv, and ded_1d_floor_S against W19A-01 JSON.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import gcd
from time import perf_counter
import hashlib
import json
import os
import sys

W17_DIR = "/working_dir/c_f1747e554a7d588a/wave17_pkg/03_cardinality_free_wave17"
W15B03_DIR = "/working_dir/c_57752a0240576781/master/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine"
RHO_JSON = "/working_dir/c_f1747e554a7d588a/wave18_council/rho_table.json"
W19_HEAVY_JSON = "/working_dir/c_f1747e554a7d588a/wave19_pkg/W19A-01/w19a01_heavy16_d2d4_results.json"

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
DMAX = 5000
S_MAX = 16
T_MAX = 10
DIR_PRIMES_W19 = (5, 7, 11)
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
    """Load rho_table.json, verify all 15 base mixed differences lambda(s,t) >= 0 and 45 telescoping cases."""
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

    # Also verify nonnegativity on full extended grid [0..S_MAX] x [0..T_MAX]
    for s in range(S_MAX + 1):
        for t in range(T_MAX + 1):
            check(lam_fn(s, t) >= 0, f"Negative extended mixed difference at ({s},{t})")

    return rho, lam_base, lam_fn, n_cases


def scarf_rational(mu_hi, m2_hi, delta):
    """Exact rational nonnegative Scarf bound (zero square roots).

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


def m1_wheel_exact(q, M, rho_map=None):
    """Exact directed-ceiling scaled integer (S = 10^24) upper bound on 1D wheel-filtered M_1^(M)(q).

    If rho_map is None, returns uniform M_1^(M)(q) matching W19A-01 identically.
    If rho_map is provided, weights each (a, b) base valuation class by rho_map[(min(a, 4), min(b, 2))].
    """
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


def compute_head_pos_gcd_ded1d_and_survivors(q, M, cutoff, d_max, ps_set, rho_map):
    """Compute exact rational Delta(a,b,d_odd), h_odd(d_odd), ded_1d, ded_1d_rho, and survivors."""
    delta_abd = defaultdict(F)
    h_odd_map = {1: F(1)}
    survivors = []
    ded_1d = F(0)
    ded_1d_rho = F(0)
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
        w_1d = F(k_bad, e) * odd_w
        ded_1d += w_1d
        ded_1d_rho += w_1d * rho_map[(min(a, 4), min(b, 2))]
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

    return delta_abd, h_odd_map, sorted(d_odd_set), ded_1d, ded_1d_rho, survivors, {
        "n_gen": n_gen,
        "n_adm": n_adm,
        "n_bad": n_bad,
        "n_surv": len(survivors),
        "tail_d_odd_orders": tail_d_odd_orders,
        "max_a_bad": max_a_bad,
        "max_b_bad": max_b_bad,
    }


def compute_pos_gcd_correction_lo(q, M, psi, prior_ps, d_odd_list, delta_abd, h_odd_map,
                                  pref_unpacked, lam_mat, s_max, t_max):
    """Exact certified S=10^24 LOWER bound on Section D2+ positive-gcd subtraction.

    Uses unpacked pure-integer ball arrays bit-for-bit identical to w17.b_mul.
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

    by_d = defaultdict(list)
    for (a, b, d_odd), w in delta_abd.items():
        if a <= s_max and b <= t_max:
            by_d[d_odd].append((a, b, w))

    b_minus_1 = B - 1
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
            row_s = delta_grid[s]
            row_sm1 = delta_grid[s - 1] if s > 0 else None
            for t in range(t_max + 1):
                val = row_s[t]
                if s > 0:
                    val += row_sm1[t]
                if t > 0:
                    val += row_s[t - 1]
                if s > 0 and t > 0:
                    val -= row_sm1[t - 1]
                row_s[t] = val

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
                key_rv = (r, v)
                if key_rv not in fv_cache:
                    rmod = r % M
                    fv_cache[key_rv] = [w17.local_f_1d_ball(r, v, psi[c][rmod], D_PRIOR) for c in range(M)]
                arr = fv_cache[key_rv]
                for c in range(M):
                    tab[c] = b_mul(tab[c], arr[c])

        # Unpack tab once per d_odd for bit-for-bit equivalent fast b_mul
        t_re = [z[0] for z in tab]
        t_im = [z[1] for z in tab]
        t_e = [z[2] for z in tab]
        t_m = [(r if r >= 0 else -r) + (im if im >= 0 else -im) for r, im, _ in tab]

        hd = h_odd_map[d_odd]
        h_num, h_den = hd.numerator, hd.denominator
        d_acc = 0
        for s in range(s_max + 1):
            row_s = delta_grid[s]
            for t in range(t_max + 1):
                d_frac = row_s[t]
                if not d_frac:
                    continue
                d_lo = (d_frac.numerator * S) // d_frac.denominator
                b_re, b_im, b_e, b_m = pref_unpacked[(s, t)]
                re_sum = 0
                rad_sum = 0
                for r1, i1, e1, m1, r2, i2, e2, m2 in zip(b_re, b_im, b_e, b_m, t_re, t_im, t_e, t_m):
                    pr = r1 * r2 - i1 * i2
                    nr = pr // B
                    re_sum += nr
                    if e1 == 0 and e2 == 0:
                        pi = r1 * i2 + i1 * r2
                        ni = pi // B
                        if pr != nr * B or pi != ni * B:
                            rad_sum += 2
                    else:
                        rad_sum += (e1 * m2 + e2 * m1 + e1 * e2 + b_minus_1) // B + 2
                m_lo = ((re_sum - rad_sum) * S) // B
                if d_lo > m_lo:
                    raise RuntimeError(
                        f"Invalid D2+ subtraction q={q} d_odd={d_odd} ({s},{t}): d_lo={d_lo} > m_lo={m_lo}"
                    )
                lam_num, lam_den = lam_mat[(s, t)]
                d_acc += (lam_num * d_lo * (2 * m_lo - d_lo)) // (lam_den * S)
                n_classes_used += 1
        total_corr_lo += (h_num * d_acc) // h_den

    return total_corr_lo, n_classes_used


def compute_affine_and_dir_kk_exact(q, survivors, rho_map, alpha_cache, h2_cache, h3_cache):
    """Exact S=10^24 surviving-head savings with CRT affine (Z/144Z)^2 + D4+ direction collisions.

    Computes BOTH:
      - W19 D4 savings restricted to r in {5, 7, 11}
      - W20 D4+ savings over ALL odd primes 5 <= r < q dividing gcd(e_1, e_2)
    """
    if not survivors:
        return {
            "gen_lo_S": 0,
            "aff_save_lo_S": 0,
            "comb_w19_save_lo_S": 0,
            "comb_all_save_lo_S": 0,
            "dir_incr_all_over_w19_lo_S": 0,
            "n_pairs_aff_imp": 0,
            "n_pairs_dir_w19_imp": 0,
            "n_pairs_dir_all_imp": 0,
            "n_pairs_dir_extra_imp": 0,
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
        for r, vr in odd_dict.items():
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

    w19_set = set(DIR_PRIMES_W19)

    def pair_dir_ratios(dirs1, dirs2):
        if not dirs1 or not dirs2:
            return F(1), F(1)
        rat_w19 = F(1)
        rat_all = F(1)
        for r, g1 in dirs1.items():
            g2 = dirs2.get(r)
            if g2 is not None:
                cf = dir_collision_factor(g1, g2, r)
                rat_all *= cf
                if r in w19_set:
                    rat_w19 *= cf
        return rat_w19, rat_all

    d0_num, d0_den = D0.numerator, D0.denominator
    tot_gen_lo = 0
    tot_aff_save_lo = 0
    tot_comb_w19_lo = 0
    tot_comb_all_lo = 0
    tot_dir_incr_all_over_w19_lo = 0
    n_aff_imp = 0
    n_dir_w19_imp = 0
    n_dir_all_imp = 0
    n_dir_extra_imp = 0

    def process_pair(it1, it2, mult, an, ad, num_n):
        nonlocal tot_gen_lo, tot_aff_save_lo, tot_comb_w19_lo, tot_comb_all_lo
        nonlocal tot_dir_incr_all_over_w19_lo, n_aff_imp, n_dir_w19_imp, n_dir_all_imp, n_dir_extra_imp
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
        rat_w19, rat_all = pair_dir_ratios(d1, d2)

        tot_gen_lo += gen_lo
        aff_used_hi = aff_hi if aff_hi < gen_lo else gen_hi
        if aff_hi < gen_lo:
            tot_aff_save_lo += (gen_lo - aff_hi)
            n_aff_imp += mult

        if rat_w19 < 1:
            n_dir_w19_imp += mult
            c_w19_hi = cdiv(aff_used_hi * rat_w19.numerator, rat_w19.denominator)
        else:
            c_w19_hi = aff_hi if aff_hi < gen_lo else gen_hi

        if rat_all < 1:
            n_dir_all_imp += mult
            c_all_hi = cdiv(aff_used_hi * rat_all.numerator, rat_all.denominator)
        else:
            c_all_hi = aff_hi if aff_hi < gen_lo else gen_hi

        if rat_all < rat_w19:
            n_dir_extra_imp += mult

        if c_w19_hi < gen_lo:
            tot_comb_w19_lo += (gen_lo - c_w19_hi)
        if c_all_hi < gen_lo:
            tot_comb_all_lo += (gen_lo - c_all_hi)

        if rat_all < rat_w19:
            aff_used_lo = (w_lo * an * num_n) // aff_den if aff_hi < gen_lo else gen_lo
            c_w19_lo = (aff_used_lo * rat_w19.numerator) // rat_w19.denominator
            if c_all_hi < c_w19_lo:
                tot_dir_incr_all_over_w19_lo += (c_w19_lo - c_all_hi)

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

    return {
        "gen_lo_S": tot_gen_lo,
        "aff_save_lo_S": tot_aff_save_lo,
        "comb_w19_save_lo_S": tot_comb_w19_lo,
        "comb_all_save_lo_S": tot_comb_all_lo,
        "dir_incr_all_over_w19_lo_S": tot_dir_incr_all_over_w19_lo,
        "n_pairs_aff_imp": n_aff_imp,
        "n_pairs_dir_w19_imp": n_dir_w19_imp,
        "n_pairs_dir_all_imp": n_dir_all_imp,
        "n_pairs_dir_extra_imp": n_dir_extra_imp,
    }


def main():
    t_start = perf_counter()
    out_dir = os.path.dirname(os.path.abspath(__file__))
    out_json = os.path.join(out_dir, "w20a02_heavy16_d6_scarf_results.json")

    print("=" * 116)
    print("WAVE 20A-02: HEAVY-16 [29, 97] EXTENDED PURE-INTEGER-BALL D2+ / D4+ / STRATIFIED RATIONAL SCARF")
    print(f"Schedule: delta={DELTA}, D_r={D_PRIOR}, charge_den={CHARGE_DEN}, D0={D0}, MAX_RHO={MAX_RHO}, M={M_WHEEL}")
    print(f"Upgrades: DMAX=1000->{DMAX}, (S_MAX,T_MAX)=(12,7)->({S_MAX},{T_MAX}), DIR_PRIMES={{5,7,11}}->all odd 5<=r<q")
    print("Guarantees: 0 bare asserts | 0 floats in certified bounds | B=10^40 | S=10^24")
    print("=" * 116)

    rho_map, lam_base, lam_fn, n_tele = verify_and_build_lambda(RHO_JSON)
    lam_mat = {
        (s, t): (lam_fn(s, t).numerator, lam_fn(s, t).denominator)
        for s in range(S_MAX + 1)
        for t in range(T_MAX + 1)
    }
    print(f"[Lambda] Verified 15/15 base + {(S_MAX+1)*(T_MAX+1)}/{(S_MAX+1)*(T_MAX+1)} extended lambda >= 0; {n_tele}/45 telescoping PASS.")

    with open(W19_HEAVY_JSON) as fh:
        w19_j = json.load(fh)
    w19_by_q = {row["q"]: row for row in w19_j["rows"]}
    check(sorted(w19_by_q.keys()) == Q16, "Wave 19A-01 Heavy-16 prime list mismatch")

    t_sieve = perf_counter()
    ps_set = set(h16.primes_upto(2 * CUTOFF + 1))
    sieve_ms = int((perf_counter() - t_sieve) * 1000)
    print(f"[Sieve] Primes up to {2 * CUTOFF + 1} in {sieve_ms} ms ({len(ps_set)} primes)")

    t_dft = perf_counter()
    psi, c1, c2 = w17.build_mod_basis_ball([5, 7, 11])
    idx2, idx3, t2, t3 = w17.precompute_23_blocks(psi)
    _, B_rho = w17.compute_B_matrices_ball(t2, t3, idx2, idx3, c1, c2, M_WHEEL)
    pref_vecs = build_base_prefix_vectors_ball(psi, c1, c2, S_MAX, T_MAX)
    pref_unpacked = {
        key: (
            [z[0] for z in vec],
            [z[1] for z in vec],
            [z[2] for z in vec],
            [(r if r >= 0 else -r) + (im if im >= 0 else -im) for r, im, _ in vec],
        )
        for key, vec in pref_vecs.items()
    }
    dft_setup_ms = int((perf_counter() - t_dft) * 1000)
    print(f"[DFT] Built exact B=10^40 basis + B_rho + extended prefix vectors in {dft_setup_ms} ms\n")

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

    hdr = (
        f"{'q':>3s} | {'W19_Scf':>9s} | {'W20_BBMST':>9s} | {'W20_ScfU':>9s} | {'W20_ScfR':>9s} | "
        f"{'vs_W19_U':>8s} | {'vs_W19_R':>8s} | {'mu_rho':>9s} | {'mu*':>9s} | {'Mode_R':<22s} | {'ms':>6s}"
    )
    print(hdr)
    print("-" * len(hdr))

    rows_out = []
    tot_w19_d2d4_S = 0
    tot_w19_scf_S = 0
    tot_w20_bbmst_S = 0
    tot_w20_scf_unif_S = 0
    tot_w20_scf_rho_S = 0
    tot_w20_d2_only_bbmst_S = 0
    tot_dir_extra_stg_S = 0
    tot_surv = 0
    max_dft_rad_B = 0
    active_unif = 0
    clamped_unif = 0
    active_rho = 0
    clamped_rho = 0

    for q in Q16:
        t0 = perf_counter()
        w19_row = w19_by_q[q]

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
        check(qw_rho_hi == int(w19_row["exact_ball_qw_rho_hi_S"]), f"q={q}: qw_rho_hi_S mismatch vs W19A-01")
        if rad_r > max_dft_rad_B:
            max_dft_rad_B = rad_r

        # Section D2+ (DMAX=5000, S_MAX=16, T_MAX=10) + ded_1d + ded_1d_rho + survivors
        prior_ps = [r for r in all_ps if r < q]
        delta_abd, h_odd_map, d_odd_list, ded_1d, ded_1d_rho, survivors, stats = (
            compute_head_pos_gcd_ded1d_and_survivors(q, M_WHEEL, CUTOFF, DMAX, ps_set, rho_map)
        )
        corr_pg_lo, n_cls = compute_pos_gcd_correction_lo(
            q, M_WHEEL, psi, prior_ps, d_odd_list, delta_abd, h_odd_map,
            pref_unpacked, lam_mat, S_MAX, T_MAX
        )
        check(corr_pg_lo >= int(w19_row["corr_pos_gcd_lo_S"]), f"q={q}: corr_pg_lo regressed vs W19A-01")
        q_pg_hi = qw_rho_hi - corr_pg_lo
        check(q_pg_hi >= 0, f"q={q}: q_pg_hi < 0")

        # Section D4+ (all odd primes 5 <= r < q) + W19 cross-check
        kk = compute_affine_and_dir_kk_exact(q, survivors, rho_map, alpha_cache, h2_cache, h3_cache)
        check(kk["aff_save_lo_S"] == int(w19_row["aff_save_lo_S"]), f"q={q}: aff_save_lo_S mismatch vs W19A-01")
        check(kk["gen_lo_S"] == int(w19_row["gen_head_lo_S"]), f"q={q}: gen_head_lo_S mismatch vs W19A-01")
        check(kk["comb_w19_save_lo_S"] == int(w19_row["comb_aff_dir_save_lo_S"]), f"q={q}: comb_w19 mismatch vs W19A-01")
        check(stats["n_surv"] == int(w19_row["stats"]["n_surv"]), f"q={q}: n_surv mismatch vs W19A-01")
        check(kk["comb_all_save_lo_S"] >= kk["comb_w19_save_lo_S"], f"q={q}: D4+ save < D4 save")

        # Exact M2 upper bounds (scaled by S)
        q_d2p_d4w19_hi = q_pg_hi - kk["comb_w19_save_lo_S"]
        q_d2p_d4all_hi = q_pg_hi - kk["comb_all_save_lo_S"]
        check(q_d2p_d4all_hi >= 0 and q_d2p_d4all_hi <= q_d2p_d4w19_hi, f"q={q}: invalid M2 upper bound")

        stg_w19_d2d4_S = int(w19_row["stg_d2d4_hi_S"])
        stg_w19_scf_S = int(w19_row["stg_d2d4_scarf_ceil_S"])
        stg_w20_d2only_S = q_to_stg_hi(q_d2p_d4w19_hi)
        stg_w20_bbmst_S = q_to_stg_hi(q_d2p_d4all_hi)
        stg_dir_extra_S = (kk["dir_incr_all_over_w19_lo_S"] * c_den) // c_num

        # Uniform W19-compatible mu_hi
        m1_w385 = m1_wheel_exact(q, M_WHEEL, rho_map=None)
        m1_net = m1_w385 - ded_1d
        check(m1_net >= 0, f"q={q}: negative m1_net")
        check(floor_S_frac(ded_1d) == int(w19_row["ded_1d_floor_S"]), f"q={q}: ded_1d mismatch vs W19A-01")
        mu_unif_hi = MAX_RHO * m1_net
        check(ceil_S_frac(mu_unif_hi) == int(w19_row["mu_hi_ceil_S"]), f"q={q}: mu_unif_hi mismatch vs W19A-01")

        # Stratified exact (a, b)-rho mu_rho_hi
        m1_rho_w385 = m1_wheel_exact(q, M_WHEEL, rho_map=rho_map)
        mu_rho_hi = m1_rho_w385 - ded_1d_rho
        check(0 <= mu_rho_hi <= mu_unif_hi, f"q={q}: invalid mu_rho_hi")

        # Exact rational Scarf bounds (zero square roots)
        m2_fr = F(q_d2p_d4all_hi, S)
        sc_unif_fr, mode_unif, mu_star_fr = scarf_rational(mu_unif_hi, m2_fr, DELTA)
        sc_rho_fr, mode_rho, _ = scarf_rational(mu_rho_hi, m2_fr, DELTA)
        stg_w20_scf_unif_S = ceil_S_frac(sc_unif_fr)
        stg_w20_scf_rho_S = ceil_S_frac(sc_rho_fr)

        check(stg_w20_scf_unif_S <= stg_w20_bbmst_S, f"q={q}: scf_unif > bbmst")
        check(stg_w20_scf_rho_S <= stg_w20_scf_unif_S, f"q={q}: scf_rho > scf_unif")
        check(stg_w20_scf_unif_S <= stg_w19_scf_S, f"q={q}: scf_unif > W19 scarf")

        if mode_unif == "SCARF_RATIONAL_ACTIVE":
            active_unif += 1
        else:
            clamped_unif += 1
        if mode_rho == "SCARF_RATIONAL_ACTIVE":
            active_rho += 1
        else:
            clamped_rho += 1

        dt_ms = int((perf_counter() - t0) * 1000)

        tot_w19_d2d4_S += stg_w19_d2d4_S
        tot_w19_scf_S += stg_w19_scf_S
        tot_w20_d2_only_bbmst_S += stg_w20_d2only_S
        tot_w20_bbmst_S += stg_w20_bbmst_S
        tot_w20_scf_unif_S += stg_w20_scf_unif_S
        tot_w20_scf_rho_S += stg_w20_scf_rho_S
        tot_dir_extra_stg_S += stg_dir_extra_S
        tot_surv += stats["n_surv"]

        print(
            f"{q:3d} | {fmt_dec_S(stg_w19_scf_S):>9s} | {fmt_dec_S(stg_w20_bbmst_S):>9s} | "
            f"{fmt_dec_S(stg_w20_scf_unif_S):>9s} | {fmt_dec_S(stg_w20_scf_rho_S):>9s} | "
            f"{fmt_pct_num(stg_w20_scf_unif_S - stg_w19_scf_S, stg_w19_scf_S, 2):>8s} | "
            f"{fmt_pct_num(stg_w20_scf_rho_S - stg_w19_scf_S, stg_w19_scf_S, 2):>8s} | "
            f"{fmt_dec_S(ceil_S_frac(mu_rho_hi)):>9s} | {fmt_dec_S(floor_S_frac(mu_star_fr)):>9s} | "
            f"{mode_rho:<22s} | {dt_ms:6d}",
            flush=True,
        )

        rows_out.append({
            "q": q,
            "w19_stg_d2d4_hi_S": str(stg_w19_d2d4_S),
            "w19_stg_d2d4_scarf_ceil_S": str(stg_w19_scf_S),
            "w19_mode_d2d4": w19_row["mode_d2d4"],
            "exact_ball_qw_rho_hi_S": str(qw_rho_hi),
            "dft_rad_rho_B": str(rad_r),
            "corr_pos_gcd_w19_lo_S": str(w19_row["corr_pos_gcd_lo_S"]),
            "corr_pos_gcd_w20_lo_S": str(corr_pg_lo),
            "q_pos_gcd_noaff_hi_S": str(q_pg_hi),
            "aff_save_lo_S": str(kk["aff_save_lo_S"]),
            "comb_w19_save_lo_S": str(kk["comb_w19_save_lo_S"]),
            "comb_all_save_lo_S": str(kk["comb_all_save_lo_S"]),
            "dir_incr_all_over_w19_lo_S": str(kk["dir_incr_all_over_w19_lo_S"]),
            "stg_dir_extra_lo_S": str(stg_dir_extra_S),
            "q_d2p_d4w19_hi_S": str(q_d2p_d4w19_hi),
            "q_d2p_d4all_hi_S": str(q_d2p_d4all_hi),
            "stg_w20_d2p_d4w19_hi_S": str(stg_w20_d2only_S),
            "stg_w20_bbmst_hi_S": str(stg_w20_bbmst_S),
            "m1_w385_ceil_S": str(ceil_S_frac(m1_w385)),
            "ded_1d_floor_S": str(floor_S_frac(ded_1d)),
            "mu_unif_hi_ceil_S": str(ceil_S_frac(mu_unif_hi)),
            "m1_rho_w385_ceil_S": str(ceil_S_frac(m1_rho_w385)),
            "ded_1d_rho_floor_S": str(floor_S_frac(ded_1d_rho)),
            "mu_rho_hi_ceil_S": str(ceil_S_frac(mu_rho_hi)),
            "mu_star_w20_floor_S": str(floor_S_frac(mu_star_fr)),
            "stg_w20_scf_unif_ceil_S": str(stg_w20_scf_unif_S),
            "mode_unif": mode_unif,
            "stg_w20_scf_rho_ceil_S": str(stg_w20_scf_rho_S),
            "mode_rho": mode_rho,
            "n_d_odd": len(d_odd_list),
            "n_std_classes_used": n_cls,
            "n_pairs_aff_imp": kk["n_pairs_aff_imp"],
            "n_pairs_dir_w19_imp": kk["n_pairs_dir_w19_imp"],
            "n_pairs_dir_all_imp": kk["n_pairs_dir_all_imp"],
            "n_pairs_dir_extra_imp": kk["n_pairs_dir_extra_imp"],
            "stats": stats,
            "runtime_ms": dt_ms,
        })

    print("-" * len(hdr))
    print(
        f"TOT | {fmt_dec_S(tot_w19_scf_S):>9s} | {fmt_dec_S(tot_w20_bbmst_S):>9s} | "
        f"{fmt_dec_S(tot_w20_scf_unif_S):>9s} | {fmt_dec_S(tot_w20_scf_rho_S):>9s} | "
        f"{fmt_pct_num(tot_w20_scf_unif_S - tot_w19_scf_S, tot_w19_scf_S, 2):>8s} | "
        f"{fmt_pct_num(tot_w20_scf_rho_S - tot_w19_scf_S, tot_w19_scf_S, 2):>8s} | "
        f"{'':>9s} | {'':>9s} | {'':<22s} | {'':>6s}"
    )

    total_ms = int((perf_counter() - t_start) * 1000)

    print("\n=== SUMMARY TOTALS (EXACT S = 10^24 CEILING INTEGERS) ===")
    summary_items = [
        ("W19A-01 D2+D4 (BBMST)", tot_w19_d2d4_S),
        ("W19A-01 D2+D4+RatScarf", tot_w19_scf_S),
        ("W20A-02 D2++D4 (BBMST)", tot_w20_d2_only_bbmst_S),
        ("W20A-02 D2++D4+ (BBMST)", tot_w20_bbmst_S),
        ("W20A-02 D2++D4++RatScf(Unif)", tot_w20_scf_unif_S),
        ("W20A-02 D2++D4++RatScf(Rho)", tot_w20_scf_rho_S),
    ]
    for label, val in summary_items:
        print(
            f"  {label:<28s}: {fmt_dec_S(val, S, 6)}  "
            f"(exact_S={val})  "
            f"vs W19 Scf: {fmt_pct_num(val - tot_w19_scf_S, tot_w19_scf_S, 4)}"
        )
    print(f"  Scarf modes (Unif mu_hi)    : {active_unif} active / {clamped_unif} clamped")
    print(f"  Scarf modes (Rho  mu_hi)    : {active_rho} active / {clamped_rho} clamped")
    print(f"  D4+ extra over D4 (stg_lo)  : {fmt_dec_S(tot_dir_extra_stg_S, S, 6)} (exact_S={tot_dir_extra_stg_S})")
    print(f"  Total survivors             : {tot_surv} | Unique H cached: {len(alpha_cache)} | Max DFT rad (B): {max_dft_rad_B}")
    print(f"  Total runtime               : {total_ms} ms")

    payload = {
        "wave": "20A-02",
        "title": "Heavy-16 [29, 97] Extended Pure-Integer-Ball D2+ / D4+ / Stratified Rational Scarf",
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
            "DIR_PRIMES_W19": list(DIR_PRIMES_W19),
            "DIR_PRIMES_W20": "all odd primes 5 <= r < q",
            "Q16": Q16,
        },
        "lambda_verification": {
            "all_15_base_nonnegative": True,
            "all_extended_nonnegative": True,
            "extended_grid_size": (S_MAX + 1) * (T_MAX + 1),
            "telescoping_cases_passed": n_tele,
        },
        "totals": {
            "w19_d2d4_bbmst_hi_S": str(tot_w19_d2d4_S),
            "w19_d2d4_bbmst_dec": fmt_dec_S(tot_w19_d2d4_S, S, 6),
            "w19_d2d4_rat_scarf_hi_S": str(tot_w19_scf_S),
            "w19_d2d4_rat_scarf_dec": fmt_dec_S(tot_w19_scf_S, S, 6),
            "w20_d2p_d4w19_bbmst_hi_S": str(tot_w20_d2_only_bbmst_S),
            "w20_d2p_d4w19_bbmst_dec": fmt_dec_S(tot_w20_d2_only_bbmst_S, S, 6),
            "w20_bbmst_hi_S": str(tot_w20_bbmst_S),
            "w20_bbmst_dec": fmt_dec_S(tot_w20_bbmst_S, S, 6),
            "w20_scf_unif_hi_S": str(tot_w20_scf_unif_S),
            "w20_scf_unif_dec": fmt_dec_S(tot_w20_scf_unif_S, S, 6),
            "w20_scf_rho_hi_S": str(tot_w20_scf_rho_S),
            "w20_scf_rho_dec": fmt_dec_S(tot_w20_scf_rho_S, S, 6),
            "w20_dir_extra_over_w19_stg_lo_S": str(tot_dir_extra_stg_S),
            "pct_w20_bbmst_vs_w19_scf": fmt_pct_num(tot_w20_bbmst_S - tot_w19_scf_S, tot_w19_scf_S, 4),
            "pct_w20_scf_unif_vs_w19_scf": fmt_pct_num(tot_w20_scf_unif_S - tot_w19_scf_S, tot_w19_scf_S, 4),
            "pct_w20_scf_rho_vs_w19_scf": fmt_pct_num(tot_w20_scf_rho_S - tot_w19_scf_S, tot_w19_scf_S, 4),
            "active_unif": active_unif,
            "clamped_unif": clamped_unif,
            "active_rho": active_rho,
            "clamped_rho": clamped_rho,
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
