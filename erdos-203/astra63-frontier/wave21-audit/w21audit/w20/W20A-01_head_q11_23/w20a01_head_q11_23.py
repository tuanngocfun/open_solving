#!/usr/bin/env python3
"""Wave 20A-01: Pure-Integer-Ball D2 + D4 + Exact Rational Scarf on Head Primes q in {11, 13, 17, 19, 23}.

Evaluates q in {11, 13, 17, 19, 23} under the pinned schedule:
  delta = 3/20, D_r = 20/17, charge_den = 51/100, D_0 = 5184/2257, MAX_RHO = 756/383,
  e_cut = 5,000,000, dmax = 1000, s_max = 12, t_max = 7, S = 10^24, B = 10^40.

Wheel moduli:
  - q = 11: M = 35 (5*7), prior odd primes < 11 are {5, 7}.
  - q in {13, 17, 19, 23}: M = 385 (5*7*11), prior odd primes < q.
  (Also reports M = 35 reference run for q in {13, 17, 19, 23} to isolate the M=35->385 gain.)

Methods evaluated (zero bare asserts, zero floats in any certified bound):
  1. W18A-05 / W17A-04 baseline (uniform delta=3/20, M=35, e_cut=2M, dmax=5000).
  2. D2 (coupled-base positive mixed-difference + odd-coordinate GCD convolution, BBMST).
  3. D2 + D4 (deterministic direction-collision buckets on r in {5, 7, 11} with r < q, BBMST).
  4. D2 + D4_all_prior (all odd primes 5 <= r < q in direction-collision buckets, BBMST).
  5. D2 + RatScarf (Codex's exact rational nonnegative Scarf bound, zero square roots).
  6. D2 + D4 + RatScarf.
  7. D2 + D4_all_prior + RatScarf.

Keep Erdos #203 OPEN and Pure/Cube separate.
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
W17_HEAD_JSON = os.path.join(W17_DIR, "w17a04_head_results.json")
W18_JOINT_JSON = "/working_dir/c_f1747e554a7d588a/wave18_pkg/02_division2_explorations/w18a05_joint_q57_results.json"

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
CUTOFF = 5_000_000
DMAX = 1000
S_MAX = 12
T_MAX = 7
Q_HEAD = [11, 13, 17, 19, 23]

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
    """Codex's exact rational nonnegative Scarf bound (zero square roots)."""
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
    """Exact directed-ceiling scaled integer (S = 10^24) upper bound on 1D wheel-filtered M_1^(M)(q)."""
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


def compute_affine_and_dir_kk_exact(q, survivors, rho_map, alpha_cache, h2_cache, h3_cache,
                                    dir_primes_std, dir_primes_all):
    """Exact S=10^24 surviving-head savings with CRT affine (Z/144Z)^2 + D4 direction collisions."""
    if not survivors:
        return {
            "gen_lo_S": 0,
            "aff_save_lo_S": 0,
            "dir_only_save_lo_S": 0,
            "comb_save_lo_S": 0,
            "comb_all_save_lo_S": 0,
            "dir_incr_over_aff_lo_S": 0,
            "dir_all_incr_over_std_lo_S": 0,
            "n_pairs_aff_imp": 0,
            "n_pairs_dir_imp": 0,
            "n_pairs_dir_all_imp": 0,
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
        for r in dir_primes_all:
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

    def pair_dir_ratios(dirs1, dirs2):
        if not dirs1 or not dirs2:
            return F(1), F(1)
        rat_std = F(1)
        rat_all = F(1)
        for r in dir_primes_all:
            g1 = dirs1.get(r)
            g2 = dirs2.get(r)
            if g1 is not None and g2 is not None:
                f = dir_collision_factor(g1, g2, r)
                rat_all *= f
                if r in dir_primes_std:
                    rat_std *= f
        return rat_std, rat_all

    d0_num, d0_den = D0.numerator, D0.denominator
    tot_gen_lo = 0
    tot_aff_save_lo = 0
    tot_dir_only_save_lo = 0
    tot_comb_save_lo = 0
    tot_comb_all_save_lo = 0
    tot_dir_incr_lo = 0
    tot_dir_all_incr_lo = 0
    n_aff_imp = 0
    n_dir_imp = 0
    n_dir_all_imp = 0

    def process_pair(it1, it2, mult, an, ad, num_n):
        nonlocal tot_gen_lo, tot_aff_save_lo, tot_dir_only_save_lo
        nonlocal tot_comb_save_lo, tot_comb_all_save_lo
        nonlocal tot_dir_incr_lo, tot_dir_all_incr_lo
        nonlocal n_aff_imp, n_dir_imp, n_dir_all_imp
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
        dir_rat_std, dir_rat_all = pair_dir_ratios(d1, d2)

        tot_gen_lo += gen_lo
        aff_used_hi = aff_hi if aff_hi < gen_lo else gen_hi
        if aff_hi < gen_lo:
            tot_aff_save_lo += (gen_lo - aff_hi)
            n_aff_imp += mult

        aff_used_lo = (w_lo * an * num_n) // aff_den if aff_hi < gen_lo else gen_lo

        if dir_rat_std < 1:
            n_dir_imp += mult
            dir_only_hi = cdiv(gen_hi * dir_rat_std.numerator, dir_rat_std.denominator)
            if dir_only_hi < gen_lo:
                tot_dir_only_save_lo += (gen_lo - dir_only_hi)
            comb_hi = cdiv(aff_used_hi * dir_rat_std.numerator, dir_rat_std.denominator)
            if comb_hi < gen_lo:
                tot_comb_save_lo += (gen_lo - comb_hi)
            if comb_hi < aff_used_lo:
                tot_dir_incr_lo += (aff_used_lo - comb_hi)
        else:
            comb_hi = aff_used_hi
            if aff_hi < gen_lo:
                tot_comb_save_lo += (gen_lo - aff_hi)

        if dir_rat_all < 1:
            n_dir_all_imp += mult
            comb_all_hi = cdiv(aff_used_hi * dir_rat_all.numerator, dir_rat_all.denominator)
            if comb_all_hi < gen_lo:
                tot_comb_all_save_lo += (gen_lo - comb_all_hi)
            comb_std_lo = (
                (aff_used_lo * dir_rat_std.numerator) // dir_rat_std.denominator
                if dir_rat_std < 1 else aff_used_lo
            )
            if comb_all_hi < comb_std_lo:
                tot_dir_all_incr_lo += (comb_std_lo - comb_all_hi)
        else:
            if aff_hi < gen_lo:
                tot_comb_all_save_lo += (gen_lo - aff_hi)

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
    for r in dir_primes_all:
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
            "collision_ratio_S": str((coll_ratio.numerator * S) // coll_ratio.denominator),
            "D4_KK_telescoping_D_once_q_S": str((kk_sav.numerator * S) // kk_sav.denominator),
        }

    return {
        "gen_lo_S": tot_gen_lo,
        "aff_save_lo_S": tot_aff_save_lo,
        "dir_only_save_lo_S": tot_dir_only_save_lo,
        "comb_save_lo_S": tot_comb_save_lo,
        "comb_all_save_lo_S": tot_comb_all_save_lo,
        "dir_incr_over_aff_lo_S": tot_dir_incr_lo,
        "dir_all_incr_over_std_lo_S": tot_dir_all_incr_lo,
        "n_pairs_aff_imp": n_aff_imp,
        "n_pairs_dir_imp": n_dir_imp,
        "n_pairs_dir_all_imp": n_dir_all_imp,
        "buckets_r": buckets_r,
    }


def eval_wheel_group(q_list, primes_M, ps_set, rho_map, lam_fn, alpha_cache, h2_cache, h3_cache, w17_by_q):
    """Evaluate exact ball DFT + D2 + D4 + RatScarf for a list of primes sharing wheel modulus M."""
    M = 1
    for pm in primes_M:
        M *= pm
    all_ps = h16.primes_upto(max(q_list))

    t_dft = perf_counter()
    psi, c1, c2 = w17.build_mod_basis_ball(primes_M)
    idx2, idx3, t2, t3 = w17.precompute_23_blocks(psi)
    _, B_rho = w17.compute_B_matrices_ball(t2, t3, idx2, idx3, c1, c2, M)
    pref_vecs = build_base_prefix_vectors_ball(psi, c1, c2, S_MAX, T_MAX)
    dft_setup_ms = int((perf_counter() - t_dft) * 1000)

    prod_2d = [[BALL_ONE] * M for _ in range(M)]
    odd_lt_first = [r for r in all_ps if 5 <= r < min(q_list)]
    for r in odd_lt_first:
        ridx, rtab = w17.build_local_2d_table(psi, r, is_q=False)
        for i in range(M):
            ri = ridx[i]
            row = prod_2d[i]
            trow = rtab[ri]
            for j in range(M):
                row[j] = b_mul(row[j], trow[ridx[j]])
    last_q = min(q_list)

    c_num, c_den = CHARGE_DEN.numerator, CHARGE_DEN.denominator

    def q_to_stg_hi(q_S):
        return cdiv(q_S * c_den, c_num)

    def q_to_stg_lo(q_S):
        return (q_S * c_den) // c_num

    out = []
    for q in q_list:
        t0 = perf_counter()
        prior_ps = [r for r in all_ps if r < q]
        dir_primes_all = tuple(r for r in prior_ps if r >= 5)
        dir_primes_std = tuple(r for r in (5, 7, 11) if r < q)

        for r in all_ps:
            if last_q <= r < q:
                ridx, rtab = w17.build_local_2d_table(psi, r, is_q=False)
                for i in range(M):
                    ri = ridx[i]
                    row = prod_2d[i]
                    trow = rtab[ri]
                    for j in range(M):
                        row[j] = b_mul(row[j], trow[ridx[j]])
        last_q = q

        qidx, qtab = w17.build_local_2d_table(psi, q, is_q=True)
        re_r = 0
        rad_r = 0
        for i in range(M):
            qi = qidx[i]
            prow = prod_2d[i]
            qtrow = qtab[qi]
            brrow = B_rho[i]
            for j in range(M):
                m_ij = b_mul(prow[j], qtrow[qidx[j]])
                tr = b_mul(brrow[j], m_ij)
                re_r += tr[0]
                rad_r += tr[2]
        qw_rho_hi = cdiv((re_r + rad_r) * S, B)

        delta_abd, h_odd_map, d_odd_list, ded_1d, survivors, stats = (
            compute_head_pos_gcd_ded1d_and_survivors(q, M, CUTOFF, DMAX, ps_set)
        )
        corr_pg_lo, n_cls = compute_pos_gcd_correction_lo(
            q, M, psi, prior_ps, d_odd_list, delta_abd, h_odd_map,
            pref_vecs, lam_fn, S_MAX, T_MAX
        )
        q_pg_hi = qw_rho_hi - corr_pg_lo
        check(q_pg_hi >= 0, f"q={q} M={M}: q_pg_hi < 0")

        kk = compute_affine_and_dir_kk_exact(
            q, survivors, rho_map, alpha_cache, h2_cache, h3_cache,
            dir_primes_std, dir_primes_all
        )
        aff_save_lo = kk["aff_save_lo_S"]
        comb_save_lo = kk["comb_save_lo_S"]
        comb_all_save_lo = kk["comb_all_save_lo_S"]
        gen_head_lo = kk["gen_lo_S"]

        q_d2_hi = q_pg_hi - aff_save_lo
        q_d2d4_hi = q_pg_hi - comb_save_lo
        q_d2d4_all_hi = q_pg_hi - comb_all_save_lo
        check(q_d2_hi >= 0 and q_d2d4_hi >= 0 and q_d2d4_all_hi >= 0, f"q={q} M={M}: negative M2")
        check(q_pg_hi >= gen_head_lo, f"q={q} M={M}: gen_head_lo > q_pg_hi")
        tail_d2_hi = q_pg_hi - gen_head_lo

        stg_d2_S = q_to_stg_hi(q_d2_hi)
        stg_d2d4_S = q_to_stg_hi(q_d2d4_hi)
        stg_d2d4_all_S = q_to_stg_hi(q_d2d4_all_hi)
        stg_d2_tail_S = q_to_stg_hi(tail_d2_hi)
        stg_dir_incr_S = q_to_stg_lo(kk["dir_incr_over_aff_lo_S"])
        stg_dir_all_incr_S = q_to_stg_lo(kk["dir_all_incr_over_std_lo_S"])

        # Exact certified first-moment upper bound mu_hi(q)
        m1_w = m1_wheel_exact(q, M)
        m1_net = m1_w - ded_1d
        check(m1_net >= 0, f"q={q} M={M}: negative m1_net")
        mu_hi = MAX_RHO * m1_net

        sc_d2_fr, mode_d2, mu_star_d2 = scarf_rational(mu_hi, F(q_d2_hi, S), DELTA)
        stg_d2_scarf_S = ceil_S_frac(sc_d2_fr)
        sc_d2d4_fr, mode_d2d4, mu_star_d2d4 = scarf_rational(mu_hi, F(q_d2d4_hi, S), DELTA)
        stg_d2d4_scarf_S = ceil_S_frac(sc_d2d4_fr)
        sc_d2d4_all_fr, mode_d2d4_all, mu_star_d2d4_all = scarf_rational(mu_hi, F(q_d2d4_all_hi, S), DELTA)
        stg_d2d4_all_scarf_S = ceil_S_frac(sc_d2d4_all_fr)

        check(stg_d2_scarf_S <= stg_d2_S, f"q={q} M={M}: D2 scarf > D2 BBMST")
        check(stg_d2d4_scarf_S <= stg_d2d4_S, f"q={q} M={M}: D2+D4 scarf > D2+D4 BBMST")
        check(stg_d2d4_all_scarf_S <= stg_d2d4_all_S, f"q={q} M={M}: D2+D4_all scarf > BBMST")
        check(stg_d2d4_all_scarf_S <= stg_d2d4_scarf_S, f"q={q} M={M}: D2+D4_all scarf > D2+D4 scarf")

        # Exact W18A-05/W17A-04 baseline scaled integer (from uniform_schedule_dmax5000 new_best_f)
        w17_row = w17_by_q[q]
        w18_base_S = ceil_S_frac(F(str(w17_row["new_best_f"])))
        dt_ms = int((perf_counter() - t0) * 1000)

        out.append({
            "q": q,
            "M": M,
            "dir_primes_std": list(dir_primes_std),
            "dir_primes_all": list(dir_primes_all),
            "w18a05_base_S": str(w18_base_S),
            "w18a05_base_dec": fmt_dec_S(w18_base_S),
            "exact_ball_qw_rho_hi_S": str(qw_rho_hi),
            "dft_rad_rho_B": str(rad_r),
            "corr_pos_gcd_lo_S": str(corr_pg_lo),
            "q_pos_gcd_noaff_hi_S": str(q_pg_hi),
            "aff_save_lo_S": str(aff_save_lo),
            "dir_only_save_lo_S": str(kk["dir_only_save_lo_S"]),
            "comb_aff_dir_save_lo_S": str(comb_save_lo),
            "comb_aff_dir_all_save_lo_S": str(comb_all_save_lo),
            "dir_incr_over_aff_lo_S": str(kk["dir_incr_over_aff_lo_S"]),
            "dir_all_incr_over_std_lo_S": str(kk["dir_all_incr_over_std_lo_S"]),
            "q_d2_hi_S": str(q_d2_hi),
            "q_d2d4_hi_S": str(q_d2d4_hi),
            "q_d2d4_all_hi_S": str(q_d2d4_all_hi),
            "gen_head_lo_S": str(gen_head_lo),
            "tail_d2_hi_S": str(tail_d2_hi),
            "m1_w_ceil_S": str(ceil_S_frac(m1_w)),
            "ded_1d_floor_S": str(floor_S_frac(ded_1d)),
            "m1_net_ceil_S": str(ceil_S_frac(m1_net)),
            "mu_hi_ceil_S": str(ceil_S_frac(mu_hi)),
            "stg_d2_hi_S": str(stg_d2_S),
            "stg_d2d4_hi_S": str(stg_d2d4_S),
            "stg_d2d4_all_hi_S": str(stg_d2d4_all_S),
            "stg_d2_tail_hi_S": str(stg_d2_tail_S),
            "stg_dir_incr_over_aff_lo_S": str(stg_dir_incr_S),
            "stg_dir_all_incr_over_std_lo_S": str(stg_dir_all_incr_S),
            "stg_d2_scarf_ceil_S": str(stg_d2_scarf_S),
            "mode_d2": mode_d2,
            "mu_star_d2_floor_S": str(floor_S_frac(mu_star_d2)),
            "stg_d2d4_scarf_ceil_S": str(stg_d2d4_scarf_S),
            "mode_d2d4": mode_d2d4,
            "mu_star_d2d4_floor_S": str(floor_S_frac(mu_star_d2d4)),
            "stg_d2d4_all_scarf_ceil_S": str(stg_d2d4_all_scarf_S),
            "mode_d2d4_all": mode_d2d4_all,
            "mu_star_d2d4_all_floor_S": str(floor_S_frac(mu_star_d2d4_all)),
            "pct_d2d4_all_scarf_vs_w18a05": fmt_pct_num(stg_d2d4_all_scarf_S - w18_base_S, w18_base_S, 4),
            "n_d_odd": len(d_odd_list),
            "n_std_classes_used": n_cls,
            "n_pairs_aff_imp": kk["n_pairs_aff_imp"],
            "n_pairs_dir_imp": kk["n_pairs_dir_imp"],
            "n_pairs_dir_all_imp": kk["n_pairs_dir_all_imp"],
            "stats": stats,
            "dir_buckets_mod_r": kk["buckets_r"],
            "runtime_ms": dt_ms,
        })
    return out, dft_setup_ms


def main():
    t_start = perf_counter()
    out_dir = os.path.dirname(os.path.abspath(__file__))
    out_json = os.path.join(out_dir, "w20a01_head_q11_23_results.json")

    print("=" * 116)
    print("WAVE 20A-01: PURE-INTEGER-BALL D2 + D4 + EXACT RATIONAL SCARF ON HEAD q in {11, 13, 17, 19, 23}")
    print(f"Schedule: delta={DELTA}, D_r={D_PRIOR}, charge_den={CHARGE_DEN}, D0={D0}, MAX_RHO={MAX_RHO}")
    print(f"Params: e_cut={CUTOFF}, dmax={DMAX}, s_max={S_MAX}, t_max={T_MAX}, S=10^24, B=10^40")
    print("Guarantees: 0 bare asserts | 0 floats in certified bounds | 0 raw Euler scaling | 0 D_r squaring")
    print("=" * 116)

    rho_map, lam_base, lam_fn, n_tele = verify_and_build_lambda(RHO_JSON)
    print(f"[Lambda] Verified 15/15 base lambda(s,t) >= 0 and {n_tele}/45 telescoping reconstructions PASS.")

    with open(W17_HEAD_JSON) as fh:
        w17_head = json.load(fh)
    with open(W18_JOINT_JSON) as fh:
        w18_joint = json.load(fh)

    w17_by_q = {r["q"]: r for r in w17_head["uniform_schedule_dmax5000"]["rows"]}
    q57_w18_fr = F(w18_joint["certified_all_offset_scarf_table"][0]["scarf_certified_all_offsets"])
    q57_w18_S = ceil_S_frac(q57_w18_fr)
    q57_w17_fr = sum((F(str(w17_by_q[q]["new_best_f"])) for q in (5, 7)), F(0))
    q11_23_w18_S = sum(ceil_S_frac(F(str(w17_by_q[q]["new_best_f"]))) for q in Q_HEAD)
    w18a05_head_S = q57_w18_S + q11_23_w18_S
    print(f"[Baseline] W18A-05 head = q57({fmt_dec_S(q57_w18_S)}) + q11..23({fmt_dec_S(q11_23_w18_S)}) = {fmt_dec_S(w18a05_head_S)}")

    t_sieve = perf_counter()
    ps_set = set(h16.primes_upto(2 * CUTOFF + 1))
    sieve_ms = int((perf_counter() - t_sieve) * 1000)
    print(f"[Sieve] Primes up to {2 * CUTOFF + 1} in {sieve_ms} ms ({len(ps_set)} primes)\n")

    alpha_cache = {}
    h2_cache = {}
    h3_cache = {}

    # 1. Best valid wheel per prime: M=35 for q=11, M=385 for q in {13, 17, 19, 23}
    rows_35_11, dft35_ms = eval_wheel_group(
        [11], [5, 7], ps_set, rho_map, lam_fn, alpha_cache, h2_cache, h3_cache, w17_by_q
    )
    rows_385_13_23, dft385_ms = eval_wheel_group(
        [13, 17, 19, 23], [5, 7, 11], ps_set, rho_map, lam_fn, alpha_cache, h2_cache, h3_cache, w17_by_q
    )
    best_rows = rows_35_11 + rows_385_13_23

    # 2. Also evaluate M=35 for q in {13, 17, 19, 23} to isolate wheel-modulus gain (M=35 -> M=385)
    rows_35_13_23, _ = eval_wheel_group(
        [13, 17, 19, 23], [5, 7], ps_set, rho_map, lam_fn, alpha_cache, h2_cache, h3_cache, w17_by_q
    )
    m35_rows = rows_35_11 + rows_35_13_23

    hdr = (
        f"{'q':>3s} | {'M':>3s} | {'W18A05':>9s} | {'D2_BBM':>9s} | {'D2D4_B':>9s} | "
        f"{'D2D4A_B':>9s} | {'D2+Scf':>9s} | {'D2D4+Sc':>9s} | {'D2D4A+S':>9s} | "
        f"{'vs_W18':>8s} | {'Mode':<22s} | {'ms':>6s}"
    )
    print("=== PRIMARY RUN (M=35 for q=11; M=385 for q=13,17,19,23) ===")
    print(hdr)
    print("-" * len(hdr))

    tot_w18_S = 0
    tot_d2_S = 0
    tot_d2d4_S = 0
    tot_d2d4_all_S = 0
    tot_d2_scf_S = 0
    tot_d2d4_scf_S = 0
    tot_d2d4_all_scf_S = 0
    tot_tail_S = 0
    tot_surv = 0

    for row in best_rows:
        w18s = int(row["w18a05_base_S"])
        d2s = int(row["stg_d2_hi_S"])
        d2d4s = int(row["stg_d2d4_hi_S"])
        d2d4as = int(row["stg_d2d4_all_hi_S"])
        d2sc = int(row["stg_d2_scarf_ceil_S"])
        d2d4sc = int(row["stg_d2d4_scarf_ceil_S"])
        d2d4asc = int(row["stg_d2d4_all_scarf_ceil_S"])
        tot_w18_S += w18s
        tot_d2_S += d2s
        tot_d2d4_S += d2d4s
        tot_d2d4_all_S += d2d4as
        tot_d2_scf_S += d2sc
        tot_d2d4_scf_S += d2d4sc
        tot_d2d4_all_scf_S += d2d4asc
        tot_tail_S += int(row["stg_d2_tail_hi_S"])
        tot_surv += row["stats"]["n_surv"]

        print(
            f"{row['q']:3d} | {row['M']:3d} | {fmt_dec_S(w18s):>9s} | {fmt_dec_S(d2s):>9s} | "
            f"{fmt_dec_S(d2d4s):>9s} | {fmt_dec_S(d2d4as):>9s} | {fmt_dec_S(d2sc):>9s} | "
            f"{fmt_dec_S(d2d4sc):>9s} | {fmt_dec_S(d2d4asc):>9s} | "
            f"{fmt_pct_num(d2d4asc - w18s, w18s, 2):>8s} | {row['mode_d2d4_all']:<22s} | {row['runtime_ms']:6d}"
        )

    print("-" * len(hdr))
    print(
        f"TOT | {'mix':>3s} | {fmt_dec_S(tot_w18_S):>9s} | {fmt_dec_S(tot_d2_S):>9s} | "
        f"{fmt_dec_S(tot_d2d4_S):>9s} | {fmt_dec_S(tot_d2d4_all_S):>9s} | {fmt_dec_S(tot_d2_scf_S):>9s} | "
        f"{fmt_dec_S(tot_d2d4_scf_S):>9s} | {fmt_dec_S(tot_d2d4_all_scf_S):>9s} | "
        f"{fmt_pct_num(tot_d2d4_all_scf_S - tot_w18_S, tot_w18_S, 2):>8s} | {'':<22s} | {'':>6s}"
    )

    print("\n=== DIAGNOSTIC: ALL M=35 (isolates D2+D4+RatScarf gain without M=35->385) ===")
    tot_m35_d2d4a_scf_S = sum(int(r["stg_d2d4_all_scarf_ceil_S"]) for r in m35_rows)
    for r in m35_rows:
        w18s = int(r["w18a05_base_S"])
        d2d4asc = int(r["stg_d2d4_all_scarf_ceil_S"])
        print(
            f"  q={r['q']:2d} (M=35): W18={fmt_dec_S(w18s)}  D2={fmt_dec_S(int(r['stg_d2_hi_S']))}  "
            f"D2D4A+Scf={fmt_dec_S(d2d4asc)}  ({fmt_pct_num(d2d4asc - w18s, w18s, 2)})"
        )
    print(
        f"  TOT (M=35)  : W18={fmt_dec_S(tot_w18_S)}  D2D4A+Scf={fmt_dec_S(tot_m35_d2d4a_scf_S)}  "
        f"({fmt_pct_num(tot_m35_d2d4a_scf_S - tot_w18_S, tot_w18_S, 2)})"
    )

    new_head_d2_S = q57_w18_S + tot_d2_S
    new_head_d2d4_S = q57_w18_S + tot_d2d4_S
    new_head_d2d4_all_S = q57_w18_S + tot_d2d4_all_S
    new_head_d2_scf_S = q57_w18_S + tot_d2_scf_S
    new_head_d2d4_scf_S = q57_w18_S + tot_d2d4_scf_S
    new_head_d2d4_all_scf_S = q57_w18_S + tot_d2d4_all_scf_S

    total_ms = int((perf_counter() - t_start) * 1000)

    print("\n=== SUMMARY TOTALS (EXACT S = 10^24 CEILING INTEGERS) ===")
    for label, val in [
        ("W18A-05 q=11..23", tot_w18_S),
        ("W20A-01 D2 (BBMST)", tot_d2_S),
        ("W20A-01 D2+D4 (BBMST)", tot_d2d4_S),
        ("W20A-01 D2+D4_all (BBMST)", tot_d2d4_all_S),
        ("W20A-01 D2+RatScarf", tot_d2_scf_S),
        ("W20A-01 D2+D4+RatScarf", tot_d2d4_scf_S),
        ("W20A-01 D2+D4_all+RatScarf", tot_d2d4_all_scf_S),
    ]:
        print(
            f"  {label:<28s}: {fmt_dec_S(val, S, 6)}  (exact_S={val})  "
            f"vs W18 q11..23: {fmt_pct_num(val - tot_w18_S, tot_w18_S, 4)}"
        )

    print("\n=== IMPLIED FULL HEAD (q=5,7 W18A-05 + q=11..23 W20A-01) ===")
    for label, val in [
        ("W18A-05 head baseline", w18a05_head_S),
        ("Head w/ D2+D4+RatScarf", new_head_d2d4_scf_S),
        ("Head w/ D2+D4_all+RatScarf", new_head_d2d4_all_scf_S),
    ]:
        print(
            f"  {label:<28s}: {fmt_dec_S(val, S, 6)}  (exact_S={val})  "
            f"vs W18A-05 head: {fmt_pct_num(val - w18a05_head_S, w18a05_head_S, 4)}"
        )
    print(f"  Total survivors (primary)   : {tot_surv} | Unique H cached: {len(alpha_cache)}")
    print(f"  DFT setup (M=35 / M=385)    : {dft35_ms} ms / {dft385_ms} ms | Sieve: {sieve_ms} ms")
    print(f"  Total runtime               : {total_ms} ms")

    payload = {
        "wave": "20A-01",
        "title": "Pure-Integer-Ball D2 + D4 + Exact Rational Scarf on Head q in {11, 13, 17, 19, 23}",
        "status_erdos_203": "OPEN",
        "pure_cube_separate": True,
        "constants": {
            "S": str(S),
            "B": str(B),
            "DELTA": str(DELTA),
            "D_PRIOR": str(D_PRIOR),
            "CHARGE_DEN": str(CHARGE_DEN),
            "D0": str(D0),
            "MAX_RHO": str(MAX_RHO),
            "CUTOFF": CUTOFF,
            "DMAX": DMAX,
            "S_MAX": S_MAX,
            "T_MAX": T_MAX,
            "Q_HEAD": Q_HEAD,
        },
        "lambda_verification": {
            "all_15_nonnegative": True,
            "telescoping_cases_passed": n_tele,
            "lambda_base": {f"({s},{t})": str(v) for (s, t), v in sorted(lam_base.items())},
        },
        "w18a05_head_breakdown": {
            "q57_w18a05_exact": str(q57_w18_fr),
            "q57_w18a05_ceil_S": str(q57_w18_S),
            "q57_w18a05_dec": fmt_dec_S(q57_w18_S),
            "q57_w17a04_dec": fmt_dec_S(ceil_S_frac(q57_w17_fr)),
            "q11_23_w18a05_ceil_S": str(tot_w18_S),
            "q11_23_w18a05_dec": fmt_dec_S(tot_w18_S),
            "full_w18a05_head_ceil_S": str(w18a05_head_S),
            "full_w18a05_head_dec": fmt_dec_S(w18a05_head_S),
        },
        "totals_q11_23": {
            "w18a05_base_hi_S": str(tot_w18_S),
            "w18a05_base_dec": fmt_dec_S(tot_w18_S),
            "d2_bbmst_hi_S": str(tot_d2_S),
            "d2_bbmst_dec": fmt_dec_S(tot_d2_S),
            "d2d4_bbmst_hi_S": str(tot_d2d4_S),
            "d2d4_bbmst_dec": fmt_dec_S(tot_d2d4_S),
            "d2d4_all_bbmst_hi_S": str(tot_d2d4_all_S),
            "d2d4_all_bbmst_dec": fmt_dec_S(tot_d2d4_all_S),
            "d2_rat_scarf_hi_S": str(tot_d2_scf_S),
            "d2_rat_scarf_dec": fmt_dec_S(tot_d2_scf_S),
            "d2d4_rat_scarf_hi_S": str(tot_d2d4_scf_S),
            "d2d4_rat_scarf_dec": fmt_dec_S(tot_d2d4_scf_S),
            "d2d4_all_rat_scarf_hi_S": str(tot_d2d4_all_scf_S),
            "d2d4_all_rat_scarf_dec": fmt_dec_S(tot_d2d4_all_scf_S),
            "m35_all_d2d4_all_rat_scarf_hi_S": str(tot_m35_d2d4a_scf_S),
            "m35_all_d2d4_all_rat_scarf_dec": fmt_dec_S(tot_m35_d2d4a_scf_S),
            "tail_d2_stg_hi_S": str(tot_tail_S),
            "tail_d2_stg_dec": fmt_dec_S(tot_tail_S),
            "pct_d2_vs_w18a05": fmt_pct_num(tot_d2_S - tot_w18_S, tot_w18_S, 4),
            "pct_d2d4_vs_w18a05": fmt_pct_num(tot_d2d4_S - tot_w18_S, tot_w18_S, 4),
            "pct_d2d4_all_vs_w18a05": fmt_pct_num(tot_d2d4_all_S - tot_w18_S, tot_w18_S, 4),
            "pct_d2_scarf_vs_w18a05": fmt_pct_num(tot_d2_scf_S - tot_w18_S, tot_w18_S, 4),
            "pct_d2d4_scarf_vs_w18a05": fmt_pct_num(tot_d2d4_scf_S - tot_w18_S, tot_w18_S, 4),
            "pct_d2d4_all_scarf_vs_w18a05": fmt_pct_num(tot_d2d4_all_scf_S - tot_w18_S, tot_w18_S, 4),
            "pct_m35_all_vs_w18a05": fmt_pct_num(tot_m35_d2d4a_scf_S - tot_w18_S, tot_w18_S, 4),
        },
        "implied_full_head_with_w18a05_q57": {
            "d2_bbmst_hi_S": str(new_head_d2_S),
            "d2_bbmst_dec": fmt_dec_S(new_head_d2_S),
            "d2d4_bbmst_hi_S": str(new_head_d2d4_S),
            "d2d4_bbmst_dec": fmt_dec_S(new_head_d2d4_S),
            "d2d4_all_bbmst_hi_S": str(new_head_d2d4_all_S),
            "d2d4_all_bbmst_dec": fmt_dec_S(new_head_d2d4_all_S),
            "d2_rat_scarf_hi_S": str(new_head_d2_scf_S),
            "d2_rat_scarf_dec": fmt_dec_S(new_head_d2_scf_S),
            "d2d4_rat_scarf_hi_S": str(new_head_d2d4_scf_S),
            "d2d4_rat_scarf_dec": fmt_dec_S(new_head_d2d4_scf_S),
            "d2d4_all_rat_scarf_hi_S": str(new_head_d2d4_all_scf_S),
            "d2d4_all_rat_scarf_dec": fmt_dec_S(new_head_d2d4_all_scf_S),
            "pct_d2d4_scarf_vs_w18a05_head": fmt_pct_num(new_head_d2d4_scf_S - w18a05_head_S, w18a05_head_S, 4),
            "pct_d2d4_all_scarf_vs_w18a05_head": fmt_pct_num(new_head_d2d4_all_scf_S - w18a05_head_S, w18a05_head_S, 4),
        },
        "runtime_ms": {
            "sieve_ms": sieve_ms,
            "dft35_setup_ms": dft35_ms,
            "dft385_setup_ms": dft385_ms,
            "total_ms": total_ms,
        },
        "unique_H_cached": len(alpha_cache),
        "total_surv_primary": tot_surv,
        "rows_primary": best_rows,
        "rows_m35_diagnostic": m35_rows,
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
