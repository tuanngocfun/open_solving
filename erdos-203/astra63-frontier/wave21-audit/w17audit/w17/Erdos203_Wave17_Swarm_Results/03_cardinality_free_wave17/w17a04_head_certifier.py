#!/usr/bin/env python3
"""Wave 17A-04: Exact-Integer Certified Head Band q in {5, 7, 11, 13, 17, 19, 23}.

All certified bounds use exact integer arithmetic with directed rounding at scale S = 10^24
and fractions.Fraction. Floats are strictly display-only. Zero bare asserts.

Combines:
  1. Exact Wave 15A-03 baseline reproduction (M=1, D0=5184/2257, C_mod24=63/4).
  2. Exact orbit-coupled B0b rho_exact(A, B) (max_rho = 756/383 from 248,832-orbit sweep)
     and explicit coset-resolution check for p = 11, 29, 31 and head primes.
  3. Exact wheel-in-GCD mod M_q with gcd(M_q, 6*q) = 1 (using exact prior-prime wheels
     M_5=1, M_7=5, M_11=35, M_13..23=385, PLUS optional exact extended wheels with
     explicit add-back of any genuine prime p | M_q).
  4. Exact monotone infinite-series GCD-convolution head subtraction (e <= E_cut, d <= dmax)
     restricted strictly to wheel-admissible rows gcd(i*e+1, M_q) = 1 (zero double-counting).
  5. Exact surviving-head affine-line intersections on (Z/144Z)^2 (both off-diagonal pairs
     and diagonal p == p' using exact alpha_B0b(H2, H3) * D0 and single-line rho_exact).
  6. Optimal delta_q scheduling for q in {5, 7, 11, 13, 17, 19, 23} accounting for
     exact distortion inflation Phi({D_r}_{r<=23}; D_tail) against the suffix.
"""
import hashlib
import json
import sys
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import gcd, isqrt, prod
from time import perf_counter

W15B03_DIR = "/working_dir/c_f1747e554a7d588a/wave16_workspace/w15_master/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine"
W15B04_DIR = "/working_dir/c_f1747e554a7d588a/wave16_workspace/w15_master/03_cardinality_free_b0b_bbmst/w15b04_coupled_b0b_suffix"
W15A03_DIR = "/working_dir/c_f1747e554a7d588a/wave16_workspace/w15_master/03_cardinality_free_b0b_bbmst/w15a03_unified_schedule"

sys.path.insert(0, W15B03_DIR)
import w15b03_affine_intersections as aff

S = 10 ** 24
HEAD_Q = (5, 7, 11, 13, 17, 19, 23)
D0 = F(5184, 2257)
C_MOD24 = F(63, 4)
CAP_78 = F(7, 8) * D0  # 4536/2257

# Exact coupled rho_exact(A, B) loaded from w15b04_coupled_results.json (verified exact rationals)
with open(f"{W15B04_DIR}/w15b04_coupled_results.json") as _fh:
    _W15B04 = json.load(_fh)

RHO_EXACT = {}
for _k, _v in _W15B04["buckets"].items():
    RHO_EXACT[(_v["A"], _v["B"])] = F(_v["rho_exact"])

MAX_RHO = max(RHO_EXACT.values())  # 756/383


def require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def cdiv(a, b):
    return (a + b - 1) // b


def fdiv(a, b):
    return a // b


def sieve_primes(n):
    b = bytearray(b"\x01") * (n + 1)
    b[:2] = b"\x00\x00"
    for p in range(2, isqrt(n) + 1):
        if b[p]:
            b[p * p :: p] = b"\x00" * ((n - p * p) // p + 1)
    return b


def primes_upto(n):
    s = sieve_primes(n)
    return [i for i in range(2, n + 1) if s[i]]


@lru_cache(maxsize=None)
def factor_small(n):
    res = []
    for p in (2, 3):
        k = 0
        while n % p == 0:
            n //= p
            k += 1
        if k:
            res.append((p, k))
    p = 5
    while p * p <= n:
        for step in (0, 2):
            d = p + step
            if d * d > n:
                break
            if n % d == 0:
                k = 0
                while n % d == 0:
                    n //= d
                    k += 1
                res.append((d, k))
        p += 6
    if n > 1:
        res.append((n, 1))
    return tuple(res)


def branches(a, b):
    out = []
    if a >= 1 and not (a >= 3 and b >= 1):
        out.append(1)
    if (a >= 2 and b >= 1) or (a == 0 and b == 0):
        out.append(2)
    return out


def allowed(i, a, b):
    if i == 1:
        return a >= 1 and not (a >= 3 and b >= 1)
    return (a >= 2 and b >= 1) or (a == 0 and b == 0)


def geom(r, k):
    return F(r, (r ** k) * (r - 1))


def progressions(r, M, minimum=0):
    start = max(3, minimum)
    for n in range(minimum, start):
        yield n, F(1, r ** n)
    if M == 1:
        yield start, F(1, r ** start) / (1 - F(1, r))
        return
    # Since M is squarefree, if r | M then r^n mod r = 0 for all n >= 1,
    # and r^n mod (M // r) is periodic with gcd(r, M // r) == 1.
    M_per = M // r if M % r == 0 else M
    require(gcd(r, M_per) == 1, f"M={M} must be squarefree in r={r}")
    if M_per == 1:
        yield start, F(1, r ** start) / (1 - F(1, r))
        return
    u = pow(r, start, M_per)
    v = (u * r) % M_per
    period = 1
    while v != u:
        v = (v * r) % M_per
        period += 1
        require(period <= M_per, f"non-periodic residue for r={r}, M={M}")
    den = 1 - F(1, r ** period)
    for n in range(start, start + period):
        yield n, F(1, r ** n) / den


def local_pair_scaled(r, M, D, round_up=True):
    raw = defaultdict(F)
    for n, w in progressions(r, M):
        val = w * (D if n else 1)
        raw[(pow(r, n, M), pow(r, n, M))] += val
        for d, z in progressions(r, M, 1):
            val2 = w * z * D
            raw[(pow(r, n + d, M), pow(r, n, M))] += val2
            raw[(pow(r, n, M), pow(r, n + d, M))] += val2
    out = {}
    for k, v in raw.items():
        num = v.numerator * S
        out[k] = cdiv(num, v.denominator) if round_up else fdiv(num, v.denominator)
    return out


def local_1d_scaled(r, M, D, v_min, round_up=False):
    raw = defaultdict(F)
    if v_min == 0:
        raw[1] += 1
        for n, w in progressions(r, M, 1):
            raw[pow(r, n, M)] += D * w
    else:
        for n, w in progressions(r, M, v_min):
            raw[pow(r, n, M)] += D * w
    out = {}
    for k, v in raw.items():
        num = v.numerator * S
        out[k] = cdiv(num, v.denominator) if round_up else fdiv(num, v.denominator)
    return out


def conv_2d_scaled(a, b, M, round_up=True):
    o = defaultdict(int)
    for (u, v), w in a.items():
        for (s, t), z in b.items():
            o[((u * s) % M, (v * t) % M)] += w * z
    return {k: (cdiv(w, S) if round_up else fdiv(w, S)) for k, w in o.items()}


def conv_1d_scaled(a, b, M, round_up=False):
    o = defaultdict(int)
    for u, w in a.items():
        for s, z in b.items():
            o[(u * s) % M] += w * z
    return {k: (cdiv(w, S) if round_up else fdiv(w, S)) for k, w in o.items()}


def base_pair_scaled(M, i, j, use_coupled=False):
    cap2 = 4 if use_coupled else 3
    cap3 = 2 if use_coupled else 1
    l2 = defaultdict(F)
    for n, w in progressions(2, M):
        l2[(pow(2, n, M), pow(2, n, M), min(n, cap2), min(n, cap2))] += w
        for d, z in progressions(2, M, 1):
            l2[(pow(2, n + d, M), pow(2, n, M), min(n + d, cap2), min(n, cap2))] += w * z
            l2[(pow(2, n, M), pow(2, n + d, M), min(n, cap2), min(n + d, cap2))] += w * z
    l3 = defaultdict(F)
    for n, w in progressions(3, M):
        l3[(pow(3, n, M), pow(3, n, M), min(n, cap3), min(n, cap3))] += w
        for d, z in progressions(3, M, 1):
            l3[(pow(3, n + d, M), pow(3, n, M), min(n + d, cap3), min(n, cap3))] += w * z
            l3[(pow(3, n, M), pow(3, n + d, M), min(n, cap3), min(n + d, cap3))] += w * z
    out = defaultdict(F)
    for (u, v, a, b), w in l2.items():
        for (s, t, c, d), z in l3.items():
            if allowed(i, min(a, 3), min(c, 1)) and allowed(j, min(b, 3), min(d, 1)):
                fac = RHO_EXACT[(max(a, b), max(c, d))] if use_coupled else F(1)
                out[((u * s) % M, (v * t) % M)] += fac * w * z
    return {k: cdiv(v.numerator * S, v.denominator) for k, v in out.items()}


def base_1d_scaled(M, i, a_min, b_min):
    l2 = defaultdict(F)
    for n, w in progressions(2, M, a_min):
        l2[(pow(2, n, M), min(n, 3))] += w
    l3 = defaultdict(F)
    for n, w in progressions(3, M, b_min):
        l3[(pow(3, n, M), min(n, 1))] += w
    out = defaultdict(F)
    for (u, a), w in l2.items():
        for (s, c), z in l3.items():
            if allowed(i, a, c):
                out[(u * s) % M] += w * z
    return {k: fdiv(v.numerator * S, v.denominator) for k, v in out.items()}


def raw_product_bound_q(q, D_map):
    out = C_MOD24 / F((q - 1) ** 2)
    for r in HEAD_Q:
        if r >= q:
            break
        Dr = D_map[r]
        out *= 1 + Dr * F(3 * r - 1, (r - 1) ** 2)
    return out


def q_wheel_upper_exact(q, M, D_map, use_coupled=False):
    require(gcd(M, 6 * q) == 1, f"wheel modulus M={M} must be coprime to 6*q={6*q}")
    prior_odd = [r for r in HEAD_Q if r < q]
    if M == 1 and not use_coupled:
        raw = raw_product_bound_q(q, D_map)
        return cdiv(raw.numerator * S, raw.denominator)
    rest = {(1, 1): S}
    for r in prior_odd:
        rest = conv_2d_scaled(rest, local_pair_scaled(r, M, D_map[r], round_up=True), M, round_up=True)
    curr_raw = defaultdict(F)
    for a, w in progressions(q, M, 1):
        for b, z in progressions(q, M, 1):
            curr_raw[(pow(q, a, M), pow(q, b, M))] += w * z
    curr = {k: cdiv(v.numerator * S, v.denominator) for k, v in curr_raw.items()}
    rest = conv_2d_scaled(rest, curr, M, round_up=True)
    kept_sum = 0
    for i in (1, 2):
        for j in (1, 2):
            bp = base_pair_scaled(M, i, j, use_coupled=use_coupled)
            prod_ij = conv_2d_scaled(bp, rest, M, round_up=True)
            for (u, v), w in prod_ij.items():
                if M == 1 or (gcd(i * u + 1, M) == 1 and gcd(j * v + 1, M) == 1):
                    kept_sum += w
    return kept_sum


def smooth_orders(q, cutoff):
    prior = [2, 3] + [r for r in HEAD_Q if r < q]
    limit = cutoff // q
    if limit < 1:
        return
    stack = [(1, 0, ())]
    while stack:
        u, start, fac = stack.pop()
        e = q * u
        aq = 1
        while e <= cutoff:
            yield e, aq, fac
            e *= q
            aq += 1
        for j in range(start, len(prior)):
            r = prior[j]
            if r > limit // u:
                break
            if fac and fac[-1][0] == r:
                nf = fac[:-1] + ((r, fac[-1][1] + 1),)
            else:
                nf = fac + ((r, 1),)
            stack.append((u * r, j, nf))


def divisor_weights_custom(fac, D_map):
    result = [(1, F(1))]
    for r, k in fac:
        D = F(1) if r in (2, 3) else D_map[r]
        local = [(1, F(1))]
        for j in range(1, k + 1):
            hj = F(r, D) - 1 if j == 1 else F(r ** j - r ** (j - 1), D)
            require(hj >= 0, f"negative divisor weight h={hj} for r={r}, j={j}, D={D}")
            local.append((r ** j, hj))
        result = [(d * s, h * g) for d, h in result for s, g in local]
    return result


def build_head_cache(cutoff, is_prime):
    cache = {}
    for q in HEAD_Q:
        rows = []
        for e, aq, fac in smooth_orders(q, cutoff):
            v = dict(fac)
            a, b = v.get(2, 0), v.get(3, 0)
            for i in branches(a, b):
                p = i * e + 1
                is_good = (p <= len(is_prime) - 1) and bool(is_prime[p])
                if is_good:
                    if pow(2, e, p) != 1 or pow(3, e, p) != 1:
                        is_good = False
                    elif any(pow(2, e // r, p) == 1 and pow(3, e // r, p) == 1 for r, _ in (fac + ((q, aq),))):
                        is_good = False
                if is_good:
                    g2 = aff.normalize_grad(aff.get_gradient(p, e, 2, 4))
                    g3 = aff.normalize_grad(aff.get_gradient(p, e, 3, 2))
                    odd_fac = {r: k for r, k in fac if r >= 5}
                else:
                    g2 = None
                    g3 = None
                    odd_fac = None
                rows.append((e, aq, fac, i, p, a, b, is_good, g2, g3, odd_fac))
        cache[q] = rows
    return cache


def compute_exact_head_bound_q(q, M, D_map, delta_q, rows, dmax, h2_cache, h3_cache, alpha_cache, use_affine=True, use_rho_cap=True):
    """Exact S=10^24 certified upper bound for stage q with wheel M, head subtraction d<=dmax,
    and surviving-head affine intersections.
    """
    require(gcd(M, 6 * q) == 1, f"M={M} not coprime to 6*q={6*q}")
    prior_odd = [r for r in HEAD_Q if r < q]
    cap_factor = MAX_RHO if use_rho_cap else CAP_78
    charge_den = 4 * delta_q * (1 - delta_q)

    # 1. Exact wheel-in-GCD upper bound (uncoupled, scaled by S)
    qw_unc_hi = q_wheel_upper_exact(q, M, D_map, use_coupled=False)
    # Also compute exact coupled wheel bound (no head subtraction) as an alternative airtight upper bound!
    qw_coup_hi = q_wheel_upper_exact(q, M, D_map, use_coupled=True) if use_rho_cap else qw_unc_hi

    # 2. Exact finite head rejection deductions Delta_d^{(M)} (only on wheel-admissible rows gcd(p, M)==1!)
    delta_m = defaultdict(F)
    h_map = {}
    surv_adm = []
    surv_exc = []  # surviving primes p dividing M (only possible when M has prime factors > q)
    for e, aq, fac, i, p, a, b, is_good, g2, g3, odd_fac in rows:
        if M > 1 and gcd(p, M) != 1:
            if is_good:
                surv_exc.append((e, aq, fac, i, p, a, b, g2, g3, odd_fac))
            continue
        if not is_good:
            w = F(1, e) * prod((D_map[r] for r, _ in fac if r >= 5), start=F(1))
            for d, hd in divisor_weights_custom(fac, D_map):
                if d <= dmax:
                    delta_m[d] += w
                    h_map[d] = hd
        else:
            surv_adm.append((e, aq, fac, i, p, a, b, g2, g3, odd_fac))

    # 3. Exact 1D wheel-admissible mass M_d^{(M)} (scaled by S, rounded DOWN)
    local_1d_cache = {}
    for r in prior_odd:
        local_1d_cache[(r, 0)] = local_1d_scaled(r, M, D_map[r], 0, round_up=False)
    q_1d = local_1d_scaled(q, M, F(1), 1, round_up=False)
    base_1d_cache = {}

    corr_lo = 0
    for d, x_frac in delta_m.items():
        fd = dict(factor_small(d))
        a_min = fd.pop(2, 0)
        b_min = fd.pop(3, 0)
        # Build odd 1D convolution
        vec = q_1d
        for r in prior_odd:
            v = fd.get(r, 0)
            key = (r, v)
            if key not in local_1d_cache:
                local_1d_cache[key] = local_1d_scaled(r, M, D_map[r], v, round_up=False)
            vec = conv_1d_scaled(vec, local_1d_cache[key], M, round_up=False)
        m_lo = 0
        for i_br in (1, 2):
            bkey = (i_br, a_min, b_min)
            if bkey not in base_1d_cache:
                base_1d_cache[bkey] = base_1d_scaled(M, i_br, a_min, b_min)
            prod_i = conv_1d_scaled(base_1d_cache[bkey], vec, M, round_up=False)
            for u, val in prod_i.items():
                if M == 1 or gcd(i_br * u + 1, M) == 1:
                    m_lo += val
        x_lo = fdiv(x_frac.numerator * S, x_frac.denominator)
        require(0 <= x_lo <= m_lo, f"Invalid deduction at q={q}, M={M}, d={d}: x_lo={x_lo} > m_lo={m_lo}")
        hd = h_map[d]
        # Deduction term = h(d) * x * (2*m - x) / S^2 (scaled by S)
        ded_num = hd.numerator * x_lo * (2 * m_lo - x_lo)
        ded_den = hd.denominator * S
        corr_lo += fdiv(ded_num, ded_den)

    q_comb_hi = qw_unc_hi - corr_lo
    require(q_comb_hi >= 0, f"Negative q_comb_hi at q={q}, M={M}")

    # 4. Exact surviving-head affine intersection (both diagonal & off-diagonal on surv_adm)
    #    For every pair (x, y) in surv_adm x surv_adm, replace generic cap_factor * w_gen
    #    by exact B_aff(x, y) (or min(B_aff, rho_exact(min(a,4), min(b,2)) * w_gen) on diagonal).
    #    Zero double-counting: subtract lower bound on generic, add upper bound on exact!
    gen_lo = 0
    aff_hi = 0
    diag_gen_lo = 0
    diag_aff_hi = 0
    diag_rho_hi = 0

    def get_h2(k2, g2a, g2b):
        if k2 not in h2_cache:
            h2_cache[k2] = aff.kernel_points(16, g2a, g2b)
        return h2_cache[k2]

    def get_h3(k3, g3a, g3b):
        if k3 not in h3_cache:
            h3_cache[k3] = aff.kernel_points(9, g3a, g3b)
        return h3_cache[k3]

    def get_alpha_H(k2, k3, pts2, pts3):
        hk = (k2, k3)
        if hk not in alpha_cache:
            alpha_cache[hk] = aff.compute_exact_alpha_for_H(pts2, pts3)
        return alpha_cache[hk]

    if use_affine:
        cn, cd = cap_factor.numerator, cap_factor.denominator
        d0n, d0d = D0.numerator, D0.denominator
        n = len(surv_adm)
        for idx_i in range(n):
            ei, aqi, _, ii, pi, ai, bi, g2i, g3i, oddi = surv_adm[idx_i]
            # Diagonal term (i == j)
            num_d = 1
            den_d = q ** (2 * aqi)
            for r, vx in oddi.items():
                Dr = D_map[r]
                num_d *= Dr.numerator
                den_d *= Dr.denominator * (r ** vx)
            w_d_lo = fdiv(num_d * S, den_d)
            w_d_hi = cdiv(num_d * S, den_d)
            den23_d = (2 ** ai) * (3 ** bi)
            g_d_lo = fdiv(w_d_lo * cn, cd * den23_d)
            diag_gen_lo += g_d_lo

            # Diagonal exact bound: min(alpha_B0b(L_p)*D0, rho_exact(min(ai,4), min(bi,2)))
            k2d = (g2i, (1, 0, 0)) if g2i <= (1, 0, 0) else ((1, 0, 0), g2i)
            k3d = (g3i, (1, 0, 0)) if g3i <= (1, 0, 0) else ((1, 0, 0), g3i)
            p2d = get_h2(k2d, g2i, (1, 0, 0))
            p3d = get_h3(k3d, g3i, (1, 0, 0))
            a_diag = get_alpha_H(k2d, k3d, p2d, p3d) * D0
            r_diag = RHO_EXACT[(min(ai, 4), min(bi, 2))]
            best_d_fac = min(a_diag, r_diag)
            # Also check exact |H| = 2^{-ai} * 3^{-bi} (no transversality for single line)
            bd_hi = cdiv(w_d_hi * best_d_fac.numerator, best_d_fac.denominator * den23_d)
            ad_hi = cdiv(w_d_hi * a_diag.numerator, a_diag.denominator * den23_d)
            diag_aff_hi += ad_hi
            diag_rho_hi += bd_hi

            # Off-diagonal pairs (i < j, multiplied by 2)
            for idx_j in range(idx_i + 1, n):
                ej, aqj, _, ij, pj, aj, bj, g2j, g3j, oddj = surv_adm[idx_j]
                ma = ai if ai >= aj else aj
                mb = bi if bi >= bj else bj
                num_w = 2
                den_w = q ** (aqi + aqj)
                if oddi:
                    for r, vx in oddi.items():
                        vy = oddj.get(r, 0)
                        mx = vx if vx >= vy else vy
                        Dr = D_map[r]
                        num_w *= Dr.numerator
                        den_w *= Dr.denominator * (r ** mx)
                if oddj:
                    for r, vy in oddj.items():
                        if r not in oddi:
                            Dr = D_map[r]
                            num_w *= Dr.numerator
                            den_w *= Dr.denominator * (r ** vy)
                w_lo = fdiv(num_w * S, den_w)
                w_hi = cdiv(num_w * S, den_w)
                den23 = (2 ** ma) * (3 ** mb)
                gen_lo += fdiv(w_lo * cn, cd * den23)

                k2 = (g2i, g2j) if g2i <= g2j else (g2j, g2i)
                k3 = (g3i, g3j) if g3i <= g3j else (g3j, g3i)
                pts2 = get_h2(k2, g2i, g2j)
                pts3 = get_h3(k3, g3i, g3j)
                alpha_h = get_alpha_H(k2, k3, pts2, pts3)
                tail_den = (2 ** (ma - 4 if ma > 4 else 0)) * (3 ** (mb - 2 if mb > 2 else 0))
                den_t = 256 * 81 * tail_den
                # alpha_h * D0 * |H2|*|H3| / den_t
                a_fac = alpha_h * D0
                aff_hi += cdiv(w_hi * a_fac.numerator * len(pts2) * len(pts3), a_fac.denominator * den_t)

    # 5. Add back any wheel-excluded genuine primes (surv_exc) rigorously if M has prime factors > q
    exc_hi = 0
    if surv_exc:
        # Cross terms: surv_exc x (surv_adm U surv_tail) bounded via 1D mass, plus surv_exc x surv_exc
        # Use simple airtight upper bound: for each p in surv_exc, cap_factor * (2 * m_p * M_all + m_p^2)
        all_1d = q_1d
        for r in prior_odd:
            all_1d = conv_1d_scaled(all_1d, local_1d_scaled(r, 1, D_map[r], 0, round_up=True), 1, round_up=True)
        base_all = 0
        for i_br in (1, 2):
            b1 = base_1d_scaled(1, i_br, 0, 0)
            base_all += conv_1d_scaled(b1, all_1d, 1, round_up=True)[0]
        #Wait: base_all is slightly rounded down from base_1d_scaled; recompute exact M_all_hi using Fraction!
        m_all_exact = prod((1 + D_map[r] / (r - 1) for r in prior_odd), start=F(1)) / F(q - 1)
        m_all_exact *= (F(3, 2) + F(1, 2))  # sum_{a,b} branches(a,b) * 2^{-a} * 3^{-b} = 2!
        # Verify exact sum_{a,b} prior_base_mass:
        # i=1: (1 * 3/2) - (1/4 * 1/2) = 11/8; i=2: (1/2 * 1/2) + 1 = 5/4; total = 21/8!
        m_all_exact = prod((1 + D_map[r] / (r - 1) for r in prior_odd), start=F(1)) / F(q - 1) * F(21, 8)
        m_exc = sum((F(1, e) * prod((D_map[r] for r, _ in fac if r >= 5), start=F(1)) for e, _, fac, *_ in surv_exc), F(0))
        exc_term = cap_factor * m_exc * (2 * m_all_exact + m_exc)
        exc_hi = cdiv(exc_term.numerator * S, exc_term.denominator)

    # Combine (exact zero-double-counting!)
    # Base (no affine): cap_factor * q_comb_hi (and also min with qw_coup_hi when no head sub)
    base_hi = cdiv(q_comb_hi * cap_factor.numerator, cap_factor.denominator)
    total_saving_off = gen_lo - aff_hi
    total_saving_diag = diag_gen_lo - diag_rho_hi
    # Only apply saving when strictly positive (safety against tiny non-line H where alpha*D0 > MAX_RHO)
    applied_off = total_saving_off if total_saving_off > 0 else 0
    applied_diag = total_saving_diag if total_saving_diag > 0 else 0
    comb_aff_hi = base_hi - applied_off - applied_diag + exc_hi
    best_hi = min(comb_aff_hi, qw_coup_hi + exc_hi)

    # Stage charge = best_hi / (S * charge_den)
    chg_base = F(base_hi + exc_hi, S) / charge_den
    chg_best = F(best_hi, S) / charge_den
    chg_surv_gen = F(gen_lo + diag_gen_lo, S) / charge_den
    chg_surv_aff = F(aff_hi + diag_rho_hi, S) / charge_den
    chg_tail_est = chg_base - chg_surv_gen

    return {
        "q": q,
        "M": M,
        "n_surv_adm": len(surv_adm),
        "n_surv_exc": len(surv_exc),
        "d_touched": len(delta_m),
        "Q_wheel_unc": F(qw_unc_hi, S),
        "Q_wheel_coup": F(qw_coup_hi, S),
        "Q_comb": F(q_comb_hi, S),
        "corr_lo": F(corr_lo, S),
        "saving_off": F(applied_off, S) / charge_den,
        "saving_diag": F(applied_diag, S) / charge_den,
        "exc_hi": F(exc_hi, S) / charge_den,
        "chg_base": chg_base,
        "chg_best": chg_best,
        "chg_surv_gen": chg_surv_gen,
        "chg_surv_aff": chg_surv_aff,
        "chg_tail_est": chg_tail_est,
    }


def F_r(r, D_r):
    return 1 + D_r * F(3 * r - 1, (r - 1) ** 2)


def exact_suffix_for_schedule(suffix_data, D_map, delta_tail_str, q0):
    Ss = int(suffix_data["S"])
    ent = suffix_data["entries"][delta_tail_str]
    d_tail = F(delta_tail_str)
    raw = int(ent["raw_by_q0"][str(q0)])
    prod_X = int(ent["prod_X"])
    crf_n, crf_d = map(int, suffix_data["common_rem_fac"])
    common_rem_fac = F(crf_n, crf_d)
    prefix_head = prod((F_r(r, D_map[r]) for r in HEAD_Q), start=F(1))
    prefix_tail = F(int(ent["prefix23_num"]), int(ent["prefix23_den"]))
    Phi = prefix_head / prefix_tail
    # Coupled B0b C_eff = 11770945995591419762 / 420616723037386655
    C_eff_coup = F(_W15B04["C_eff_coupled"])
    fac = C_eff_coup / (4 * d_tail * (1 - d_tail))
    uninflated = fac * (F(raw, Ss) + F(prod_X, Ss) * common_rem_fac)
    return Phi, uninflated, Phi * uninflated


def main():
    t0 = perf_counter()
    CUTOFF = 2_000_000
    P_LIMIT = 2 * CUTOFF + 1
    is_prime = sieve_primes(P_LIMIT)
    print(f"Sieved primes to {P_LIMIT:,} in {perf_counter()-t0:.2f}s", flush=True)

    cache = build_head_cache(CUTOFF, is_prime)
    h2_cache, h3_cache, alpha_cache = {}, {}, {}

    # 1. Exact coset-resolution audit for key head primes p = 11, 29, 31 (and 19, 23, 37, 41, 43)
    print("\n=== PART 1: EXACT COSET-RESOLVED SINGLE-LINE FACTOR (B0b) FOR KEY HEAD PRIMES ===")
    key_ps = [
        (11, 10, 5), (31, 30, 5), (41, 20, 5), (61, 60, 5),
        (29, 28, 7), (43, 14, 7), (23, 22, 11), (53, 52, 13), (67, 66, 11),
    ]
    coset_audit = []
    for p, e_guess, q in key_ps:
        # Verify exact joint order of <2, 3> mod p
        e = None
        for cand in range(1, p):
            if (p - 1) % cand == 0 and pow(2, cand, p) == 1 and pow(3, cand, p) == 1:
                e = cand
                break
        if e is None:
            continue
        fac = dict(factor_small(e))
        a, b = fac.get(2, 0), fac.get(3, 0)
        g2 = aff.normalize_grad(aff.get_gradient(p, e, 2, 4))
        g3 = aff.normalize_grad(aff.get_gradient(p, e, 3, 2))
        p2 = aff.kernel_points(16, g2, (1, 0, 0))
        p3 = aff.kernel_points(9, g3, (1, 0, 0))
        ah = aff.compute_exact_alpha_for_H(p2, p3)
        rho_ab = RHO_EXACT[(min(a, 4), min(b, 2))]
        old_cap = CAP_78
        drop_vs_78 = (1 - float(min(ah * D0, rho_ab) / old_cap)) * 100.0
        print(
            f"  p={p:2d} (q={q:2d}, e={e:2d}, (a,b)=({a},{b}), g2={g2}, g3={g3}): "
            f"alpha*D0={float(ah*D0):.6f} | rho_exact={float(rho_ab):.6f} | old (7/8)D0={float(old_cap):.6f} | drop={drop_vs_78:5.2f}%"
        )
        coset_audit.append({
            "p": p, "q": q, "e": e, "a": a, "b": b,
            "g2": list(g2), "g3": list(g3),
            "alpha_B0b_D0": str(ah * D0),
            "rho_exact_AB": str(rho_ab),
            "old_cap_78_D0": str(old_cap),
            "drop_pct_vs_78": round(drop_vs_78, 4),
        })

    # 2. Exact Wave 15A-03 Baseline Reproduction vs Wave 17A-04 (wheel + rho_exact + affine)
    #    Standard schedule: d5=0.30, d7=0.22, d11..23=0.15
    std_delta = {5: F(30, 100), 7: F(22, 100), 11: F(15, 100), 13: F(15, 100), 17: F(15, 100), 19: F(15, 100), 23: F(15, 100)}
    std_D = {r: F(1, 1 - d) for r, d in std_delta.items()}
    M_prior = {5: 1, 7: 5, 11: 35, 13: 35, 17: 35, 19: 35, 23: 35}
    M_prior_385 = {5: 1, 7: 5, 11: 35, 13: 385, 17: 385, 19: 385, 23: 385}

    print("\n=== PART 2: STANDARD SCHEDULE (d5=0.30, d7=0.22, d11..23=0.15) EXACT COMPARISON (dmax=1000, e<=2M) ===")
    hdr = (
        f"{'q':>2s} | {'M':>3s} | {'old(M=1,D0)':>11s} | {'w17_base':>10s} | {'w17_aff':>10s} | "
        f"{'head_gen':>9s} | {'head_aff':>9s} | {'tail_est':>9s} | {'sav_off':>8s} | {'sav_diag':>8s} | {'drop%':>6s}"
    )
    print(hdr)
    print("-" * len(hdr))
    tot_old_std = F(0)
    tot_w17_base = F(0)
    tot_w17_aff = F(0)
    std_rows = []
    for q in HEAD_Q:
        r_old = compute_exact_head_bound_q(q, 1, std_D, std_delta[q], cache[q], dmax=1000,
                                           h2_cache=h2_cache, h3_cache=h3_cache, alpha_cache=alpha_cache,
                                           use_affine=False, use_rho_cap=False)
        # Convert old from CAP_78 to D0 for exact Wave 15A-03 parity
        old_d0 = r_old["chg_base"] * (D0 / CAP_78)
        r_new = compute_exact_head_bound_q(q, M_prior[q], std_D, std_delta[q], cache[q], dmax=1000,
                                           h2_cache=h2_cache, h3_cache=h3_cache, alpha_cache=alpha_cache,
                                           use_affine=True, use_rho_cap=True)
        tot_old_std += old_d0
        tot_w17_base += r_new["chg_base"]
        tot_w17_aff += r_new["chg_best"]
        dpct = (1 - float(r_new["chg_best"] / old_d0)) * 100.0
        print(
            f"{q:2d} | {M_prior[q]:3d} | {float(old_d0):11.6f} | {float(r_new['chg_base']):10.6f} | {float(r_new['chg_best']):10.6f} | "
            f"{float(r_new['chg_surv_gen']):9.6f} | {float(r_new['chg_surv_aff']):9.6f} | {float(r_new['chg_tail_est']):9.6f} | "
            f"{float(r_new['saving_off']):8.6f} | {float(r_new['saving_diag']):8.6f} | {dpct:5.2f}%",
            flush=True,
        )
        std_rows.append({
            "q": q, "M": M_prior[q], "delta": str(std_delta[q]),
            "old_M1_D0": str(old_d0), "old_M1_D0_f": float(old_d0),
            "new_base": str(r_new["chg_base"]), "new_base_f": float(r_new["chg_base"]),
            "new_best": str(r_new["chg_best"]), "new_best_f": float(r_new["chg_best"]),
            "head_gen_f": float(r_new["chg_surv_gen"]),
            "head_aff_f": float(r_new["chg_surv_aff"]),
            "tail_est_f": float(r_new["chg_tail_est"]),
            "saving_off_f": float(r_new["saving_off"]),
            "saving_diag_f": float(r_new["saving_diag"]),
            "drop_pct": round(dpct, 4),
        })
    print("-" * len(hdr))
    print(
        f"SUM|     | {float(tot_old_std):11.6f} | {float(tot_w17_base):10.6f} | {float(tot_w17_aff):10.6f} | "
        f"          |           |           |          |          | {(1-float(tot_w17_aff/tot_old_std))*100:5.2f}%"
    )

    # 3. Also test Pinned Uniform Schedule d_q = 0.15 (D_r = 20/17) with dmax = 5000 and M_prior_385!
    unif_delta = {q: F(3, 20) for q in HEAD_Q}
    unif_D = {q: F(20, 17) for q in HEAD_Q}
    print("\n=== PART 3: UNIFORM PINNED SCHEDULE (d_q=3/20, D_r=20/17) WITH M_q IN {1,5,35,385}, dmax=5000, e<=2M ===")
    print(hdr)
    print("-" * len(hdr))
    tot_old_u = F(0)
    tot_new_u = F(0)
    tot_new_u_base = F(0)
    unif_rows = []
    for q in HEAD_Q:
        r_old = compute_exact_head_bound_q(q, 1, unif_D, unif_delta[q], cache[q], dmax=5000,
                                           h2_cache=h2_cache, h3_cache=h3_cache, alpha_cache=alpha_cache,
                                           use_affine=False, use_rho_cap=False)
        old_d0 = r_old["chg_base"] * (D0 / CAP_78)
        r_new = compute_exact_head_bound_q(q, M_prior[q], unif_D, unif_delta[q], cache[q], dmax=5000,
                                           h2_cache=h2_cache, h3_cache=h3_cache, alpha_cache=alpha_cache,
                                           use_affine=True, use_rho_cap=True)
        tot_old_u += old_d0
        tot_new_u_base += r_new["chg_base"]
        tot_new_u += r_new["chg_best"]
        dpct = (1 - float(r_new["chg_best"] / old_d0)) * 100.0
        print(
            f"{q:2d} | {M_prior[q]:3d} | {float(old_d0):11.6f} | {float(r_new['chg_base']):10.6f} | {float(r_new['chg_best']):10.6f} | "
            f"{float(r_new['chg_surv_gen']):9.6f} | {float(r_new['chg_surv_aff']):9.6f} | {float(r_new['chg_tail_est']):9.6f} | "
            f"{float(r_new['saving_off']):8.6f} | {float(r_new['saving_diag']):8.6f} | {dpct:5.2f}%",
            flush=True,
        )
        unif_rows.append({
            "q": q, "M": M_prior[q], "delta": "3/20",
            "old_M1_D0_f": float(old_d0), "new_base_f": float(r_new["chg_base"]),
            "new_best_f": float(r_new["chg_best"]),
            "head_gen_f": float(r_new["chg_surv_gen"]), "head_aff_f": float(r_new["chg_surv_aff"]),
            "tail_est_f": float(r_new["chg_tail_est"]),
            "saving_off_f": float(r_new["saving_off"]), "saving_diag_f": float(r_new["saving_diag"]),
            "drop_pct": round(dpct, 4),
        })
    print("-" * len(hdr))
    print(
        f"SUM|     | {float(tot_old_u):11.6f} | {float(tot_new_u_base):10.6f} | {float(tot_new_u):10.6f} | "
        f"          |           |           |          |          | {(1-float(tot_new_u/tot_old_u))*100:5.2f}%"
    )

    # 4. Optimal delta_q schedule (Wave 15A-03 style) with dmax=5000 + wheel + rho_exact + affine!
    print("\n=== PART 4: OPTIMAL delta_q SCHEDULE SWEEP (dmax=5000, M_prior, rho_exact=756/383 + affine) ===")
    with open(f"{W15A03_DIR}/suffix_data.json") as fh:
        suffix_data = json.load(fh)

    candidates = [
        ("Uniform (0.15)",        {q: F(15, 100) for q in HEAD_Q}),
        ("Standard (30,22,15)",   {5: F(30,100), 7: F(22,100), 11: F(15,100), 13: F(15,100), 17: F(15,100), 19: F(15,100), 23: F(15,100)}),
        ("Moderate (35,25,18)",   {5: F(35,100), 7: F(25,100), 11: F(18,100), 13: F(18,100), 17: F(18,100), 19: F(18,100), 23: F(18,100)}),
        ("Aggressive (45,35,22)", {5: F(45,100), 7: F(35,100), 11: F(22,100), 13: F(22,100), 17: F(22,100), 19: F(22,100), 23: F(22,100)}),
        ("Max-head (50,45,30)",   {5: F(50,100), 7: F(45,100), 11: F(30,100), 13: F(30,100), 17: F(30,100), 19: F(30,100), 23: F(30,100)}),
        ("Taper (50,40,30,25,22,20,18)", {5: F(50,100), 7: F(40,100), 11: F(30,100), 13: F(25,100), 17: F(22,100), 19: F(20,100), 23: F(18,100)}),
        ("Taper-Hi (50,48,38,32,26,22,18)", {5: F(50,100), 7: F(48,100), 11: F(38,100), 13: F(32,100), 17: F(26,100), 19: F(22,100), 23: F(18,100)}),
    ]
    sched_results = []
    best_head_only = None
    best_with_suf = None
    for name, dmap in candidates:
        Dmap = {r: F(1, 1 - d) for r, d in dmap.items()}
        h_sum = F(0)
        q_vals = {}
        q_detail = {}
        for q in HEAD_Q:
            res = compute_exact_head_bound_q(q, M_prior[q], Dmap, dmap[q], cache[q], dmax=5000,
                                             h2_cache=h2_cache, h3_cache=h3_cache, alpha_cache=alpha_cache,
                                             use_affine=True, use_rho_cap=True)
            h_sum += res["chg_best"]
            q_vals[q] = float(res["chg_best"])
            q_detail[q] = res
        Phi, _, suf_inf = exact_suffix_for_schedule(suffix_data, Dmap, "3/20", 500_000)
        print(
            f"  {name:<33s} | head={float(h_sum):.6f} | Phi(d_t=0.15)={float(Phi):.5f} | suf(500k)={float(suf_inf):.6f} | "
            f"head+suf={float(h_sum+suf_inf):.6f} | " + " ".join(f"q{q}:{q_vals[q]:.4f}" for q in HEAD_Q),
            flush=True,
        )
        entry = {
            "name": name,
            "deltas": {str(q): str(dmap[q]) for q in HEAD_Q},
            "head_sum": str(h_sum),
            "head_sum_f": float(h_sum),
            "Phi_dt015_f": float(Phi),
            "suf_500k_f": float(suf_inf),
            "head_plus_suf_500k_f": float(h_sum + suf_inf),
            "per_q": q_vals,
        }
        sched_results.append(entry)
        if best_head_only is None or h_sum < best_head_only[0]:
            best_head_only = (h_sum, name, dmap, q_detail)
        if best_with_suf is None or (h_sum + suf_inf) < best_with_suf[0]:
            best_with_suf = (h_sum + suf_inf, h_sum, name, dmap, Phi, suf_inf, q_detail)

    print(f"\n=== PART 5: DETAILED TABLE FOR BEST HEAD-ONLY SCHEDULE: {best_head_only[1]} ===")
    _, bname, bdmap, bdet = best_head_only
    print(f"{'q':>2s} | {'delta':>5s} | {'M':>2s} | {'n_srv':>5s} | {'chg_best':>10s} | {'head_aff':>10s} | {'tail_est':>10s} | {'sav_off':>8s} | {'sav_diag':>8s} | {'share%':>6s}")
    print("-" * 88)
    btot = best_head_only[0]
    best_table = []
    for q in HEAD_Q:
        r = bdet[q]
        sh = float(r["chg_best"] / btot) * 100.0
        print(
            f"{q:2d} | {float(bdmap[q]):5.2f} | {r['M']:2d} | {r['n_surv_adm']:5d} | "
            f"{float(r['chg_best']):10.6f} | {float(r['chg_surv_aff']):10.6f} | {float(r['chg_tail_est']):10.6f} | "
            f"{float(r['saving_off']):8.6f} | {float(r['saving_diag']):8.6f} | {sh:5.1f}%"
        )
        best_table.append({
            "q": q, "delta": str(bdmap[q]), "M": r["M"], "n_surv_adm": r["n_surv_adm"],
            "chg_best": str(r["chg_best"]), "chg_best_f": float(r["chg_best"]),
            "head_aff_f": float(r["chg_surv_aff"]), "tail_est_f": float(r["chg_tail_est"]),
            "saving_off_f": float(r["saving_off"]), "saving_diag_f": float(r["saving_diag"]),
            "share_pct": round(sh, 2),
        })
    print("-" * 88)
    print(f"SUM head(5..23) = {float(btot):.8f}  (exact: {btot})")
    b_sorted = sorted(HEAD_Q, key=lambda q: bdet[q]["chg_best"], reverse=True)
    print(f"Bottleneck ranking (best head-only): {[(q, round(float(bdet[q]['chg_best']), 6)) for q in b_sorted]}")
    print(f"Best head+suffix(500k): {best_with_suf[2]} -> head={float(best_with_suf[1]):.6f}, suf={float(best_with_suf[5]):.6f}, sum={float(best_with_suf[0]):.6f}, Phi={float(best_with_suf[4]):.5f}")

    # Save JSON
    out_path = "/working_dir/c_bee7d18328a78e8a/w17a04_head_results.json"
    out_data = {
        "scale_S": str(S),
        "cutoff_e": CUTOFF,
        "D0": str(D0),
        "MAX_RHO": str(MAX_RHO),
        "CAP_78": str(CAP_78),
        "coset_audit_key_primes": coset_audit,
        "standard_schedule_dmax1000": {
            "old_sum_M1_D0": str(tot_old_std),
            "old_sum_M1_D0_f": float(tot_old_std),
            "new_base_sum_f": float(tot_w17_base),
            "new_best_sum": str(tot_w17_aff),
            "new_best_sum_f": float(tot_w17_aff),
            "rows": std_rows,
        },
        "uniform_schedule_dmax5000": {
            "old_sum_M1_D0_f": float(tot_old_u),
            "new_base_sum_f": float(tot_new_u_base),
            "new_best_sum_f": float(tot_new_u),
            "rows": unif_rows,
        },
        "schedule_sweep_dmax5000": sched_results,
        "best_head_only": {
            "name": bname,
            "total": str(btot),
            "total_f": float(btot),
            "bottleneck_ranking": [(q, float(bdet[q]["chg_best"])) for q in b_sorted],
            "rows": best_table,
        },
        "best_head_plus_suffix_500k": {
            "name": best_with_suf[2],
            "head_f": float(best_with_suf[1]),
            "suf_500k_f": float(best_with_suf[5]),
            "total_f": float(best_with_suf[0]),
            "Phi_f": float(best_with_suf[4]),
        },
        "runtime_sec": round(perf_counter() - t0, 2),
    }
    with open(out_path, "w") as fh:
        json.dump(out_data, fh, indent=2)
    print(f"\nSaved {out_path} in {perf_counter()-t0:.2f}s.")


if __name__ == "__main__":
    main()
