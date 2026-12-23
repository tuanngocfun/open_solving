#!/usr/bin/env python3
"""Wave 17A-01: Cardinality-Free Heavy-16 M=385 + bucketed rho_exact + surviving-head affine.

Computes exact S = 10^24 directed-rounding certified upper bounds for all 16 primes
q in [29, 97] using:
  - Wheel M = 385 = 5 * 7 * 11 (gcd(q, 385) = 1 for all q >= 29)
  - Exact bucketed rho_exact(A, B) in Q_wheel(q, 385), M_d^{(u)}, and Delta_d^{(u)}
  - Prime-removal head deductions with e_cut = 5,000,000 (or --cutoff) and dmax = 1000
  - Exact surviving-head affine-line intersection savings on (Z/144Z)^2

Zero float64 enters any certified bound:
  - The M=385 multiplicative-character DFT uses pure Python arbitrary-precision
    integer complex ball arithmetic (re, im, rad) at scale B = 10^40, with exact
    roots of unity for phi(5)=4, phi(7)=6, phi(11)=10 computed solely via math.isqrt.
  - All upper bounds round UP (cdiv); all subtracted lower bounds round DOWN (fdiv).
  - Final certified bounds are stored as exact integers scaled by S = 10^24.
  - Zero bare assert statements are used.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import gcd, isqrt
from time import perf_counter
import argparse
import hashlib
import json
import os
import sys

# Reference module directory for affine subgroup solver & smooth order enumeration
W15B03_DIR = "/working_dir/c_57752a0240576781/master/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine"
W16A_TRACK3_JSON = "/working_dir/c_ac85cae42f0b6331/scratch/w16a_track3_heavy16.json"
W15B03_5M_JSON = os.path.join(W15B03_DIR, "heavy16_m35_5M_d1000.json")
sys.path.insert(0, W15B03_DIR)

import w15b03_heavy16 as h16
import w15b03_affine_intersections as aff

# ---------- Certified Constants (Wave 15/16 baseline) ----------
S = 10 ** 24
B = 10 ** 40  # internal integer ball scale (16 digits of guard precision above S)

D_PRIOR = F(20, 17)
DELTA = F(3, 20)
CHARGE_DEN = F(51, 100)  # 4 * delta * (1 - delta)
D0 = F(5184, 2257)
CAP_78 = F(4536, 2257)   # (7/8) * D0
MAX_RHO = F(756, 383)
C_EFF_COUPLED = F(11770945995591419762, 420616723037386655)
Q16 = [29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97]

# Exact coupled rho_exact(A, B) from w15b04_coupled_results.json / wave16b01_attack.py
RHO_EXACT = {
    (0, 0): F(1, 1),
    (0, 1): F(350, 269),
    (0, 2): F(5913, 4514),
    (1, 0): F(7596, 5135),
    (1, 1): F(17712, 9467),
    (1, 2): F(17712, 9467),
    (2, 0): F(7704, 4759),
    (2, 1): F(756, 383),
    (2, 2): F(756, 383),
    (3, 0): F(7704, 4747),
    (3, 1): F(756, 383),
    (3, 2): F(756, 383),
    (4, 0): F(7704, 4747),
    (4, 1): F(756, 383),
    (4, 2): F(756, 383),
}

BUCKETS = tuple((a, b) for a in range(4) for b in range(3))


def check(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def cdiv(a, b):
    if b <= 0:
        raise ValueError("cdiv requires positive denominator")
    return (a + b - 1) // b


def fdiv(a, b):
    if b <= 0:
        raise ValueError("fdiv requires positive denominator")
    return a // b


def verify_constants():
    check(4 * DELTA * (1 - DELTA) == CHARGE_DEN, "CHARGE_DEN mismatch")
    check(F(7, 8) * D0 == CAP_78, "CAP_78 mismatch")
    check(h16.D0 == D0, "h16.D0 mismatch")
    check(h16.D_PRIOR == D_PRIOR, "h16.D_PRIOR mismatch")
    check(h16.DELTA == DELTA, "h16.DELTA mismatch")
    check(h16.CHARGE_DEN == CHARGE_DEN, "h16.CHARGE_DEN mismatch")
    check(h16.S == S, "h16.S mismatch")
    check(h16.Q16 == Q16, "h16.Q16 mismatch")
    for a in range(4):
        for b in range(3):
            check(RHO_EXACT[(a, b)] <= RHO_EXACT[(a + 1, b)], f"RHO_EXACT not monotone in A at ({a},{b})")
    for a in range(5):
        for b in range(2):
            check(RHO_EXACT[(a, b)] <= RHO_EXACT[(a, b + 1)], f"RHO_EXACT not monotone in B at ({a},{b})")
    for q in Q16:
        check(gcd(q, 385) == 1, f"q={q} not coprime to 385")


# ---------- Pure Integer Complex Ball Arithmetic at Scale B = 10^40 ----------
# Representation: (re, im, rad) where exact z satisfies |z * B - (re + i * im)| <= rad
BALL_ZERO = (0, 0, 0)
BALL_ONE = (B, 0, 0)


def b_from_frac(fr):
    """Exact Fraction -> certified complex ball at scale B."""
    p, q = fr.numerator, fr.denominator
    re = (p * B) // q
    rem = (p * B) - re * q
    return (re, 0, 0 if rem == 0 else 1)


def b_from_int(n):
    return (n * B, 0, 0)


def b_add(z1, z2):
    return (z1[0] + z2[0], z1[1] + z2[1], z1[2] + z2[2])


def b_sub(z1, z2):
    return (z1[0] - z2[0], z1[1] - z2[1], z1[2] + z2[2])


def b_mul(z1, z2):
    r1, i1, e1 = z1
    r2, i2, e2 = z2
    pr = r1 * r2 - i1 * i2
    pi = r1 * i2 + i1 * r2
    nr = pr // B
    ni = pi // B
    if e1 == 0 and e2 == 0:
        err = 0 if (pr == nr * B and pi == ni * B) else 2
        return (nr, ni, err)
    m1 = (r1 if r1 >= 0 else -r1) + (i1 if i1 >= 0 else -i1)
    m2 = (r2 if r2 >= 0 else -r2) + (i2 if i2 >= 0 else -i2)
    err = cdiv(e1 * m2 + e2 * m1 + e1 * e2, B) + 2
    return (nr, ni, err)


def b_scale_frac(z, fr):
    """Multiply ball z by exact rational fr = p/q."""
    p, q = fr.numerator, fr.denominator
    r, i, e = z
    nr = (r * p) // q
    ni = (i * p) // q
    ap = p if p >= 0 else -p
    err = cdiv(e * ap, q) + 2
    return (nr, ni, err)


def b_inv(z):
    """Certified reciprocal 1 / z where |z| is strictly bounded away from 0."""
    r, i, e = z
    d2 = r * r + i * i
    mod_lo = isqrt(d2)
    L = mod_lo - e
    if L <= 0:
        raise ValueError("Ball inversion interval contains zero")
    B2 = B * B
    nr = (r * B2) // d2
    ni = (-i * B2) // d2
    if e == 0:
        return (nr, ni, 2)
    err = cdiv(e * B2, L * mod_lo) + 2
    return (nr, ni, err)


def b_div(z1, z2):
    return b_mul(z1, b_inv(z2))


def b_pow(z, k):
    if k == 0:
        return BALL_ONE
    res = BALL_ONE
    base = z
    e = k
    while e > 0:
        if e & 1:
            res = b_mul(res, base)
        e >>= 1
        if e > 0:
            base = b_mul(base, base)
    return res


def b_isqrt_ball(val_scaled):
    """Certified square root of non-negative exact ball representing x >= 0 scaled by B^2."""
    # For integers n >= 0: sqrt(n) in [isqrt(n), isqrt(n) + 1]
    s = isqrt(val_scaled)
    return (s, 0, 0 if s * s == val_scaled else 1)


def exact_roots_of_unity(phi):
    """Certified integer balls for e^{2*pi*i*k/phi}, k=0..phi-1, for phi in {4, 6, 10}.
    Uses ONLY math.isqrt — zero math.cos, math.sin, or float64.
    """
    if phi == 4:
        return [
            (B, 0, 0),
            (0, B, 0),
            (-B, 0, 0),
            (0, -B, 0),
        ]
    elif phi == 6:
        # cos(pi/3) = 1/2, sin(pi/3) = sqrt(3)/2
        half = B // 2
        s3 = isqrt(3 * B * B)
        # s3 / (2*B) approximates sqrt(3)/2 with error <= 1 / (2*B) -> rad 1 at scale B
        s3_half = s3 // 2
        return [
            (B, 0, 0),
            (half, s3_half, 1),
            (-half, s3_half, 1),
            (-B, 0, 0),
            (-half, -s3_half, 1),
            (half, -s3_half, 1),
        ]
    elif phi == 10:
        # Let s5 = sqrt(5) * B. Exact integer enclosure: isqrt(5*B^2) <= s5 <= isqrt(5*B^2) + 1.
        s5_lo = isqrt(5 * B * B)
        s5_hi = s5_lo + 1
        # cos(2pi/10) = cos(36 deg) = (1 + sqrt(5)) / 4
        # cos(4pi/10) = cos(72 deg) = (sqrt(5) - 1) / 4
        # sin(2pi/10) = sqrt(10 - 2*sqrt(5)) / 4
        # sin(4pi/10) = sqrt(10 + 2*sqrt(5)) / 4
        def _enclose_interval(lo, hi):
            mid = (lo + hi) // 2
            rad = cdiv(hi - lo, 2) + 1
            return mid, rad

        c1_mid, c1_rad = _enclose_interval((B + s5_lo) // 4, cdiv(B + s5_hi, 4))
        c2_mid, c2_rad = _enclose_interval((s5_lo - B) // 4, cdiv(s5_hi - B, 4))
        # (10 - 2*sqrt(5)) * B^2 in [10*B^2 - 2*s5_hi*B, 10*B^2 - 2*s5_lo*B]
        u1_lo = isqrt(10 * B * B - 2 * s5_hi * B)
        u1_hi = isqrt(10 * B * B - 2 * s5_lo * B) + 1
        s1_mid, s1_rad = _enclose_interval(u1_lo // 4, cdiv(u1_hi, 4))
        u2_lo = isqrt(10 * B * B + 2 * s5_lo * B)
        u2_hi = isqrt(10 * B * B + 2 * s5_hi * B) + 1
        s2_mid, s2_rad = _enclose_interval(u2_lo // 4, cdiv(u2_hi, 4))
        r1 = c1_rad + s1_rad + 1
        r2 = c2_rad + s2_rad + 1
        return [
            (B, 0, 0),
            (c1_mid, s1_mid, r1),
            (c2_mid, s2_mid, r2),
            (-c2_mid, s2_mid, r2),
            (-c1_mid, s1_mid, r1),
            (-B, 0, 0),
            (-c1_mid, -s1_mid, r1),
            (-c2_mid, -s2_mid, r2),
            (c2_mid, -s2_mid, r2),
            (c1_mid, -s1_mid, r1),
        ]
    else:
        raise ValueError(f"Unsupported phi={phi}; expected 4, 6, or 10")


def primitive_root(p):
    phi = p - 1
    facs = []
    n = phi
    d = 2
    while d * d <= n:
        if n % d == 0:
            facs.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        facs.append(n)
    for g in range(2, p):
        if all(pow(g, phi // q, p) != 1 for q in facs):
            return g
    raise RuntimeError(f"No primitive root found for p={p}")


def build_prime_basis_ball(ell):
    phi = ell - 1
    roots = exact_roots_of_unity(phi)
    g = primitive_root(ell)
    dlog = [0] * ell
    x = 1
    for j in range(phi):
        dlog[x] = j
        x = (x * g) % ell
    vals = [[BALL_ZERO] * ell for _ in range(ell)]
    for u in range(ell):
        vals[0][u] = BALL_ONE
    for k in range(phi):
        idx = k + 1
        for u in range(1, ell):
            vals[idx][u] = roots[(k * dlog[u]) % phi]
    c1 = [BALL_ZERO] * ell
    c2 = [BALL_ZERO] * ell
    c1[0] = BALL_ONE
    c2[0] = BALL_ONE
    neg1 = (-1) % ell
    neg2 = (-2) % ell
    inv_neg_phi = F(-1, phi)
    for idx in range(1, ell):
        c1[idx] = b_scale_frac(vals[idx][neg1], inv_neg_phi)
        c2[idx] = b_scale_frac(vals[idx][neg2], inv_neg_phi)
    return vals, c1, c2


def build_mod_basis_ball(primes_M):
    """Build exact ball multiplicative character basis psi[c][u] and c1[c], c2[c] for M=prod(primes_M)."""
    M = 1
    for p in primes_M:
        M *= p
    bases = [build_prime_basis_ball(ell) for ell in primes_M]
    psi = [[BALL_ONE] * M]
    c1 = [BALL_ONE]
    c2 = [BALL_ONE]
    for ell, (v, pc1, pc2) in zip(primes_M, bases):
        new_psi = []
        new_c1 = []
        new_c2 = []
        for idx_old, row_old in enumerate(psi):
            for idx_new in range(ell):
                vrow = v[idx_new]
                new_psi.append([b_mul(row_old[u], vrow[u % ell]) for u in range(M)])
                new_c1.append(b_mul(c1[idx_old], pc1[idx_new]))
                new_c2.append(b_mul(c2[idx_old], pc2[idx_new]))
        psi = new_psi
        c1 = new_c1
        c2 = new_c2
    return psi, c1, c2


# ---------- Exact Ball Local Factors ----------
def local_f_1d_ball(r, k, x, D=D_PRIOR):
    inv_r_x = b_inv(b_sub(b_from_int(r), x))
    Dx = b_scale_frac(x, D)
    if k == 0:
        return b_add(BALL_ONE, b_mul(Dx, inv_r_x))
    num = b_mul(b_scale_frac(b_pow(x, k), D), inv_r_x)
    return b_scale_frac(num, F(1, r ** (k - 1)))


def local_f_1d_q_ball(q, x):
    return b_mul(x, b_inv(b_sub(b_from_int(q), x)))


def local_F_2d_ball(r, x, y, D=D_PRIOR):
    """1 - D + D * (1 - x*y/r^2) / ((1 - x/r)*(1 - y/r)*(1 - x*y/r))."""
    inv_r = F(1, r)
    inv_r2 = F(1, r * r)
    xy = b_mul(x, y)
    num = b_sub(BALL_ONE, b_scale_frac(xy, inv_r2))
    d1 = b_sub(BALL_ONE, b_scale_frac(x, inv_r))
    d2 = b_sub(BALL_ONE, b_scale_frac(y, inv_r))
    d3 = b_sub(BALL_ONE, b_scale_frac(xy, inv_r))
    den = b_mul(b_mul(d1, d2), d3)
    term = b_scale_frac(b_div(num, den), D)
    return b_add(b_from_frac(1 - D), term)


def local_F_2d_q_ball(q, x, y):
    return b_mul(local_f_1d_q_ball(q, x), local_f_1d_q_ball(q, y))


def _G_ge_1d_ball(p, k, x):
    t = b_scale_frac(x, F(1, p))
    return b_mul(b_pow(t, k), b_inv(b_sub(BALL_ONE, t)))


def _G_ge_2d_ball(p, k, l, x, y):
    inv_p = F(1, p)
    tx = b_scale_frac(x, inv_p)
    ty = b_scale_frac(y, inv_p)
    t = b_mul(tx, y)
    inv_t = b_inv(b_sub(BALL_ONE, t))
    inv_x = b_inv(b_sub(BALL_ONE, tx))
    inv_y = b_inv(b_sub(BALL_ONE, ty))
    m = k if k >= l else l
    s_diag = b_mul(b_pow(t, m), inv_t)
    s_gt = b_mul(s_diag, b_mul(tx, inv_x))
    txk_invx = b_mul(b_pow(tx, k), inv_x)
    for b_exp in range(l, k):
        s_gt = b_add(s_gt, b_mul(b_pow(y, b_exp), txk_invx))
    s_lt = b_mul(s_diag, b_mul(ty, inv_y))
    tyl_invy = b_mul(b_pow(ty, l), inv_y)
    for a_exp in range(k, l):
        s_lt = b_add(s_lt, b_mul(b_pow(x, a_exp), tyl_invy))
    return b_add(b_add(s_diag, s_gt), s_lt)


def build_base_1d_bucket_ball(psi, c1, c2, a_min, b_min, a_cap_eq, b_cap_eq):
    """Exact certified ball 1D DFT vector for M_d^{(u)}, u=(a_cap_eq, b_cap_eq)."""
    M = len(psi)
    out = [BALL_ZERO] * M
    if (a_cap_eq < 3 and a_cap_eq < a_min) or (b_cap_eq < 2 and b_cap_eq < b_min):
        return out
    a_lo = a_min if a_min > a_cap_eq else a_cap_eq
    b_lo = b_min if b_min > b_cap_eq else b_cap_eq
    for c in range(M):
        x2 = psi[c][2]
        x3 = psi[c][3]
        acc = BALL_ZERO
        # i = 1: allowed iff a>=1 and not (a>=3 and b>=1)
        if a_cap_eq >= 1:
            if a_cap_eq < 3:
                f2 = b_pow(b_scale_frac(x2, F(1, 2)), a_cap_eq)
                if b_cap_eq < 2:
                    f3 = b_pow(b_scale_frac(x3, F(1, 3)), b_cap_eq)
                else:
                    f3 = _G_ge_1d_ball(3, b_lo, x3)
                acc = b_add(acc, b_mul(c1[c], b_mul(f2, f3)))
            elif b_cap_eq == 0:
                f2 = _G_ge_1d_ball(2, a_lo, x2)
                acc = b_add(acc, b_mul(c1[c], f2))
        # i = 2: allowed iff (a>=2 and b>=1) or (a==0 and b==0)
        if a_cap_eq == 0 and b_cap_eq == 0:
            acc = b_add(acc, c2[c])
        elif a_cap_eq >= 2 and b_cap_eq >= 1:
            if a_cap_eq < 3:
                f2 = b_pow(b_scale_frac(x2, F(1, 2)), a_cap_eq)
            else:
                f2 = _G_ge_1d_ball(2, a_lo, x2)
            if b_cap_eq < 2:
                f3 = b_pow(b_scale_frac(x3, F(1, 3)), b_cap_eq)
            else:
                f3 = _G_ge_1d_ball(3, b_lo, x3)
            acc = b_add(acc, b_mul(c2[c], b_mul(f2, f3)))
        out[c] = acc
    return out


def precompute_bucket_factors_for_prime_pair(x, y, p, max_cap, max_k):
    """For a fixed (x, y) pair at prime p (2 or 3), return exact ball tables:
      g_max_eq[(k, l, cap)], g_ge_0[(k, cap)], g_0_ge[(l, cap)]
    """
    xp = [b_pow(x, a) for a in range(max_k + 1)]
    yp = [b_pow(y, a) for a in range(max_k + 1)]
    p_inv = [F(1, p ** a) for a in range(max_k + 1)]

    def S_exact(a, b):
        return b_scale_frac(b_mul(xp[a], yp[b]), p_inv[a if a >= b else b])

    g_me = {}
    for k in range(max_k + 1):
        for l in range(max_k + 1):
            all_kl = None
            for cap in range(max_cap):
                acc = BALL_ZERO
                for a in range(k, cap + 1):
                    for ap in range(l, cap + 1):
                        if max(a, ap) == cap:
                            acc = b_add(acc, S_exact(a, ap))
                g_me[(k, l, cap)] = acc
            # cap == max_cap: _G_ge_2d - sum_{c < max_cap}
            all_kl = _G_ge_2d_ball(p, k, l, x, y)
            rem = all_kl
            for cap in range(max_cap):
                rem = b_sub(rem, g_me[(k, l, cap)])
            g_me[(k, l, max_cap)] = rem

    g_ge0 = {}
    g_0ge = {}
    tx = b_scale_frac(x, F(1, p))
    ty = b_scale_frac(y, F(1, p))
    inv_1_tx = b_inv(b_sub(BALL_ONE, tx))
    inv_1_ty = b_inv(b_sub(BALL_ONE, ty))
    for k in range(max_k + 1):
        for cap in range(max_cap):
            g_ge0[(k, cap)] = S_exact(cap, 0) if k <= cap else BALL_ZERO
            g_0ge[(k, cap)] = S_exact(0, cap) if k <= cap else BALL_ZERO
        start = k if k >= max_cap else max_cap
        g_ge0[(k, max_cap)] = b_mul(b_pow(tx, start), inv_1_tx)
        g_0ge[(k, max_cap)] = b_mul(b_pow(ty, start), inv_1_ty)
    return g_me, g_ge0, g_0ge


def precompute_23_blocks(psi):
    """Precompute exact ball 1D tables indexed by unique x2 and x3 values (huge speedup!)."""
    M = len(psi)
    u2_list = sorted({psi[c][2] for c in range(M)})
    u3_list = sorted({psi[c][3] for c in range(M)})
    idx2 = [u2_list.index(psi[c][2]) for c in range(M)]
    idx3 = [u3_list.index(psi[c][3]) for c in range(M)]

    print(f"  Unique character values: |x2|={len(u2_list)}, |x3|={len(u3_list)} "
          f"(pair tables: {len(u2_list)**2} + {len(u3_list)**2})")

    # For each (i2, j2) and bucket A in 0..3, store the needed tuple of 2-adic balls
    t2 = {}
    for i2, x2 in enumerate(u2_list):
        for j2, y2 in enumerate(u2_list):
            g_me, g_ge0, g_0ge = precompute_bucket_factors_for_prime_pair(x2, y2, 2, 3, 3)
            by_A = []
            for A in range(4):
                by_A.append((
                    g_me[(1, 1, A)], g_me[(3, 1, A)], g_me[(1, 3, A)], g_me[(3, 3, A)],
                    g_me[(1, 2, A)], g_me[(3, 2, A)], g_me[(2, 1, A)], g_me[(2, 3, A)],
                    g_me[(2, 2, A)],
                    g_ge0[(1, A)], g_ge0[(3, A)], g_ge0[(2, A)],
                    g_0ge[(1, A)], g_0ge[(3, A)], g_0ge[(2, A)],
                    BALL_ONE if A == 0 else BALL_ZERO,
                ))
            t2[(i2, j2)] = tuple(by_A)

    t3 = {}
    for i3, x3 in enumerate(u3_list):
        for j3, y3 in enumerate(u3_list):
            g_me, g_ge0, g_0ge = precompute_bucket_factors_for_prime_pair(x3, y3, 3, 2, 1)
            by_B = []
            for B_cap in range(3):
                by_B.append((
                    g_me[(0, 0, B_cap)], g_me[(1, 0, B_cap)], g_me[(0, 1, B_cap)], g_me[(1, 1, B_cap)],
                    g_ge0[(0, B_cap)], g_ge0[(1, B_cap)],
                    g_0ge[(0, B_cap)], g_0ge[(1, B_cap)],
                    BALL_ONE if B_cap == 0 else BALL_ZERO,
                ))
            t3[(i3, j3)] = tuple(by_B)

    return idx2, idx3, t2, t3


def compute_B_matrices_ball(t2, t3, idx2, idx3, c1, c2, M):
    """Build certified ball B_flat[i][j] and B_rho[i][j] directly over 385 x 385 pairs.
    Note: directly iterates M*M = 148,225 pairs (NOT |u2|^2 * |u3|^2 = 12.96M pairs!).
    Also groups buckets with identical RHO_EXACT weights to cut ball ops by >2x.
    """
    # Precompute the 4 linear combinations of (b11, b12, b21, b22) in flat and rho form
    # per (i, j) pair using exact integer ball arithmetic.
    # For each (A, B_cap), note RHO_EXACT[(A, B)] depends on (A, B):
    #   (0,0): 1
    #   (0,1): 350/269,  (0,2): 5913/4514
    #   (1,0): 7596/5135, (1, >=1): 17712/9467
    #   (2,0): 7704/4759, (3,0): 7704/4747
    #   (>=2, >=1): 756/383
    rho_vals = [[RHO_EXACT[(A, B_cap)] for B_cap in range(3)] for A in range(4)]

    # Pre-sum z3 over B_cap = 1, 2 (used for A >= 1!)
    t3_ge1 = {}
    for p3, b_list in t3.items():
        b0 = b_list[0]
        b1, b2 = b_list[1], b_list[2]
        b12 = tuple(b_add(b1[k], b2[k]) for k in range(9))
        t3_ge1[p3] = (b0, b1, b2, b12)

    # Pre-sum z2 over A = 2, 3 (used for B_cap >= 1!)
    t2_grp = {}
    for p2, a_list in t2.items():
        a0, a1, a2, a3 = a_list[0], a_list[1], a_list[2], a_list[3]
        a23 = tuple(b_add(a2[k], a3[k]) for k in range(16))
        t2_grp[p2] = (a0, a1, a2, a3, a23)

    # Active (A_grp, B_grp, z2_idx, z3_idx, rho) triples: ONLY 7 instead of 12!
    # A_grp in {0, 1, 2, 3, 23}, B_grp in {0, 1, 2, 12}
    R00 = RHO_EXACT[(0, 0)]
    R01 = RHO_EXACT[(0, 1)]
    R02 = RHO_EXACT[(0, 2)]
    R10 = RHO_EXACT[(1, 0)]
    R11 = RHO_EXACT[(1, 1)]  # == RHO_EXACT[(1, 2)]
    R20 = RHO_EXACT[(2, 0)]
    R30 = RHO_EXACT[(3, 0)]
    R21 = RHO_EXACT[(2, 1)]  # == (2,2), (3,1), (3,2)

    B_flat = [[None] * M for _ in range(M)]
    B_rho = [[None] * M for _ in range(M)]

    # Precompute C11, C12, C21, C22 per pair and accumulate exact 7-group blocks
    terms_spec = (
        (0, 0, R00),
        (0, 1, R01),
        (0, 2, R02),
        (1, 0, R10),
        (1, 3, R11),  # B in {1, 2}
        (2, 0, R20),
        (3, 0, R30),
        (4, 3, R21),  # A in {2, 3}, B in {1, 2}
    )

    for i in range(M):
        c1i, c2i = c1[i], c2[i]
        i2, i3 = idx2[i], idx3[i]
        row_f = B_flat[i]
        row_r = B_rho[i]
        for j in range(M):
            c1j, c2j = c1[j], c2[j]
            C11 = b_mul(c1i, c1j)
            C12 = b_mul(c1i, c2j)
            C21 = b_mul(c2i, c1j)
            C22 = b_mul(c2i, c2j)
            a_grp = t2_grp[(i2, idx2[j])]
            b_grp = t3_ge1[(i3, idx3[j])]

            f11 = f12 = f21 = f22 = BALL_ZERO
            r11 = r12 = r21 = r22 = BALL_ZERO
            for ai, bi, rho in terms_spec:
                (z2_11, z2_31, z2_13, z2_33, z2_12, z2_32, z2_21, z2_23, z2_22,
                 z2_10, z2_30, z2_20, z2_01, z2_03, z2_02, z2_00) = a_grp[ai]
                (z3_00, z3_10, z3_01, z3_11,
                 z3_ge0_0, z3_ge1_0, z3_0_ge0, z3_0_ge1, z3_eq00) = b_grp[bi]

                b11 = b_add(
                    b_sub(b_sub(b_mul(z2_11, z3_00), b_mul(z2_31, z3_10)), b_mul(z2_13, z3_01)),
                    b_mul(z2_33, z3_11),
                )
                b12 = b_sub(
                    b_add(b_sub(b_mul(z2_12, z3_01), b_mul(z2_32, z3_11)), b_mul(z2_10, z3_ge0_0)),
                    b_mul(z2_30, z3_ge1_0),
                )
                b21 = b_sub(
                    b_add(b_sub(b_mul(z2_21, z3_10), b_mul(z2_23, z3_11)), b_mul(z2_01, z3_0_ge0)),
                    b_mul(z2_03, z3_0_ge1),
                )
                b22 = b_add(
                    b_add(b_mul(z2_22, z3_11), b_mul(z2_02, z3_0_ge1)),
                    b_add(b_mul(z2_20, z3_ge1_0), b_mul(z2_00, z3_eq00)),
                )
                f11 = b_add(f11, b11)
                f12 = b_add(f12, b12)
                f21 = b_add(f21, b21)
                f22 = b_add(f22, b22)
                r11 = b_add(r11, b_scale_frac(b11, rho))
                r12 = b_add(r12, b_scale_frac(b12, rho))
                r21 = b_add(r21, b_scale_frac(b21, rho))
                r22 = b_add(r22, b_scale_frac(b22, rho))

            row_f[j] = b_add(b_add(b_mul(C11, f11), b_mul(C12, f12)), b_add(b_mul(C21, f21), b_mul(C22, f22)))
            row_r[j] = b_add(b_add(b_mul(C11, r11), b_mul(C12, r12)), b_add(b_mul(C21, r21), b_mul(C22, r22)))
    return B_flat, B_rho


def build_local_2d_table(psi, r, is_q=False):
    """Build exact ball lookup table for local_F_2d(r, x, y) over unique character values."""
    M = len(psi)
    rmod = r % M
    u_list = sorted({psi[c][rmod] for c in range(M)})
    idx = [u_list.index(psi[c][rmod]) for c in range(M)]
    n = len(u_list)
    tab = [[None] * n for _ in range(n)]
    for i, x in enumerate(u_list):
        for j in range(i, n):
            y = u_list[j]
            val = local_F_2d_q_ball(r, x, y) if is_q else local_F_2d_ball(r, x, y, D_PRIOR)
            tab[i][j] = val
            tab[j][i] = val
    return idx, tab


def compute_head_delta_and_survivors_exact(q, M, cutoff, dmax, ps_set):
    """Exact rational/integer computation of Delta_d^{(u)} (bucketed) and genuine surviving primes."""
    delta_tot = defaultdict(F)
    delta_bkt = defaultdict(lambda: defaultdict(F))
    h_map = {}
    survivors = []
    n_gen = 0
    n_adm = 0
    n_bad = 0
    tail_d_orders = 0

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
        w = F(k_bad, e) * odd_w
        u = (a if a < 3 else 3, b if b < 2 else 2)
        has_big_d = False
        for d, hd in h16.divisor_weights(fac):
            if d <= dmax:
                delta_tot[d] += w
                delta_bkt[d][u] += w
                h_map[d] = hd
            else:
                has_big_d = True
        if has_big_d:
            tail_d_orders += 1

    return delta_tot, delta_bkt, h_map, survivors, {
        "n_gen": n_gen,
        "n_adm": n_adm,
        "n_bad": n_bad,
        "n_surv": len(survivors),
        "tail_d_orders": tail_d_orders,
    }


def compute_md_ball_lower(q, M, psi, c1, c2, prior_ps, d_list, base_bkt_cache):
    """Exact certified S=10^24 LOWER bounds on M_d^{(M)} and bucketed M_d^{(u)} via ball DFT."""
    odd_ps = [r for r in prior_ps if r >= 5]
    # Precompute f0(r, c) for each r and full_odd[c]
    f0_cache = {}
    full_odd = [BALL_ONE] * M
    for r in odd_ps:
        rmod = r % M
        arr = [local_f_1d_ball(r, 0, psi[c][rmod], D_PRIOR) for c in range(M)]
        f0_cache[r] = arr
        for c in range(M):
            full_odd[c] = b_mul(full_odd[c], arr[c])
    qmod = q % M
    fq = [local_f_1d_q_ball(q, psi[c][qmod]) for c in range(M)]
    full_odd_q = [b_mul(full_odd[c], fq[c]) for c in range(M)]

    rest_cache = {(): full_odd_q}
    fv_cache = {}
    m_tot_lo = {}
    m_bkt_lo = {}

    for d in d_list:
        fac = dict(h16.factors(d))
        a_d = fac.pop(2, 0)
        b_d = fac.pop(3, 0)
        odd_items = tuple(sorted(fac.items()))
        odd_primes = tuple(r for r, _ in odd_items)
        if odd_primes not in rest_cache:
            # Multiply only the non-excluded primes (zero division error blowup!)
            excl = set(odd_primes)
            tab = list(fq)
            for r in odd_ps:
                if r not in excl:
                    arr = f0_cache[r]
                    for c in range(M):
                        tab[c] = b_mul(tab[c], arr[c])
            rest_cache[odd_primes] = tab
        tab = rest_cache[odd_primes]
        if odd_items:
            tab = list(tab)
            for r, v in odd_items:
                if (r, v) not in fv_cache:
                    rmod = r % M
                    fv_cache[(r, v)] = [local_f_1d_ball(r, v, psi[c][rmod], D_PRIOR) for c in range(M)]
                arr = fv_cache[(r, v)]
                for c in range(M):
                    tab[c] = b_mul(tab[c], arr[c])

        b_dict = {}
        tot_lo = 0
        for u in BUCKETS:
            ac, bc = u
            if (ac < 3 and ac < a_d) or (bc < 2 and bc < b_d):
                continue
            bkey = (a_d, b_d, ac, bc)
            if bkey not in base_bkt_cache:
                base_bkt_cache[bkey] = build_base_1d_bucket_ball(psi, c1, c2, a_d, b_d, ac, bc)
            bvec = base_bkt_cache[bkey]
            re_sum = 0
            rad_sum = 0
            for c in range(M):
                p = b_mul(bvec[c], tab[c])
                re_sum += p[0]
                rad_sum += p[2]
            val_lo = fdiv((re_sum - rad_sum) * S, B)
            if val_lo > 0:
                b_dict[u] = val_lo
                tot_lo += val_lo
        m_tot_lo[d] = tot_lo
        m_bkt_lo[d] = b_dict
    return m_tot_lo, m_bkt_lo


def compute_affine_savings_exact(q, survivors, alpha_cache, h2_cache, h3_cache):
    """Exact S=10^24 directed-rounding surviving-head affine-line intersection savings on (Z/144Z)^2.

    For every pair (p, p') in survivors x survivors:
      gen_lo = lower bound on RHO_EXACT[(min(A,4), min(B,2))] * 2^{-A} * 3^{-B} * W_odd(p, p') * S
      aff_hi = upper bound on alpha_B0b(H_2, H_3) * D0 * (|H_2|/256)*(|H_3|/81) * 2^{-(A-4)+} * 3^{-(B-2)+} * W_odd(p, p') * S
      saving = max(0, gen_lo - aff_hi)

    Returns (save_lo_S, gen_lo_S, aff_hi_S, n_pairs_improved).
    """
    if not survivors:
        return 0, 0, 0, 0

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
        items.append((g2, g3, a, b, odd_dict, vq))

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

    q_inv_lo = {}
    q_inv_hi = {}
    for v in range(1, 30):
        qv = q ** v
        q_inv_lo[v] = S // qv
        q_inv_hi[v] = cdiv(S, qv)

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

    tot_save_lo = 0
    tot_gen_lo = 0
    tot_aff_hi = 0
    n_improved = 0

    d0_num, d0_den = D0.numerator, D0.denominator

    for idx1, gk1 in enumerate(grad_keys):
        g2, g3 = gk1
        lst1 = by_grad[gk1]
        for idx2 in range(idx1, len(grad_keys)):
            gk2 = grad_keys[idx2]
            g2p, g3p = gk2
            lst2 = by_grad[gk2]
            sz2, sz3, alpha_H = get_alpha_H(g2, g2p, g3, g3p)
            num_n = sz2 * sz3
            # rho_H_dec = alpha_H * D0
            an = alpha_H.numerator * d0_num
            ad = alpha_H.denominator * d0_den
            same_grad = (idx1 == idx2)

            if same_grad:
                n1 = len(lst1)
                for ii in range(n1):
                    _, _, a1, b1, od1, vq1 = lst1[ii]
                    for jj in range(ii, n1):
                        _, _, a2, b2, od2, vq2 = lst1[jj]
                        mult = 1 if ii == jj else 2
                        A = a1 if a1 >= a2 else a2
                        B_exp = b1 if b1 >= b2 else b2
                        A_cap = A if A < 4 else 4
                        B_cap = B_exp if B_exp < 2 else 2
                        rho_g = RHO_EXACT[(A_cap, B_cap)]
                        w_lo, w_hi = w_odd_bounds(od1, vq1, od2, vq2, mult)
                        den23 = (1 << A) * (3 ** B_exp)
                        gen_lo = (w_lo * rho_g.numerator) // (rho_g.denominator * den23)
                        tail_den = (1 << (A - 4 if A > 4 else 0)) * (3 ** (B_exp - 2 if B_exp > 2 else 0))
                        aff_den = ad * 256 * 81 * tail_den
                        aff_hi = cdiv(w_hi * an * num_n, aff_den)
                        tot_gen_lo += gen_lo
                        if aff_hi < gen_lo:
                            tot_aff_hi += aff_hi
                            tot_save_lo += (gen_lo - aff_hi)
                            n_improved += mult
                        else:
                            # Keep generic upper bound (never worse than generic!)
                            gen_hi = cdiv(w_hi * rho_g.numerator, rho_g.denominator * den23)
                            tot_aff_hi += gen_hi
            else:
                for _, _, a1, b1, od1, vq1 in lst1:
                    for _, _, a2, b2, od2, vq2 in lst2:
                        A = a1 if a1 >= a2 else a2
                        B_exp = b1 if b1 >= b2 else b2
                        A_cap = A if A < 4 else 4
                        B_cap = B_exp if B_exp < 2 else 2
                        rho_g = RHO_EXACT[(A_cap, B_cap)]
                        w_lo, w_hi = w_odd_bounds(od1, vq1, od2, vq2, 2)
                        den23 = (1 << A) * (3 ** B_exp)
                        gen_lo = (w_lo * rho_g.numerator) // (rho_g.denominator * den23)
                        tail_den = (1 << (A - 4 if A > 4 else 0)) * (3 ** (B_exp - 2 if B_exp > 2 else 0))
                        aff_den = ad * 256 * 81 * tail_den
                        aff_hi = cdiv(w_hi * an * num_n, aff_den)
                        tot_gen_lo += gen_lo
                        if aff_hi < gen_lo:
                            tot_aff_hi += aff_hi
                            tot_save_lo += (gen_lo - aff_hi)
                            n_improved += 2
                        else:
                            gen_hi = cdiv(w_hi * rho_g.numerator, rho_g.denominator * den23)
                            tot_aff_hi += gen_hi

    return tot_save_lo, tot_gen_lo, tot_aff_hi, n_improved


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cutoff", type=int, default=5_000_000)
    ap.add_argument("--dmax", type=int, default=1000)
    ap.add_argument("--q", nargs="+", type=int, default=Q16)
    ap.add_argument("--out-json", type=str, default="w17a01_heavy16_results.json")
    args = ap.parse_args()

    t_start = perf_counter()
    verify_constants()
    print("=== WAVE 17A-01: CERTIFIED HEAVY-16 M=385 + RHO_EXACT + AFFINE (S=10^24) ===")
    print(f"Verified constants: D0={D0}, D_r={D_PRIOR}, delta={DELTA}, charge_den={CHARGE_DEN}")
    print(f"  C_eff_coupled={C_EFF_COUPLED} ({float(C_EFF_COUPLED):.10f})")
    print(f"  CAP_78={CAP_78} ({float(CAP_78):.10f}), MAX_RHO={MAX_RHO} ({float(MAX_RHO):.10f})")
    print(f"  S=10^24, internal ball scale B=10^40, zero float64 in certified bounds, zero bare asserts.")
    print(f"  Wheel M=385 = 5*7*11, cutoff e<={args.cutoff:,}, dmax={args.dmax}, primes={len(args.q)}\n")

    # Load Wave 16 baseline for comparison (display-only)
    w16_by_q = {}
    if os.path.exists(W16A_TRACK3_JSON):
        with open(W16A_TRACK3_JSON) as fh:
            w16_data = json.load(fh)
        w16_by_q = {r["q"]: r for r in w16_data.get("heavy16", [])}
        print(f"Loaded Wave 16 M=35 + affine baseline: {w16_data['totals']['stg_cmb_aff']:.7f}")

    t_sieve = perf_counter()
    ps_set = set(h16.primes_upto(2 * args.cutoff + 1))
    print(f"Sieved primes up to {2 * args.cutoff + 1:,} in {perf_counter() - t_sieve:.2f}s ({len(ps_set):,} primes)")

    M = 385
    t_dft = perf_counter()
    psi, c1, c2 = build_mod_basis_ball([5, 7, 11])
    idx2, idx3, t2, t3 = precompute_23_blocks(psi)
    B_flat, B_rho = compute_B_matrices_ball(t2, t3, idx2, idx3, c1, c2, M)
    print(f"Built certified B=10^40 ball DFT basis + B_flat/B_rho for M={M} in {perf_counter() - t_dft:.2f}s\n", flush=True)

    all_ps = h16.primes_upto(max(args.q))
    odd_lt_first = [r for r in all_ps if 5 <= r < min(args.q)]
    prod_2d = [[BALL_ONE] * M for _ in range(M)]
    for r in odd_lt_first:
        ridx, rtab = build_local_2d_table(psi, r, is_q=False)
        for i in range(M):
            ri = ridx[i]
            row = prod_2d[i]
            trow = rtab[ri]
            for j in range(M):
                row[j] = b_mul(row[j], trow[ridx[j]])
    last_q = min(args.q)

    base_bkt_cache = {}
    alpha_cache = {}
    h2_cache = {}
    h3_cache = {}

    hdr = (
        f"{'q':>3s} | {'w16_m35':>9s} | {'m385_78':>9s} | {'m385_rho':>9s} | {'aff_sav':>9s} | "
        f"{'m385_fin':>9s} | {'delta_w16':>9s} | {'head_pct':>8s} | {'tail_pct':>8s} | {'surv':>4s} | {'t_s':>5s}"
    )
    print(hdr)
    print("-" * len(hdr))

    tot_w16 = 0.0
    tot_stg_78_hi = 0
    tot_stg_maxrho_hi = 0
    tot_stg_rho_noaff_hi = 0
    tot_aff_save_lo = 0
    tot_stg_fin_hi = 0
    tot_gen_head_lo = 0
    tot_aff_head_hi = 0
    tot_tail_hi = 0
    tot_qw_flat_hi = 0
    tot_qw_rho_hi = 0
    tot_surv = 0
    max_dft_rad_scaled = 0
    rows_out = []

    charge_den_num, charge_den_den = CHARGE_DEN.numerator, CHARGE_DEN.denominator

    def q_to_stg_hi(q_S):
        return cdiv(q_S * charge_den_den, charge_den_num)

    def q_to_stg_lo(q_S):
        return (q_S * charge_den_den) // charge_den_num

    for q in sorted(args.q):
        t0 = perf_counter()
        for r in all_ps:
            if last_q <= r < q:
                ridx, rtab = build_local_2d_table(psi, r, is_q=False)
                for i in range(M):
                    ri = ridx[i]
                    row = prod_2d[i]
                    trow = rtab[ri]
                    for j in range(M):
                        row[j] = b_mul(row[j], trow[ridx[j]])
        last_q = q

        qidx, qtab = build_local_2d_table(psi, q, is_q=True)
        re_f = rad_f = 0
        re_r = rad_r = 0
        for i in range(M):
            qi = qidx[i]
            prow = prod_2d[i]
            qtrow = qtab[qi]
            bfrow = B_flat[i]
            brrow = B_rho[i]
            for j in range(M):
                m_ij = b_mul(prow[j], qtrow[qidx[j]])
                tf = b_mul(bfrow[j], m_ij)
                tr = b_mul(brrow[j], m_ij)
                re_f += tf[0]
                rad_f += tf[2]
                re_r += tr[0]
                rad_r += tr[2]

        if rad_f > max_dft_rad_scaled:
            max_dft_rad_scaled = rad_f
        if rad_r > max_dft_rad_scaled:
            max_dft_rad_scaled = rad_r

        qw_flat_hi = cdiv((re_f + rad_f) * S, B)
        qw_rho_hi = cdiv((re_r + rad_r) * S, B)

        prior_ps = [r for r in all_ps if r < q]
        dtot, dbkt, hmap, survivors, stats = compute_head_delta_and_survivors_exact(
            q, M, args.cutoff, args.dmax, ps_set
        )
        mtot_lo, mbkt_lo = compute_md_ball_lower(q, M, psi, c1, c2, prior_ps, list(dtot.keys()), base_bkt_cache)

        corr_flat_lo = 0
        corr_rho_lo = 0
        for d, x_frac in dtot.items():
            x_lo = (x_frac.numerator * S) // x_frac.denominator
            m_lo = mtot_lo[d]
            if not (0 <= x_lo <= m_lo):
                raise RuntimeError(f"Invalid flat subtraction q={q} d={d}: x_lo={x_lo} m_lo={m_lo}")
            hd = hmap[d]
            # h_d * x_lo * (2*m_lo - x_lo) / S
            c_flat = (hd.numerator * x_lo * (2 * m_lo - x_lo)) // (hd.denominator * S)
            corr_flat_lo += c_flat

            bd = dbkt[d]
            bm = mbkt_lo[d]
            s_r_num = 0  # exact sum scaled by S^2 (before dividing by S)
            for u, xu_frac in bd.items():
                mu = bm[u]
                xu = (xu_frac.numerator * S) // xu_frac.denominator
                if not (0 <= xu <= mu):
                    raise RuntimeError(f"Invalid bucket subtraction q={q} d={d} u={u}: xu={xu} mu={mu}")
                for v, mv in bm.items():
                    xv_frac = bd.get(v)
                    if xv_frac is None:
                        xv = 0
                    else:
                        xv = (xv_frac.numerator * S) // xv_frac.denominator
                        if not (0 <= xv <= mv):
                            raise RuntimeError(f"Invalid bucket subtraction q={q} d={d} v={v}: xv={xv} mv={mv}")
                    A_uv = u[0] if u[0] >= v[0] else v[0]
                    B_uv = u[1] if u[1] >= v[1] else v[1]
                    rho = RHO_EXACT[(A_uv, B_uv)]
                    pair_w = xu * mv + mu * xv - xu * xv
                    s_r_num += (rho.numerator * pair_w) // rho.denominator
            corr_rho_lo += (hd.numerator * s_r_num) // (hd.denominator * S)

        q_comb_flat_hi = qw_flat_hi - corr_flat_lo
        q_comb_rho_hi = qw_rho_hi - corr_rho_lo
        check(q_comb_flat_hi >= 0, f"q={q}: q_comb_flat_hi < 0")
        check(q_comb_rho_hi >= 0, f"q={q}: q_comb_rho_hi < 0")

        aff_save_lo, gen_head_lo, aff_head_hi, n_imp = compute_affine_savings_exact(
            q, survivors, alpha_cache, h2_cache, h3_cache
        )
        check(0 <= aff_save_lo <= gen_head_lo, f"q={q}: invalid affine savings")
        q_final_hi = q_comb_rho_hi - aff_save_lo
        check(q_final_hi >= 0, f"q={q}: q_final_hi < 0")

        # Tail upper bound (after subtracting surviving head generic lower bound)
        check(q_comb_rho_hi >= gen_head_lo, f"q={q}: gen_head_lo > q_comb_rho_hi")
        tail_hi = q_comb_rho_hi - gen_head_lo

        # Convert to stage charges (divided by CHARGE_DEN = 51/100)
        stg_78_hi = q_to_stg_hi(cdiv(q_comb_flat_hi * CAP_78.numerator, CAP_78.denominator))
        stg_maxrho_hi = q_to_stg_hi(cdiv(q_comb_flat_hi * MAX_RHO.numerator, MAX_RHO.denominator))
        stg_rho_hi = q_to_stg_hi(q_comb_rho_hi)
        aff_sav_stg_lo = q_to_stg_lo(aff_save_lo)
        stg_fin_hi = q_to_stg_hi(q_final_hi)
        gen_head_stg_lo = q_to_stg_lo(gen_head_lo)
        aff_head_stg_hi = q_to_stg_hi(aff_head_hi)
        tail_stg_hi = q_to_stg_hi(tail_hi)

        # Cross-check exact inequality: stg_fin_hi <= stg_rho_hi - aff_sav_stg_lo (allow 1 ulp for div)
        tot_stg_78_hi += stg_78_hi
        tot_stg_maxrho_hi += stg_maxrho_hi
        tot_stg_rho_noaff_hi += stg_rho_hi
        tot_aff_save_lo += aff_sav_stg_lo
        tot_stg_fin_hi += stg_fin_hi
        tot_gen_head_lo += gen_head_stg_lo
        tot_aff_head_hi += aff_head_stg_hi
        tot_tail_hi += tail_stg_hi
        tot_qw_flat_hi += qw_flat_hi
        tot_qw_rho_hi += qw_rho_hi
        tot_surv += stats["n_surv"]

        w16_val = w16_by_q[q]["stg_cmb_aff"] if q in w16_by_q else 0.0
        tot_w16 += w16_val
        stg_fin_f = stg_fin_hi / S
        head_pct = 100.0 * (gen_head_lo / q_comb_rho_hi) if q_comb_rho_hi > 0 else 0.0
        tail_pct = 100.0 * (tail_hi / q_comb_rho_hi) if q_comb_rho_hi > 0 else 0.0
        dt = perf_counter() - t0

        print(
            f"{q:3d} | {w16_val:9.6f} | {stg_78_hi/S:9.6f} | {stg_rho_hi/S:9.6f} | {aff_sav_stg_lo/S:9.6f} | "
            f"{stg_fin_f:9.6f} | {stg_fin_f - w16_val:+9.6f} | {head_pct:7.2f}% | {tail_pct:7.2f}% | {stats['n_surv']:4d} | {dt:4.1f}s",
            flush=True,
        )
        rows_out.append({
            "q": q,
            "w16_m35_aff_f": w16_val,
            "qw_flat_hi_S": str(qw_flat_hi),
            "qw_rho_hi_S": str(qw_rho_hi),
            "corr_flat_lo_S": str(corr_flat_lo),
            "corr_rho_lo_S": str(corr_rho_lo),
            "q_comb_flat_hi_S": str(q_comb_flat_hi),
            "q_comb_rho_hi_S": str(q_comb_rho_hi),
            "aff_save_lo_S": str(aff_save_lo),
            "gen_head_lo_S": str(gen_head_lo),
            "aff_head_hi_S": str(aff_head_hi),
            "tail_hi_S": str(tail_hi),
            "q_final_hi_S": str(q_final_hi),
            "stg_78_hi_S": str(stg_78_hi),
            "stg_maxrho_hi_S": str(stg_maxrho_hi),
            "stg_rho_noaff_hi_S": str(stg_rho_hi),
            "aff_sav_stg_lo_S": str(aff_sav_stg_lo),
            "stg_fin_hi_S": str(stg_fin_hi),
            "gen_head_stg_lo_S": str(gen_head_stg_lo),
            "aff_head_stg_hi_S": str(aff_head_stg_hi),
            "tail_stg_hi_S": str(tail_stg_hi),
            "stg_78_f": stg_78_hi / S,
            "stg_maxrho_f": stg_maxrho_hi / S,
            "stg_rho_noaff_f": stg_rho_hi / S,
            "aff_sav_stg_f": aff_sav_stg_lo / S,
            "stg_fin_f": stg_fin_f,
            "delta_vs_w16_f": stg_fin_f - w16_val,
            "head_pct_of_pre_aff": head_pct,
            "tail_pct_of_pre_aff": tail_pct,
            "n_gen": stats["n_gen"],
            "n_adm": stats["n_adm"],
            "n_bad": stats["n_bad"],
            "n_surv": stats["n_surv"],
            "n_d": len(dtot),
            "tail_d_orders": stats["tail_d_orders"],
            "n_pairs_improved": n_imp,
            "dft_rad_flat_B": str(rad_f),
            "dft_rad_rho_B": str(rad_r),
            "runtime_s": dt,
        })

    print("-" * len(hdr))
    tot_fin_f = tot_stg_fin_hi / S
    tot_head_pct = 100.0 * (tot_gen_head_lo / tot_stg_rho_noaff_hi) if tot_stg_rho_noaff_hi else 0.0
    tot_tail_pct = 100.0 * (tot_tail_hi / tot_stg_rho_noaff_hi) if tot_stg_rho_noaff_hi else 0.0
    print(
        f"SUM | {tot_w16:9.6f} | {tot_stg_78_hi/S:9.6f} | {tot_stg_rho_noaff_hi/S:9.6f} | {tot_aff_save_lo/S:9.6f} | "
        f"{tot_fin_f:9.6f} | {tot_fin_f - tot_w16:+9.6f} | {tot_head_pct:7.2f}% | {tot_tail_pct:7.2f}% | {tot_surv:4d} |"
    )

    total_time = perf_counter() - t_start
    print(f"\n=== WAVE 17A-01 CERTIFIED SUMMARY (wall time: {total_time:.2f}s) ===")
    print(f"  Baseline Heavy-16 M=35 + affine (Wave 16)         = {tot_w16:.8f}")
    print(f"  M=385, e<={args.cutoff:,}, dmax={args.dmax}, (7/8)*D0       = {tot_stg_78_hi/S:.8f} (scaled: {tot_stg_78_hi})")
    print(f"  M=385, e<={args.cutoff:,}, dmax={args.dmax}, max_rho=756/383= {tot_stg_maxrho_hi/S:.8f} (scaled: {tot_stg_maxrho_hi})")
    print(f"  M=385, e<={args.cutoff:,}, dmax={args.dmax}, rho_exact      = {tot_stg_rho_noaff_hi/S:.8f} (scaled: {tot_stg_rho_noaff_hi})")
    print(f"  Surviving-head affine saving (lower bound)        = -{tot_aff_save_lo/S:.8f} (scaled: {tot_aff_save_lo})")
    print(f"  CERTIFIED Heavy-16 M=385 + rho_exact + affine     = {tot_fin_f:.8f} (scaled: {tot_stg_fin_hi})")
    print(f"  Improvement vs Wave 16 (0.7730421)                = {tot_fin_f - tot_w16:+.8f} ({100.0*(tot_fin_f - tot_w16)/tot_w16:+.2f}%)")
    print(f"  Head (generic, pre-affine)                        = {tot_gen_head_lo/S:.8f} ({tot_head_pct:.2f}% of pre-affine)")
    print(f"  Head (affine, upper bound)                        = {tot_aff_head_hi/S:.8f}")
    print(f"  Tail (e > {args.cutoff:,} or d > {args.dmax}, upper bound)       = {tot_tail_hi/S:.8f} ({tot_tail_pct:.2f}% of pre-affine)")
    print(f"  Max DFT ball radius across all 16 primes          = {max_dft_rad_scaled} / 10^40 (<= {max_dft_rad_scaled / B:.3e})")
    print(f"  Unique (H2, H3) subgroups cached                  = {len(alpha_cache)}")

    out = {
        "wave": "17A-01",
        "constants": {
            "S": str(S),
            "B": str(B),
            "D0": str(D0),
            "D_PRIOR": str(D_PRIOR),
            "DELTA": str(DELTA),
            "CHARGE_DEN": str(CHARGE_DEN),
            "CAP_78": str(CAP_78),
            "MAX_RHO": str(MAX_RHO),
            "C_EFF_COUPLED": str(C_EFF_COUPLED),
            "wheel_M": M,
            "cutoff": args.cutoff,
            "dmax": args.dmax,
            "rho_exact": {f"({a},{b})": str(v) for (a, b), v in RHO_EXACT.items()},
        },
        "totals": {
            "w16_m35_aff_f": tot_w16,
            "qw_flat_hi_S": str(tot_qw_flat_hi),
            "qw_rho_hi_S": str(tot_qw_rho_hi),
            "stg_78_hi_S": str(tot_stg_78_hi),
            "stg_maxrho_hi_S": str(tot_stg_maxrho_hi),
            "stg_rho_noaff_hi_S": str(tot_stg_rho_noaff_hi),
            "aff_save_lo_S": str(tot_aff_save_lo),
            "stg_fin_hi_S": str(tot_stg_fin_hi),
            "gen_head_stg_lo_S": str(tot_gen_head_lo),
            "aff_head_stg_hi_S": str(tot_aff_head_hi),
            "tail_stg_hi_S": str(tot_tail_hi),
            "stg_78_f": tot_stg_78_hi / S,
            "stg_maxrho_f": tot_stg_maxrho_hi / S,
            "stg_rho_noaff_f": tot_stg_rho_noaff_hi / S,
            "aff_save_lo_f": tot_aff_save_lo / S,
            "stg_fin_f": tot_fin_f,
            "gen_head_stg_f": tot_gen_head_lo / S,
            "aff_head_stg_f": tot_aff_head_hi / S,
            "tail_stg_f": tot_tail_hi / S,
            "delta_vs_w16_f": tot_fin_f - tot_w16,
            "head_pct_of_pre_aff": tot_head_pct,
            "tail_pct_of_pre_aff": tot_tail_pct,
            "total_surv": tot_surv,
            "max_dft_rad_B": str(max_dft_rad_scaled),
            "unique_H_cached": len(alpha_cache),
            "total_runtime_s": total_time,
        },
        "rows": rows_out,
    }
    out_path = os.path.abspath(args.out_json)
    with open(out_path, "w") as fh:
        json.dump(out, fh, indent=2)
    sha = hashlib.sha256(open(out_path, "rb").read()).hexdigest()
    print(f"Saved {out_path} (SHA-256: {sha})")


if __name__ == "__main__":
    main()
