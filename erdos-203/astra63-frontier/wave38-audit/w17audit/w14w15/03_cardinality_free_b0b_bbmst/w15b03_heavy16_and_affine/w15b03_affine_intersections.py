#!/usr/bin/env python3
"""W15B-03 Part 3: Exact local affine-line intersections on (Z/144Z)^2
for surviving genuine primes p at q = 29 and q = 83 with e <= 2,000,000.

Compares:
  (a) Generic B0b pair bound: (7/8) * D0 * 2^{-max(a,a')} * 3^{-max(b,b')}
  (b) W15A-02 alpha_exact(A, B) * D0 * 2^{-max(a,a')} * 3^{-max(b,b')}
  (c) Exact affine-line intersection density on (Z/144Z)^2:
      D0 * alpha_B0b(H_2, H_3) * (|H_2|/256) * (|H_3|/81) * 2^{-max(0,max(a,a')-4)} * 3^{-max(0,max(b,b')-2)}
      where H_2 = K_{p,2} ∩ K_{p',2} ⊂ (Z/16Z)^2, H_3 = K_{p,3} ∩ K_{p',3} ⊂ (Z/9Z)^2.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import gcd
from time import perf_counter
import sys

sys.path.insert(0, '/working_dir/c_cb47ccb13d8db114')
from w15b03_heavy16 import (
    D0, CAP_W15A02, cap, primes_upto, smooth_orders, branches, factors
)

P_B0B = (5, 7, 13, 17, 19, 37, 73, 97)
ANCHOR_INFO = {
    5:  (4,  2, 0, (1, 3),   (0, 0)),
    7:  (6,  1, 1, (0, 1),   (2, 1)),
    13: (12, 2, 1, (1, 0),   (1, 1)),
    17: (16, 4, 0, (14, 1),  (0, 0)),
    19: (18, 1, 2, (1, 1),   (1, 4)),
    37: (36, 2, 2, (1, 2),   (1, 8)),
    73: (36, 2, 2, (0, 3),   (4, 3)),
    97: (48, 4, 1, (1, 3),   (2, 2)),
}

ALPHA_EXACT = {
    (0, 0): F(2257, 5184),
    (0, 1): F(533, 864),
    (0, 2): F(179, 288),
    (1, 0): F(211, 288),
    (1, 1): F(41, 48),
    (1, 2): F(41, 48),
    (2, 0): F(107, 144),
    (2, 1): F(7, 8),
    (2, 2): F(7, 8),
    (3, 0): F(107, 144),
    (3, 1): F(7, 8),
    (3, 2): F(7, 8),
    (4, 0): F(107, 144),
    (4, 1): F(7, 8),
    (4, 2): F(7, 8),
}


def exact_order_prime_power(x, p, prime, k):
    """Order of x mod p given x^(prime^k) == 1 mod p."""
    ord_ = 1
    y = x
    for _ in range(k):
        if y == 1:
            return ord_
        y = pow(y, prime, p)
        ord_ *= prime
    return ord_


def get_gradient(p, e, prime, k_max):
    """Return (m, u, v) where m = prime^k = gcd(e, prime^k_max) and constraint is u*x + v*y == c (mod m)."""
    k = 0
    tmp = e
    while tmp % prime == 0 and k < k_max:
        tmp //= prime
        k += 1
    if k == 0:
        return (1, 0, 0)
    m = prime ** k
    a = pow(2, e // m, p)
    b = pow(3, e // m, p)
    # One of a, b has exact order m since <2,3> has order e
    oa = exact_order_prime_power(a, p, prime, k)
    ob = exact_order_prime_power(b, p, prime, k)
    if oa == m:
        g = a
        u = 1
        # Find v in [0, m-1] with g^v == b mod p
        cur = 1
        v = None
        for j in range(m):
            if cur == b:
                v = j
                break
            cur = (cur * g) % p
        assert v is not None
        return (m, u, v)
    else:
        assert ob == m, f"Neither a nor b has order {m} for p={p}, e={e}"
        g = b
        v = 1
        cur = 1
        u = None
        for j in range(m):
            if cur == a:
                u = j
                break
            cur = (cur * g) % p
        assert u is not None
        return (m, u, v)


def kernel_points(mod_base, g1, g2):
    """Return canonical frozenset/tuple of points (k, l) in (Z/mod_base Z)^2 satisfying both constraints."""
    m1, u1, v1 = g1
    m2, u2, v2 = g2
    pts = []
    for k in range(mod_base):
        for l in range(mod_base):
            if (m1 == 1 or (u1 * k + v1 * l) % m1 == 0) and (m2 == 1 or (u2 * k + v2 * l) % m2 == 0):
                pts.append((k, l))
    return tuple(pts)


def compute_exact_alpha_for_H(pts2, pts3):
    """Exact max_{t_B} |S(t_B) ∩ (H2 x H3)| / |H2 x H3| for subgroup H2 x H3 of (Z/16Z)^2 x (Z/9Z)^2."""
    n2, n3 = len(pts2), len(pts3)
    total = n2 * n3
    if total == 256 * 81:
        return F(2257, 5184)
    # Determine surjective anchors on H2 x H3
    surj = []
    v2_map = {}
    v3_map = {}
    for p in P_B0B:
        _, a, b, g2, g3 = ANCHOR_INFO[p]
        mod2 = 2 ** a
        mod3 = 3 ** b
        v2 = tuple(((g2[0] * k + g2[1] * l) % mod2) if mod2 > 1 else 0 for k, l in pts2)
        v3 = tuple(((g3[0] * k + g3[1] * l) % mod3) if mod3 > 1 else 0 for k, l in pts3)
        if len(set(v2)) == mod2 and len(set(v3)) == mod3:
            surj.append(p)
            v2_map[p] = v2
            v3_map[p] = v3
    if not surj:
        return F(1)
    surj.sort(key=lambda p: ANCHOR_INFO[p][0])
    # Stabilizer orbit reduction
    H2 = list(range(n2))
    H3 = list(range(n3))
    reps_list = []
    for p in surj:
        _, a, b, _, _ = ANCHOR_INFO[p]
        mod2, mod3 = 2 ** a, 3 ** b
        sub2 = {v2_map[p][i] for i in H2}
        sub3 = {v3_map[p][j] for j in H3}
        rem = {(x, y) for x in range(mod2) for y in range(mod3)}
        reps = []
        while rem:
            t = min(rem)
            coset = {((t[0] + s2) % mod2, (t[1] + s3) % mod3) for s2 in sub2 for s3 in sub3}
            rem -= coset
            reps.append(t)
        reps_list.append(reps)
        H2 = [i for i in H2 if v2_map[p][i] == 0]
        H3 = [j for j in H3 if v3_map[p][j] == 0]

    # Build bitmasks
    bitmasks = []
    for p, reps in zip(surj, reps_list):
        a2, a3 = v2_map[p], v3_map[p]
        pm = []
        for t2, t3 in reps:
            m2 = 0
            for i, x in enumerate(a2):
                if x == t2:
                    m2 |= 1 << i
            full = 0
            for j, y in enumerate(a3):
                if y == t3:
                    full |= m2 << (j * n2)
            pm.append(full)
        bitmasks.append(pm)

    min_union = total + 1
    def dfs(k, u):
        nonlocal min_union
        if u.bit_count() >= min_union:
            return
        if k == len(surj):
            z = u.bit_count()
            if z < min_union:
                min_union = z
            return
        for mk in bitmasks[k]:
            dfs(k + 1, u | mk)

    dfs(0, 0)
    return F(total - min_union, total)


def get_survivors(q, M, cutoff, ps_set):
    surv = []
    for e, fac in smooth_orders(q, cutoff):
        v = dict(fac)
        a, b = v.get(2, 0), v.get(3, 0)
        for i in branches(a, b):
            p = i * e + 1
            if gcd(p, M) != 1:
                continue
            if p not in ps_set:
                continue
            if pow(2, e, p) != 1 or pow(3, e, p) != 1:
                continue
            if any(pow(2, e // r, p) == pow(3, e // r, p) == 1 for r, _ in (fac + ((q, 1),))):
                continue
            g2 = get_gradient(p, e, 2, 4)
            g3 = get_gradient(p, e, 3, 2)
            # Odd prime part (including q as a fixed factor separately)
            odd_fac = {r: k for r, k in fac if r >= 5}
            surv.append((p, e, i, a, b, g2, g3, odd_fac, v[q] if q in v else 1))
    return surv


def normalize_grad(g):
    """Normalize (m, u, v) mod m up to multiplication by a unit mod m."""
    m, u, v = g
    if m == 1:
        return (1, 0, 0)
    p = 2 if m % 2 == 0 else 3
    if u % p != 0:
        inv = pow(u, -1, m)
        return (m, 1, (v * inv) % m)
    else:
        inv = pow(v, -1, m)
        return (m, (u * inv) % m, 1)


def analyze_q(q, M, cutoff, ps_set, alpha_cache, h2_cache, h3_cache):
    t0 = perf_counter()
    surv = get_survivors(q, M, cutoff, ps_set)
    # Fix v_q(e) properly from e
    fixed_surv = []
    for p, e, i, a, b, g2, g3, odd_fac, _ in surv:
        vq = 0
        tmp = e
        while tmp % q == 0:
            tmp //= q
            vq += 1
        fixed_surv.append((p, e, i, a, b, normalize_grad(g2), normalize_grad(g3), odd_fac, vq))
    surv = fixed_surv

    # Group by (a, b, g2, g3) for ultra-fast exact pair aggregation!
    # Wait: odd_fac differs per prime, so first compute exact odd-prime kernel sum for each pair of (g2, g3) classes?
    # Since |surv| <= ~1000, n^2 / 2 <= 500,000, which is fast in Python!
    # Even faster: precompute for each prime its odd-part integer? Wait, we want exact float/Fraction weights.
    # For odd primes r >= 5, sum over r: log or exact Fraction? In float for comparison ratios?
    # NO — let's use exact scaled integer or Fraction? Actually, we can use exact rational denominator?
    # The LCM of odd primes up to 83 can be large; use S=10^24 integer rounding (directed) for w_odd!
    S = 10 ** 24
    n = len(surv)
    print(f"\n--- q = {q} (M = {M}, cutoff = {cutoff:,}): {n} surviving genuine primes ---")

    # Distribution of normalized gradients
    g2_cnt = Counter(s[5] for s in surv)
    g3_cnt = Counter(s[6] for s in surv)
    print(f"  Distinct normalized 2-adic gradients: {len(g2_cnt)}, 3-adic: {len(g3_cnt)}")

    # Precompute integer weight factor for odd primes: for pair (x, y),
    # w_odd(x, y) = q^{-(vq_x + vq_y)} * prod_{r in rx|ry} D_r / r^{max(vx, vy)}
    # Notice: for diagonal p == p', exact pair density is 1/e (not 1/e^2), so separate DIAG and OFF-DIAG!
    # Precompute float-free exact weights using math.lcm? No, S-scaled int!
    # Precompute individual D_r / r^v as float? Better: keep exact Fractions per prime? For 500k pairs use float64
    # for the diagnostic ratio, OR exact S-scaled int (very fast in Python!).
    # Let's use S-scaled int for w_odd: w_r(v) = floor(D_r * 10^6 / r^v)? Even simpler: float64 for odd_fac
    # inside pair loop is ONLY for the relative diagnostic ratio, wait — we should keep it exact with integer gcd!
    # Actually: for fixed q=83, odd primes are {5,7,11,...,79}, and each survivor has only ~3-5 odd prime factors.
    # Computing prod_{r in rx|ry} (20/17) / r^max in Python float takes ~0.5s for 500k pairs.
    # And let's ALSO check exact Fraction on the subset (e <= 100,000) to confirm exactness to 12 digits!
    tot_gen_78 = 0.0
    tot_w15a02 = 0.0
    tot_exact_aff = 0.0
    tot_trans_only = 0.0  # (7/8) * exact |H| (isolates transversality vs alpha improvement!)

    unw_gen_78 = 0.0
    unw_w15a02 = 0.0
    unw_exact_aff = 0.0
    unw_trans_only = 0.0
    pair_count = 0

    for i in range(n):
        pi, ei, ii, ai, bi, g2i, g3i, oddi, vqi = surv[i]
        # Diagonal term (same prime p == p'): weight = 1/ei, intersection is L_p itself
        if g2i not in h2_cache:
            h2_cache[g2i] = kernel_points(16, g2i, (1, 0, 0))
        if g3i not in h3_cache:
            h3_cache[g3i] = kernel_points(9, g3i, (1, 0, 0))
        # Off-diagonal pairs
        for j in range(i + 1, n):
            pj, ej, ij, aj, bj, g2j, g3j, oddj, vqj = surv[j]
            ma = max(ai, aj)
            mb = max(bi, bj)
            ma_cap = min(4, ma)
            mb_cap = min(2, mb)
            # Odd-prime kernel (symmetric, multiplied by 2 for (i,j) and (j,i))
            w_odd = 2.0 / (q ** (vqi + vqj))
            if oddi or oddj:
                all_r = set(oddi.keys()) | set(oddj.keys())
                for r in all_r:
                    vx = oddi.get(r, 0)
                    vy = oddj.get(r, 0)
                    w_odd *= (20.0 / 17.0) / (r ** max(vx, vy))

            # (a) Generic B0b pair bound: (7/8) * D0 * 2^{-ma} * 3^{-mb}
            d_23_gen = (2.0 ** (-ma)) * (3.0 ** (-mb))
            g_78 = (7.0 / 8.0) * d_23_gen
            g_w15 = float(ALPHA_EXACT[(ma_cap, mb_cap)]) * d_23_gen

            # (b) Exact affine intersection on (Z/144Z)^2
            k2 = (g2i, g2j) if g2i <= g2j else (g2j, g2i)
            if k2 not in h2_cache:
                h2_cache[k2] = kernel_points(16, g2i, g2j)
            k3 = (g3i, g3j) if g3i <= g3j else (g3j, g3i)
            if k3 not in h3_cache:
                h3_cache[k3] = kernel_points(9, g3i, g3j)
            pts2 = h2_cache[k2]
            pts3 = h3_cache[k3]
            hkey = (k2, k3)
            if hkey not in alpha_cache:
                # Cache by (len(pts2), len(pts3))? NO! alpha depends on the actual subgroup!
                alpha_cache[hkey] = float(compute_exact_alpha_for_H(pts2, pts3))
            alpha_h = alpha_cache[hkey]

            res_23 = (2.0 ** (-max(0, ma - 4))) * (3.0 ** (-max(0, mb - 2)))
            frac_h = (len(pts2) / 256.0) * (len(pts3) / 81.0)
            g_trans = (7.0 / 8.0) * frac_h * res_23
            g_aff = alpha_h * frac_h * res_23

            tot_gen_78 += w_odd * g_78
            tot_w15a02 += w_odd * g_w15
            tot_trans_only += w_odd * g_trans
            tot_exact_aff += w_odd * g_aff

            unw_gen_78 += g_78
            unw_w15a02 += g_w15
            unw_trans_only += g_trans
            unw_exact_aff += g_aff
            pair_count += 1

    # Also multiply by D0 for display in exact Q*D0 units
    d0f = float(D0)
    dt = perf_counter() - t0
    print(f"  Off-diagonal pairs checked: {pair_count:,} (unique (H2,H3) subgroups solved: {len(alpha_cache)}) [{dt:.2f}s]")
    print(f"  --- WEIGHTED BY ODD-PRIME GCD KERNEL (off-diagonal surviving head) ---")
    print(f"    (a) Generic (7/8)*D0            : {tot_gen_78 * d0f:.8f}")
    print(f"    (b) W15A-02 alpha_exact(A,B)*D0 : {tot_w15a02 * d0f:.8f}  (gain vs (a): {tot_gen_78/tot_w15a02:.4f}x)")
    print(f"    (c) Transversality |H|*(7/8)*D0 : {tot_trans_only * d0f:.8f}  (gain vs (a): {tot_gen_78/tot_trans_only:.4f}x)")
    print(f"    (d) Exact affine alpha(H)*|H|*D0: {tot_exact_aff * d0f:.8f}  (gain vs (a): {tot_gen_78/tot_exact_aff:.4f}x, vs (b): {tot_w15a02/tot_exact_aff:.4f}x)")
    print(f"  --- UNWEIGHTED PAIR AVERAGE ---")
    print(f"    (a) Generic (7/8)*D0            : {unw_gen_78 * d0f / pair_count:.8f}")
    print(f"    (b) W15A-02 alpha_exact(A,B)*D0 : {unw_w15a02 * d0f / pair_count:.8f}  (gain vs (a): {unw_gen_78/unw_w15a02:.4f}x)")
    print(f"    (c) Transversality |H|*(7/8)*D0 : {unw_trans_only * d0f / pair_count:.8f}  (gain vs (a): {unw_gen_78/unw_trans_only:.4f}x)")
    print(f"    (d) Exact affine alpha(H)*|H|*D0: {unw_exact_aff * d0f / pair_count:.8f}  (gain vs (a): {unw_gen_78/unw_exact_aff:.4f}x, vs (b): {unw_w15a02/unw_exact_aff:.4f}x)")


def main():
    cutoff = 2_000_000
    M = 35
    ps_set = set(primes_upto(2 * cutoff + 1))
    alpha_cache = {}
    h2_cache = {}
    h3_cache = {}
    for q in (29, 83):
        analyze_q(q, M, cutoff, ps_set, alpha_cache, h2_cache, h3_cache)


if __name__ == "__main__":
    main()
