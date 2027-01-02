#!/usr/bin/env python3
"""Wave 107 Track 4: Complete Unbalanced 2 <= c != d <= 41 Root Census &
1-Hole Boundary Family Characterization (zero-float, exact modular arithmetic).
"""
from collections import Counter, defaultdict
import math


def sieve_primes(limit: int) -> list[int]:
    is_p = bytearray(b"\x01") * (limit + 1)
    is_p[0] = is_p[1] = 0
    for i in range(2, math.isqrt(limit) + 1):
        if is_p[i]:
            is_p[i * i : limit + 1 : i] = b"\x00" * ((limit - i * i) // i + 1)
    return [i for i in range(2, limit + 1) if is_p[i]]


def U2(c: int, d: int, e: int) -> int:
    """Exact U(c, d, 2) polynomial in e = -8 * 3^b mod p, b = c + d - 1.
    Reduced discriminant in e: (c*d)^2 - c(c-1)*d(d-1) = c*d*(c + d - 1).
    At c = d = 2: 2*(e^2 + 4*e + 1).
    """
    return c * (c - 1) * e * e + 2 * c * d * e + d * (d - 1)


def det_Mw(w: int, e: int, p: int) -> int:
    """Centered moment matrix determinant: w^2 * (w + 1) * e * (1 - e) / 2 mod p."""
    inv2 = (p + 1) // 2
    return (w * w % p) * ((w + 1) % p) % p * (e % p) % p * ((1 - e) % p) % p * inv2 % p


def enumerate_roots(pairs, primes, include_1hole=False):
    multi = []
    one_hole = []
    for c, d in pairs:
        b = c + d - 1
        for p in primes:
            if p <= 3 or p < c + d:
                continue
            if not include_1hole and p == c + d:
                continue
            e = (-8 * pow(3, b, p)) % p
            if e in (0, 1, p - 1):
                continue
            if U2(c, d, e) % p == 0:
                if p > c + d:
                    multi.append((c, d, p, e))
                else:
                    one_hole.append((c, d, p, e))
    return multi, one_hole


def main():
    P_MAX = 10_000
    primes = sieve_primes(P_MAX)
    prime_set = set(primes)

    # 1. VERIFIED_AUDIT: Balanced c == d
    bal_35, _ = enumerate_roots([(c, c) for c in range(2, 36)], primes)
    bal_41, _ = enumerate_roots([(c, c) for c in range(2, 42)], primes)
    print(f"[AUDIT] Balanced 2<=c<=35, p>2c, p<={P_MAX}: {len(bal_35)} roots")
    print(f"[AUDIT] Balanced 2<=c<=41, p>2c, p<={P_MAX}: {len(bal_41)} roots")

    # 2. VERIFIED_AUDIT: Track 3 partial unbalanced (286 pairs)
    pairs_286 = [
        (c, d)
        for c in range(2, 42)
        for d in range(2, 42)
        if c != d and (abs(c - d) <= 2 or (c <= 15 and d <= 15))
    ]
    t3_multi, t3_1hole = enumerate_roots(pairs_286, primes, include_1hole=True)
    print(f"[AUDIT] Track 3 subset ({len(pairs_286)} pairs): "
          f"multi-hole={len(t3_multi)}, 1-hole={len(t3_1hole)}")
    assert len(pairs_286) == 286
    assert len(bal_35) == 34
    assert len(t3_multi) == 292
    assert len(t3_1hole) == 6

    # 3. FULL unbalanced 2 <= c != d <= 41 (1,560 ordered pairs)
    pairs_all = [
        (c, d)
        for c in range(2, 42)
        for d in range(2, 42)
        if c != d
    ]
    assert len(pairs_all) == 1560
    full_multi, full_1hole = enumerate_roots(pairs_all, primes, include_1hole=True)
    print(f"\n[FULL CENSUS] All {len(pairs_all)} unbalanced pairs (2<=c!=d<=41, p<={P_MAX}):")
    print(f"  Total multi-hole roots (p > c+d): {len(full_multi)}")
    print(f"  Total 1-hole roots (p == c+d):    {len(full_1hole)}")
    print(f"  New multi-hole roots beyond T3:   {len(full_multi) - len(t3_multi)}")
    print(f"  New 1-hole roots beyond T3:       {len(full_1hole) - len(t3_1hole)}")

    # Check moment determinant non-vanishing for every multi-hole root across all 1 <= w <= p - 2
    # Note: det M_w = w^2(w+1)e(1-e)/2 mod p. For 1 <= w <= p-2 and e not in {0,1}, det M_w != 0 ALWAYS!
    det_nonzero_ok = 0
    minor_nonzero_ok = 0
    for c, d, p, e in full_multi:
        lo, hi = min(c, d), max(c, d)
        # Check algebraic precondition: for w in [1, lo], det_Mw != 0; for w in (lo, hi], -w != 0 and -ew != 0
        ok_det = all(det_Mw(w, e, p) != 0 for w in range(1, min(lo, p - 2) + 1))
        ok_min = all((-w) % p != 0 and (-e * w) % p != 0 for w in range(lo + 1, hi + 1))
        if ok_det:
            det_nonzero_ok += 1
        if ok_min:
            minor_nonzero_ok += 1
    print(f"\n[MOMENT MATRIX CHECK] across all {len(full_multi)} multi-hole roots:")
    print(f"  det M_w != 0 for all 1 <= w <= min(c,d):       {det_nonzero_ok}/{len(full_multi)}")
    print(f"  minor -w,-ew != 0 for min(c,d) < w <= max(c,d): {minor_nonzero_ok}/{len(full_multi)}")

    # Hole-count distribution h = p - b = p - (c + d - 1)
    by_holes = Counter(p - (c + d - 1) for c, d, p, _ in full_multi)
    print(f"\n[HOLE DISTRIBUTION] smallest h = p - (c+d-1) among multi-hole roots:")
    for h in sorted(by_holes)[:10]:
        print(f"  h={h}: {by_holes[h]} roots")

    # Prime range & max/min stats
    ps = [p for _, _, p, _ in full_multi]
    print(f"\n[PRIME STATS] min p={min(ps)}, max p={max(ps)}, unique primes={len(set(ps))}")
    by_diff = Counter(abs(c - d) for c, d, _, _ in full_multi)
    print(f"  |c-d| range: {min(by_diff)}..{max(by_diff)}")
    # Check swap symmetry (c, d) vs (d, c)
    root_set = set(full_multi)
    swapped_also = sum(1 for (c, d, p, e) in full_multi if (d, c, p, e) in root_set)
    print(f"  Roots with identical (d,c,p,e) also a root: {swapped_also}")
    # Check how many have p < 1000 vs >= 1000
    print(f"  p <= 1000: {sum(1 for p in ps if p <= 1000)}, 1000 < p <= 10000: {sum(1 for p in ps if p > 1000)}")

    # Check 1-hole family classification: 9c == 7 (mod p) <=> U2(c, p-c, -8) == 0 (mod p)
    print("\n[1-HOLE BOUNDARY FAMILY] c + d = p, b = p - 1, e = -8 mod p:")
    print(f"  U2(c, p-c, -8) mod p = 9*c*(9*c - 7) mod p (algebraic identity)")
    print(f"  For 2 <= c, d <= 41 with c != d and c + d = p prime (p <= 81):")
    all_1hole_from_law = []
    for p in primes:
        if p > 81 or p <= 3 or p == 7:
            continue
        inv9 = pow(9, -1, p)
        c = (7 * inv9) % p
        d = p - c
        if 2 <= c <= 41 and 2 <= d <= 41 and c != d:
            e = (p - 8) % p
            if e not in (0, 1, p - 1):
                all_1hole_from_law.append((c, d, p, e))
    assert sorted(full_1hole, key=lambda x: x[2]) == sorted(all_1hole_from_law, key=lambda x: x[2])
    print(f"  Exact bijection verified: {len(full_1hole)}/{len(all_1hole_from_law)} match 9c == 7 (mod p)!")
    for c, d, p, e in sorted(full_1hole, key=lambda x: x[2]):
        in_t3 = "T3" if (abs(c - d) <= 2 or (c <= 15 and d <= 15)) else "NEW"
        print(f"    [{in_t3:3s}] (c={c:2d}, d={d:2d}, p={p:2d}, e={e:2d}): "
              f"9c mod p = {(9*c)%p}, 9d mod p = {(9*d)%p}, U2 mod p = {U2(c,d,e)%p}")


if __name__ == "__main__":
    main()
