#!/usr/bin/env python3
"""Wave 68 Track A1/A2/A3: Exact arithmetic lifting, symmetry group, and CRT obstructions
for the m=1/2 local sharp-grid cover family and the pinned 511-pair H3 census.
AST 0/0/0: zero floats, zero bare asserts, zero true-division operators.
"""
import ast
import json
import math
import sys
from collections import Counter
from itertools import permutations
from pathlib import Path


def is_odd_prime(n):
    if n < 3 or n % 2 == 0:
        return False
    d = 3
    r = math.isqrt(n)
    while d <= r:
        if n % d == 0:
            return False
        d += 2
    return True


def mult_order(a, q):
    a %= q
    if a == 0:
        return 0
    order = q - 1
    d = 2
    tmp = order
    factors = []
    while d * d <= tmp:
        if tmp % d == 0:
            factors.append(d)
            while tmp % d == 0:
                tmp //= d
        d += 1
    if tmp > 1:
        factors.append(tmp)
    for p in factors:
        while order % p == 0 and pow(a, order // p, q) == 1:
            order //= p
    return order


def half_slope_family(q, t):
    s = (q - 1) // 2
    a_set = set()
    for x in range(1, s - t + 2):
        a_set.add(x % q)
        a_set.add((-x) % q)
    b_set = set((y % q) for y in range(-t, t + 1))
    c_set = set((z % q) for z in range(1 - t, t))
    c_set.add(s % q)
    c_set.add((-s) % q)
    d_set = set()
    lo = (t // 2) + 1
    hi = s - ((t + 1) // 2)
    for w in range(lo, hi + 1):
        d_set.add(w % q)
        d_set.add((-w) % q)
    return a_set, b_set, c_set, d_set


def k0_mod_q(a, b, c, d, q, m):
    if c + d != a + b - 2:
        return -1
    k0 = 0
    for j in range(d + 1):
        k0 = (k0 + math.comb(a - 1, d - j) * math.comb(b - 1, j) * pow(m, j, q)) % q
    return k0


def det_m1_mod_q(c, d, q, m):
    # M1(c, d) = [[c, d], [c, d*m]] -> det = c*d*(m - 1) mod q
    return (c * d * (m - 1)) % q


def s4_orbit_of_tuple(a, b, c, d, q, m):
    """Full S4 action on 4 forbidden-line sets (A^c, B^c, C, D) of sizes (q-a, q-b, c, d)
    and slopes (inf, 0, -1, -m). Returns canonical representative (sizes_tuple, m_canon)."""
    l_sizes = [q - a, q - b, c, d]
    # Projective directions in P1(F_q): represent inf as None, finite u as u mod q
    # Line equations: x=const (dir inf), y=const (dir 0), x+y=const (dir -1), x+m*y=const (dir -m)
    dirs = [None, 0, (q - 1) % q, (-m) % q]

    def cross_ratio(p0, p1, p2, p3):
        # Map p0->inf, p1->0, p2->-1, return image of p3 as -m' -> return m'
        def diff(u, v):
            return (u - v) % q
        if p0 is None:
            num = diff(p3, p1)
            den = diff(p2, p1)
            return (num * pow(den, -1, q)) % q
        if p1 is None:
            num = diff(p2, p0)
            den = diff(p3, p0)
            return (num * pow(den, -1, q)) % q
        if p2 is None:
            num = diff(p3, p1)
            den = diff(p3, p0)
            return (num * pow(den, -1, q)) % q
        if p3 is None:
            num = diff(p2, p0)
            den = diff(p2, p1)
            return (num * pow(den, -1, q)) % q
        num = (diff(p3, p1) * diff(p2, p0)) % q
        den = (diff(p3, p0) * diff(p2, p1)) % q
        return (num * pow(den, -1, q)) % q

    orbit = set()
    for perm in permutations(range(4)):
        s0, s1, s2, s3 = (l_sizes[i] for i in perm)
        mp = cross_ratio(dirs[perm[0]], dirs[perm[1]], dirs[perm[2]], dirs[perm[3]])
        orbit.add(((s0, s1, s2, s3), mp))
    return min(orbit), len(orbit)


def subgroup_coset_stabilizers(s_set, q):
    """Check if s_set (or s_set \\ {0}) is a union of cosets of any subgroup H <= F_q* with |H| >= 3."""
    if not s_set:
        return []
    hits = []
    # Find divisors of q-1 >= 3
    order = q - 1
    divs = [h for h in range(3, order + 1) if order % h == 0]
    # Find primitive root
    g = 2
    while mult_order(g, q) != order:
        g += 1
    for variant_name, target in [("raw", s_set), ("no0", s_set - {0})]:
        if not target or target == set(range(1, q)):
            continue
        for h in divs:
            if len(target) % h != 0:
                continue
            gen = pow(g, order // h, q)
            ok = True
            for x in target:
                if (x * gen) % q not in target:
                    ok = False
                    break
            if ok:
                hits.append((variant_name, h))
    return hits


def additive_energy(a_set, b_set, q):
    sums = Counter()
    for x in a_set:
        for y in b_set:
            sums[(x + y) % q] += 1
    return sum(v * v for v in sums.values())


def main():
    if len(sys.argv) < 2:
        raise SystemExit("Usage: verify_w68_half_slope_lifting_and_symmetry.py <historical_cache_w66.json>")
    cache_path = Path(sys.argv[1])

    # Self AST 0/0/0 check
    src = Path(__file__).read_text(encoding="utf-8")
    tree = ast.parse(src)
    n_float = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, float))
    n_assert = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert))
    n_div = sum(1 for n in ast.walk(tree) if isinstance(n, ast.BinOp) and isinstance(n.op, ast.Div))
    if n_float or n_assert or n_div:
        raise RuntimeError(f"AST hygiene failed: {n_float}/{n_assert}/{n_div}")

    primes = [q for q in range(5, 102) if is_odd_prime(q)]
    ord_match = 0
    harmonic_orbit3 = 0
    pairs_total = 0
    incidences_total = 0
    k0_primal_ok = 0
    k0_dual_ok = 0
    det_m1_nonzero = 0
    origin_mult_eq_2 = 0
    v2_all_zero = 0
    full_plane_checked = 0
    full_plane_min1_max4 = 0
    subgroup_sporadic_hits = []
    ordered_h3_matches = []
    unordered_h3_row47 = 0

    cache = json.loads(cache_path.read_text(encoding="utf-8"))
    # Extract 48 distinct H3 shapes from cache
    row_shapes = {}
    for entry in cache["tested"]:
        row_shapes[entry[0]] = tuple(entry[1])

    for q in primes:
        m = (q + 1) // 2
        if mult_order(m, q) == mult_order(2, q):
            ord_match += 1
        harm = {m, 2 % q, (q - 1) % q}
        if len(harm) == 3:
            harmonic_orbit3 += 1
        s = (q - 1) // 2
        for t in range(1, s):
            pairs_total += 1
            a_set, b_set, c_set, d_set = half_slope_family(q, t)
            a, b, c, d = len(a_set), len(b_set), len(c_set), len(d_set)
            # Check A x B coverage
            for x in a_set:
                for y in b_set:
                    incidences_total += 1
                    if ((x + y) % q not in c_set) and ((x + m * y) % q not in d_set):
                        raise RuntimeError(f"Uncovered point at q={q}, t={t}, ({x},{y})")
            # Check zero-sum centering
            if (sum(a_set) % q != 0 or sum(b_set) % q != 0 or
                    sum(c_set) % q != 0 or sum(d_set) % q != 0):
                raise RuntimeError(f"Centering failed at q={q}, t={t}")
            if k0_mod_q(a, b, c, d, q, m) == 0:
                k0_primal_ok += 1
            # Dual sizes: (2(s-t), 2t+1, 2t-1, 2(s-t))
            ap, bp, cp, dp = 2 * (s - t), 2 * t + 1, 2 * t - 1, 2 * (s - t)
            if k0_mod_q(ap, bp, cp, dp, q, m) == 0:
                k0_dual_ok += 1
            if det_m1_mod_q(c, d, q, m) != 0:
                det_m1_nonzero += 1
            # Origin (0,0) covering multiplicity across the 4 line families A^c, B^c, C, D
            ac_set = set(range(q)) - a_set
            bc_set = set(range(q)) - b_set
            orig_m = (1 if 0 in ac_set else 0) + (1 if 0 in bc_set else 0) + (1 if 0 in c_set else 0) + (1 if 0 in d_set else 0)
            if orig_m == 2:
                origin_mult_eq_2 += 1
            # v2 moments
            v2a = sum((x * x) % q for x in a_set) % q
            v2b = sum((y * y) % q for y in b_set) % q
            v2c = sum((z * z) % q for z in c_set) % q
            v2d = sum((w * w) % q for w in d_set) % q
            if v2a == 0 and v2b == 0 and v2c == 0 and v2d == 0:
                v2_all_zero += 1
            # Exhaustive full-plane multiplicity for q <= 47
            if q <= 47:
                full_plane_checked += 1
                mn = 5
                mx = 0
                for x in range(q):
                    in_ac = 1 if x in ac_set else 0
                    for y in range(q):
                        cnt = in_ac + (1 if y in bc_set else 0) + (1 if (x + y) % q in c_set else 0) + (1 if (x + m * y) % q in d_set else 0)
                        if cnt < mn:
                            mn = cnt
                        if cnt > mx:
                            mx = cnt
                if mn == 1 and mx == 4:
                    full_plane_min1_max4 += 1
                # Subgroup/coset check for t > 1
                if t > 1:
                    for nm, st in [("A", a_set), ("B", b_set), ("C", c_set), ("D", d_set)]:
                        hlist = subgroup_coset_stabilizers(st, q)
                        if hlist:
                            subgroup_sporadic_hits.append((q, t, nm, hlist))
            # Match against 48 H3 shapes
            for r_id, shp in row_shapes.items():
                if (a, b, c, d) == shp:
                    ordered_h3_matches.append((q, t, "primal", r_id, shp))
                if (ap, bp, cp, dp) == shp:
                    ordered_h3_matches.append((q, t, "dual", r_id, shp))
            # Unordered full-line-count match with Row 47 (11,11,11,9) -> {9, 11, q-11, q-11}
            if t == 5 and q >= 13:
                fl_fam = sorted([q - a, q - b, c, d])
                fl_r47 = sorted([q - 11, q - 11, 11, 9])
                if fl_fam == fl_r47:
                    unordered_h3_row47 += 1

    # Symmetry group S4: O1(13) vs half-slope family & 511-pair quotient
    o1_canon, o1_orbit_sz = s4_orbit_of_tuple(4, 11, 7, 6, 13, 2)
    o1_forb = sorted([13 - 4, 13 - 11, 7, 6])  # [2, 6, 7, 9] -> note complement of C, D sizes are [4, 11, 6, 7]!
    o1_surv_forb = sorted([4, 11, 13 - 7, 13 - 6])  # {4, 6, 7, 11}
    hs17_canon, hs17_orbit_sz = s4_orbit_of_tuple(8, 11, 11, 6, 17, 9)
    hs17_surv_forb = sorted([8, 11, 17 - 11, 17 - 6])  # {6, 8, 11, 11}
    hs19_canon, hs19_orbit_sz = s4_orbit_of_tuple(10, 11, 11, 8, 19, 10)
    hs19_surv_forb = sorted([10, 11, 19 - 11, 19 - 8])  # {8, 10, 11, 11}

    # S4 quotient of all 511 pairs in historical_cache_w66.json
    s4_classes = {}
    for entry in cache["tested"]:
        r_id, shp, q, m, status, dets = entry
        canon, _ = s4_orbit_of_tuple(shp[0], shp[1], shp[2], shp[3], q, m)
        s4_classes.setdefault((q, canon), []).append((r_id, q, m))

    # Additive energy at q=17, t=5 and q=19, t=5
    a17, b17, c17, d17 = half_slope_family(17, 5)
    a19, b19, c19, d19 = half_slope_family(19, 5)
    e17 = additive_energy(a17, b17, 17)
    e19 = additive_energy(a19, b19, 19)

    # Exact naive CRT product failure at q1=17, q2=19, M=323, m=162, t=5
    only_c1 = sum(1 for x in a17 for y in b17 if ((x + y) % 17 in c17) and ((x + 9 * y) % 17 not in d17))
    only_d1 = sum(1 for x in a17 for y in b17 if ((x + y) % 17 not in c17) and ((x + 9 * y) % 17 in d17))
    only_c2 = sum(1 for x in a19 for y in b19 if ((x + y) % 19 in c19) and ((x + 10 * y) % 19 not in d19))
    only_d2 = sum(1 for x in a19 for y in b19 if ((x + y) % 19 not in c19) and ((x + 10 * y) % 19 in d19))
    crt_uncovered_formula = only_c1 * only_d2 + only_d1 * only_c2
    crt_total_grid = len(a17) * len(b17) * len(a19) * len(b19)

    # Direct CRT enumeration mod 323
    m323 = 162  # 2*162 = 324 = 1 mod 323
    a323 = {x for x in range(323) if (x % 17 in a17) and (x % 19 in a19)}
    b323 = {y for y in range(323) if (y % 17 in b17) and (y % 19 in b19)}
    c323 = {z for z in range(323) if (z % 17 in c17) and (z % 19 in c19)}
    d323 = {w for w in range(323) if (w % 17 in d17) and (w % 19 in d19)}
    crt_uncovered_direct = sum(
        1 for x in a323 for y in b323
        if ((x + y) % 323 not in c323) and ((x + m323 * y) % 323 not in d323)
    )
    if crt_uncovered_direct != crt_uncovered_formula:
        raise RuntimeError("CRT uncovered mismatch")

    # Genuine mod-323 half-slope cover collapse check
    ga323, gb323, gc323, gd323 = half_slope_family(323, 5)
    proj17 = (len({x % 17 for x in ga323}), len({y % 17 for y in gb323}), len({z % 17 for z in gc323}), len({w % 17 for w in gd323}))
    proj19 = (len({x % 19 for x in ga323}), len({y % 19 for y in gb323}), len({z % 19 for z in gc323}), len({w % 19 for w in gd323}))

    print("AST_HYGIENE: 0/0/0 PASS")
    print(f"ODD_PRIMES_5_TO_101: {len(primes)} | ord_q(1/2)==ord_q(2): {ord_match}/{len(primes)} | harmonic_orbit_3: {harmonic_orbit3}/{len(primes)}")
    print(f"HALF_SLOPE_FAMILY: pairs={pairs_total} incidences={incidences_total} K0_primal={k0_primal_ok}/{pairs_total} K0_dual={k0_dual_ok}/{pairs_total} det_M1_nz={det_m1_nonzero}/{pairs_total} v2_all_zero={v2_all_zero}")
    print(f"DEPTH1_ESSENTIAL_CELL_OBSTRUCTION: origin_mult_eq_2={origin_mult_eq_2}/{pairs_total} full_plane_min1_max4={full_plane_min1_max4}/{full_plane_checked} (q<=47)")
    print(f"H3_BETA11_MATCHES: ordered={len(ordered_h3_matches)} {ordered_h3_matches} | unordered_row47_q_ge_13={unordered_h3_row47}")
    print(f"SYMMETRY_S4_SEPARATION: O1(13)_forb={o1_surv_forb} orbit={o1_orbit_sz} vs HS17_forb={hs17_surv_forb} orbit={hs17_orbit_sz} vs HS19_forb={hs19_surv_forb} orbit={hs19_orbit_sz}")
    print(f"H3_511_S4_QUOTIENT: classes={len(s4_classes)}/511")
    print(f"SUBGROUP_SPORADIC_HITS_t_gt_1_q_le_47: {len(subgroup_sporadic_hits)} {subgroup_sporadic_hits}")
    print(f"ADDITIVE_ENERGY: E_17_t5={e17} (uniform_num={len(a17)**2 * len(b17)**2}/17) | E_19_t5={e19} (uniform_num={len(a19)**2 * len(b19)**2}/19)")
    print(f"CRT_PRODUCT_FAILURE_M323: uncovered={crt_uncovered_direct}/{crt_total_grid} (formula={crt_uncovered_formula}, onlyC1={only_c1}, onlyD1={only_d1}, onlyC2={only_c2}, onlyD2={only_d2})")
    print(f"MOD323_GENUINE_COLLAPSE: sizes={(len(ga323), len(gb323), len(gc323), len(gd323))} proj17={proj17} proj19={proj19}")
    print("TRACK_A1_A2_A3_SUMMARY: ALL PASS | Erdos_203=OPEN")


if __name__ == "__main__":
    main()
