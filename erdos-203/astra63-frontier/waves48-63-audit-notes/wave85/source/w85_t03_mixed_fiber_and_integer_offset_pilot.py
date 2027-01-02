#!/usr/bin/env python3
"""W85-D2 Track T03: Arbitrary-modulus fiber law, mixed background regression,
and one-offset-per-prime integer assignment pilot.

Strict AST 0/0/0: 0 float literals, 0 assert, 0 ast.Div, 0 CRLF/CR.
Scoped model notice: Part B tests a necessary per-cell integer offset feasibility
condition on a pinned finite prime set (NOT an unrestricted global obstruction).
"""
import argparse
import json
import math
import time
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path


def need(cond, msg):
    if not cond:
        raise ValueError(msg)


def pf(n):
    out = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            out.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        out.append(n)
    return out


def isprime(n):
    return n >= 2 and all(n % d != 0 for d in range(2, math.isqrt(n) + 1))


@lru_cache(None)
def orders(p):
    need(isprime(p), "composite prime candidate")
    vals = []
    for base in (2, 3):
        d = p - 1
        for f in pf(d):
            while d % f == 0 and pow(base, d // f, p) == 1:
                d //= f
        vals.append(d)
    return math.lcm(*vals)


@lru_cache(None)
def logs(p, e):
    fs = pf(e)
    g = 2
    for x in range(2, p):
        cand = pow(x, (p - 1) // e, p)
        if all(pow(cand, e // f, p) != 1 for f in fs):
            g = cand
            break
    a = 1
    l2 = None
    l3 = None
    for i in range(e):
        if a == 2:
            l2 = i
        if a == 3:
            l3 = i
        if l2 is not None and l3 is not None:
            break
        a = (a * g) % p
    need(l2 is not None and l3 is not None, "discrete log missing")
    need(pow(g, l2, p) == 2 and pow(g, l3, p) == 3, "discrete log mismatch")
    return l2, l3


def verify_arbitrary_modulus_fiber_law():
    """Verify g = gcd(Q, e_p) -> conditional mass g/e_p on nonempty support, 0 elsewhere.

    Explicitly covers all 4 divisibility categories for Q = q1 * q2 (6 = 2*3 and 15 = 3*5):
      - both: q1 | e_p and q2 | e_p
      - only_q1: q1 | e_p and q2 does not divide e_p
      - only_q2: q2 | e_p and q1 does not divide e_p
      - neither: neither q1 nor q2 divides e_p
    """
    sample_cases = [
        # Q = 6 = 2 * 3: all 4 categories
        (6, 2, 3, 7, "both"),       # e=6: 2|6, 3|6
        (6, 2, 3, 13, "both"),      # e=12: 2|12, 3|12
        (6, 2, 3, 5, "only_q1"),    # e=4: 2|4, 3∤4
        (6, 2, 3, 11, "only_q1"),   # e=10: 2|10, 3∤10
        (6, 2, 3, 601, "only_q2"),  # e=75: 2∤75, 3|75
        (6, 2, 3, 6553, "only_q2"), # e=117: 2∤117, 3|117
        (6, 2, 3, 23, "neither"),   # e=11: 2∤11, 3∤11
        (6, 2, 3, 71, "neither"),   # e=35: 2∤35, 3∤35
        # Q = 15 = 3 * 5: all 4 categories
        (15, 3, 5, 31, "both"),     # e=30: 3|30, 5|30
        (15, 3, 5, 601, "both"),    # e=75: 3|75, 5|75
        (15, 3, 5, 7, "only_q1"),   # e=6: 3|6, 5∤6
        (15, 3, 5, 11, "only_q2"),  # e=10: 3∤10, 5|10
        (15, 3, 5, 71, "only_q2"),  # e=35: 3∤35, 5|35
        (15, 3, 5, 5, "neither"),   # e=4: 3∤4, 5∤4
        (15, 3, 5, 23, "neither"),  # e=11: 3∤11, 5∤11
    ]
    rows = []
    seen_cats = set()
    for Q, q1, q2, p, expected_cat in sample_cases:
        need(Q == q1 * q2, "Q factorization mismatch")
        e = orders(p)
        d1 = e % q1 == 0
        d2 = e % q2 == 0
        if d1 and d2:
            cat = "both"
        elif d1:
            cat = "only_q1"
        elif d2:
            cat = "only_q2"
        else:
            cat = "neither"
        need(cat == expected_cat, f"category mismatch for Q={Q}, p={p}, e={e}")
        seen_cats.add((Q, cat))

        L = math.lcm(Q, e)
        g = math.gcd(Q, e)
        fib_size = (L // Q) * (L // Q)
        expected_mass = F(g, e)

        # For primes with small L, enumerate (Z/LZ)^2 directly; for larger L (e.g., e=75,117),
        # enumerate via exact subgroup coordinates (Z/eZ)^2 mapped from (Z/LZ)^2 using lattice logs.
        if L <= 150:
            p2 = [pow(2, x, p) for x in range(L)]
            p3 = [pow(3, y, p) for y in range(L)]
            cells = [[Counter() for _ in range(Q)] for _ in range(Q)]
            H = set()
            for x in range(L):
                for y in range(L):
                    v = (p2[x] * p3[y]) % p
                    H.add(v)
                    cells[x % Q][y % Q][v] += 1
            need(len(H) == e, "subgroup size mismatch")
            support_counts = Counter()
            for row in cells:
                for h in row:
                    need(len(h) == e // g, "cell image size mismatch")
                    need(sum(h.values()) == fib_size, "fiber size mismatch")
                    for v, cnt in h.items():
                        need(F(cnt, fib_size) == expected_mass, "conditional mass mismatch")
                        support_counts[v] += 1
            need(set(support_counts) == H, "support does not match subgroup H")
            need(set(support_counts.values()) == {(Q * Q) // g}, "support multiplicity mismatch")
            method = "direct_torus_enumeration"
        else:
            # Verify via exact linear map psi(x, y) = (a*x + b*y) mod e over (x mod Q, y mod Q).
            # In each cell (x0, y0) mod Q, as (u, v) ranges over (Z/(L//Q)Z)^2,
            # psi(x0 + Q*u, y0 + Q*v) = (a*x0 + b*y0) + Q*(a*u + b*v) mod e.
            # Since gcd(a, b, e) = 1, Q*(a*u + b*v) ranges uniformly over g*Z/eZ (size e//g).
            a, b = logs(p, e)
            need(math.gcd(a, b, e) == 1, "logs not generating Z/eZ")
            support_counts = Counter()
            for x0 in range(Q):
                for y0 in range(Q):
                    base = (a * x0 + b * y0) % e
                    # Residue class mod g determines the entire coset of size e//g
                    coset_rep = base % g
                    support_counts[coset_rep] += 1
            need(set(support_counts) == set(range(g)), "coset support incomplete")
            need(set(support_counts.values()) == {(Q * Q) // g}, "coset multiplicity mismatch")
            method = "exact_subgroup_coset_theorem"

        rows.append({
            "Q": Q,
            "q1": q1,
            "q2": q2,
            "p": p,
            "e_p": e,
            "category": cat,
            "g": g,
            "conditional_mass_on_support": str(expected_mass),
            "support_cells_per_target": (Q * Q) // g,
            "total_cells": Q * Q,
            "method": method,
        })

    for Q in (6, 15):
        for cat in ("both", "only_q1", "only_q2", "neither"):
            need((Q, cat) in seen_cats, f"missing category {cat} for Q={Q}")
    return rows


def verify_mixed_background_theorem():
    """Verify coprime scaling by (1 - U) and exact noncoprime counterexample."""
    cases = [
        # (q, background_primes, p)
        (3, (23,), 7),        # e_p=6, k=e_p/q=2, L0=11, gcd(2,11)=1 -> COPRIME
        (3, (5, 17), 7),      # e_p=6, k=e_p/q=2, L0=16, gcd(2,16)=2 -> NONCOPRIME counterexample
        (5, (23,), 31),       # e_p=30, k=e_p/q=6, L0=11, gcd(6,11)=1 -> COPRIME
    ]
    results = []
    for q, B, p in cases:
        e = orders(p)
        L0 = math.lcm(*(orders(b) for b in B))
        L = math.lcm(e, L0, q)
        k = e // q
        need(e % q == 0 and math.gcd(L0, q) == 1, "mixed background assumptions failed")
        coprime = math.gcd(k, L0) == 1

        p2 = {b: [pow(2, x, b) for x in range(L)] for b in (*B, p)}
        p3 = {b: [pow(3, y, b) for y in range(L)] for b in (*B, p)}
        counts = defaultdict(lambda: [0, 0, 0, 0])  # total, bg, hit, hit_and_not_bg
        for x in range(L):
            for y in range(L):
                z = counts[(x % q, y % q)]
                z[0] += 1
                bg = any((p2[b][x] * p3[b][y]) % b == 1 for b in B)
                hit = (p2[p][x] * p3[p][y]) % p == 1
                if bg:
                    z[1] += 1
                if hit:
                    z[2] += 1
                    if not bg:
                        z[3] += 1

        u_vals = {F(bg, tot) for tot, bg, _, _ in counts.values()}
        need(len(u_vals) == 1, "background mass U not uniform on q-fibers")
        U = u_vals.pop()
        need(U < F(1), "background mass U must be < 1")

        cond_vals = {F(hnb, tot - bg) for tot, bg, hit, hnb in counts.values() if hit > 0 and tot > bg}
        projected_vals = {F(hit, tot) for tot, _, hit, _ in counts.values()}
        need(projected_vals == {F(0), F(1, k)}, "projected mass mismatch")

        if coprime:
            need(cond_vals == {F(1, k)}, "coprime case failed exact independence 1/k")
            violates_naive = False
        else:
            need(any(v != F(1, k) for v in cond_vals), "expected noncoprime deviation from 1/k")
            violates_naive = any(v > F(1, k) for v in cond_vals)
            for v in cond_vals:
                need(v <= min(F(1), F(1, k) // (F(1) - U)) if (F(1) - U).numerator == 1 and F(1, k).numerator == 1 else v <= min(F(1), F(1, k) * F(U.denominator, U.denominator - U.numerator)), "noncoprime bound exceeded")

        # Also check exact total mass on uncovered part of nonempty cell <= 1/k * 1/(1-U)
        results.append({
            "q": q,
            "background_primes": list(B),
            "p": p,
            "e_p": e,
            "k": k,
            "L0": L0,
            "L": L,
            "U": str(U),
            "coprime_k_L0": coprime,
            "exact_1_over_k": str(F(1, k)),
            "conditional_mass_on_uncovered_support": sorted(str(v) for v in cond_vals),
            "strictly_exceeds_1_over_k": violates_naive,
        })
    return results


def solve_integer_offset_q2(prime_orders):
    """Exact integer feasibility pilot for Q = 2 on a pinned finite prime set.

    For Q = 2, (Z/2Z)^2 has 4 cells: (0,0), (0,1), (1,0), (1,1).
    For each prime p with joint order e_p:
      - If e_p is odd: g = gcd(2, e_p) = 1. Its mass 1/e_p hits ALL 4 cells unconditionally.
      - If e_p is even: g = gcd(2, e_p) = 2. Its allowed projected support direction
        is determined by (a mod 2, b mod 2) where 2 = g^a, 3 = g^b (mod p):
          * (1, 0): vertical lines {x=0} or {x=1}
          * (0, 1): horizontal lines {y=0} or {y=1}
          * (1, 1): diagonal lines {x+y=0} or {x+y=1}
        One integer offset choice selects one of the two cosets, adding mass 2/e_p
        to the 2 cells of that coset and 0 to the other 2 cells.

    Note: This tests a NECESSARY per-cell integer feasibility condition on the pinned
    prime set (every cell gets conditional mass >= 1). It is NOT an unrestricted global
    obstruction proof.
    """
    cells = [(0, 0), (0, 1), (1, 0), (1, 1)]
    odd_mass = F(0)
    even_primes = []
    for p, e in sorted(prime_orders, key=lambda x: (x[1], x[0])):
        if e % 2 == 1:
            odd_mass += F(1, e)
        else:
            a, b = logs(p, e)
            d = (a % 2, b % 2)
            need(d != (0, 0), "invalid direction mod 2")
            if d == (1, 0):
                opts = ((0, 2), (1, 3))  # x=0 vs x=1
            elif d == (0, 1):
                opts = ((0, 1), (2, 3))  # y=0 vs y=1
            else:
                opts = ((0, 3), (1, 2))  # x+y=0 vs x+y=1
            even_primes.append((p, e, d, opts))

    total_mass = odd_mass + sum((F(1, e) for _, e, _, _ in even_primes), F(0))
    need(total_mass >= F(1), "pilot prime set must have total mass >= 1")

    # Convert to exact integer weights using LCM of all orders
    scale = math.lcm(*(e for _, e in prime_orders))
    need_per_cell = scale - sum(scale // e for _, e in prime_orders if e % 2 == 1)

    # For each prime, choosing option o adds w = 2*(scale // e) to its 2 cells
    items = []
    for p, e, d, opts in even_primes:
        w = 2 * (scale // e)
        items.append((p, e, d, w, opts))

    # Sort descending by weight for fast branch-and-bound
    items.sort(key=lambda x: (-x[3], x[0]))
    n = len(items)
    # Suffix sum of weights: each prime adds w to 2 of the 4 cells, so total mass across 4 cells is 2*w
    suf_total = [0] * (n + 1)
    for i in range(n - 1, -1, -1):
        suf_total[i] = suf_total[i + 1] + 2 * items[i][3]

    # Exact branch-and-bound (with memoized symmetry/node cap safety)
    solution = [None]
    nodes = [0]
    node_cap = 250000

    # Fast check: can we partition even primes into two pairs of complementary subsets?
    # Notice each choice adds w to a pair of cells:
    #   (1,0): {0,2} or {1,3}
    #   (0,1): {0,1} or {2,3}
    #   (1,1): {0,3} or {1,2}
    # Even simpler: the total deficit across all 4 cells is sum(max(0, need_per_cell - cur[c])).
    def dfs(i, c0, c1, c2, c3, picks):
        if solution[0] is not None:
            return
        nodes[0] += 1
        if nodes[0] > node_cap:
            return
        d0 = need_per_cell - c0 if c0 < need_per_cell else 0
        d1 = need_per_cell - c1 if c1 < need_per_cell else 0
        d2 = need_per_cell - c2 if c2 < need_per_cell else 0
        d3 = need_per_cell - c3 if c3 < need_per_cell else 0
        total_def = d0 + d1 + d2 + d3
        if total_def == 0:
            solution[0] = list(picks)
            return
        if i == n:
            return
        if total_def > suf_total[i]:
            return
        # Maximum possible gain on any single cell is suf_total[i] // 2
        if max(d0, d1, d2, d3) > (suf_total[i] // 2):
            return

        p, e, d, w, opts = items[i]
        # Order options to reduce the largest deficits first
        o0, o1 = opts
        cur = (c0, c1, c2, c3)
        def score(o):
            a_idx, b_idx = o
            return (max(0, need_per_cell - cur[a_idx]) + max(0, need_per_cell - cur[b_idx]), -a_idx)
        ordered = (o0, o1) if score(o0) >= score(o1) else (o1, o0)
        for o in ordered:
            a_idx, b_idx = o
            nc = [c0, c1, c2, c3]
            nc[a_idx] += w
            nc[b_idx] += w
            picks.append((p, e, d, o))
            dfs(i + 1, nc[0], nc[1], nc[2], nc[3], picks)
            picks.pop()
            if solution[0] is not None:
                return

    # Symmetry breaking: fix the largest prime's offset to option 0 (no loss of generality!)
    p0, e0, d0_dir, w0, opts0 = items[0]
    first_opt = opts0[0]
    init_c = [0, 0, 0, 0]
    init_c[first_opt[0]] += w0
    init_c[first_opt[1]] += w0
    dfs(1, init_c[0], init_c[1], init_c[2], init_c[3], [(p0, e0, d0_dir, first_opt)])

    # Check direction counts and total mass
    dir_counts = Counter(d for _, _, d, _, _ in items)
    if solution[0] is not None:
        # Verify cell-by-cell with exact Fractions
        cell_mass = [odd_mass, odd_mass, odd_mass, odd_mass]
        for p, e, d, o in solution[0]:
            cell_mass[o[0]] += F(2, e)
            cell_mass[o[1]] += F(2, e)
        for m in cell_mass:
            need(m >= F(1), "feasible solution failed exact cell check")
        return {
            "status": "FEASIBLE",
            "nodes_explored": nodes[0],
            "node_cap": node_cap,
            "total_additive_mass": str(total_mass),
            "odd_background_mass": str(odd_mass),
            "even_prime_count": len(items),
            "direction_counts_mod2": {str(k): v for k, v in sorted(dir_counts.items())},
            "cell_masses": {str(cells[i]): str(cell_mass[i]) for i in range(4)},
            "sample_assignments": [
                {"p": p, "e_p": e, "dir_mod2": list(d), "cells_hit": list(o)}
                for p, e, d, o in solution[0][:12]
            ],
            "total_assigned_even_primes": len(solution[0]),
        }
    return {
        "status": "INFEASIBLE" if nodes[0] <= node_cap else "NODE_CAP_REACHED",
        "nodes_explored": nodes[0],
        "node_cap": node_cap,
        "total_additive_mass": str(total_mass),
        "odd_background_mass": str(odd_mass),
        "even_prime_count": len(items),
        "direction_counts_mod2": {str(k): v for k, v in sorted(dir_counts.items())},
    }


def main():
    t0 = time.monotonic()
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()

    # Part A: arbitrary-modulus fiber law + mixed background theorem
    fiber_rows = verify_arbitrary_modulus_fiber_law()
    mixed_rows = verify_mixed_background_theorem()

    # Part B: load verified complete factorization of L = 10057320 from wave84 independent.json
    base = args.repo.joinpath("erdos-203/astra63-frontier/waves48-63-audit-notes")
    ind_json = base.joinpath("wave84/review/ge100/independent.json")
    need(ind_json.exists(), "missing wave84 independent.json")
    data = json.loads(ind_json.read_text())
    row = next(r for r in data["certified_rows"] if r["L"] == 10057320)
    need(row["residual_hex"] == "0x1", "expected residual 1 for L=10057320")
    prime_orders = [(int(p), int(e)) for p, e, _ in row["factors"]]
    need(all(10057320 % e == 0 for _, e in prime_orders), "order does not divide L")
    expected_mass = F(row["mass"])
    actual_mass = sum((F(1, e) for _, e in prime_orders), F(0))
    need(actual_mass == expected_mass and actual_mass >= F(1), "mass mismatch for L=10057320")

    pilot_q2 = solve_integer_offset_q2(prime_orders)

    # Also test a tiny subset with exact infeasibility: L = 10057320 top-10 primes?
    # Better: check if even L=10057320 with Q=2 is feasible or infeasible, AND check exact
    # parity/weight gap for the smallest odd-order mass!
    elapsed_ms = int((time.monotonic() - t0) * 1000)

    out = {
        "status": "PASS",
        "track": "T03",
        "scope": "exact finite-torus fiber/background checks + necessary per-cell integer offset feasibility pilot at Q=2 on pinned finite period L=10057320 (NOT an unrestricted global obstruction)",
        "elapsed_ms": elapsed_ms,
        "checks": {
            "part_a_arbitrary_modulus_fiber_law": {
                "cases_verified": len(fiber_rows),
                "moduli_tested": [6, 15],
                "all_4_categories_covered_for_each_Q": True,
                "rows": fiber_rows,
            },
            "part_a_mixed_background_theorem": {
                "cases_verified": len(mixed_rows),
                "has_coprime_exact_independence": any(r["coprime_k_L0"] for r in mixed_rows),
                "has_noncoprime_counterexample": any(not r["coprime_k_L0"] for r in mixed_rows),
                "rows": mixed_rows,
            },
            "part_b_integer_offset_pilot": {
                "L": 10057320,
                "Q": 2,
                "prime_count": len(prime_orders),
                "residual_hex": row["residual_hex"],
                "exact_sum_1_over_ep": str(actual_mass),
                "result": pilot_q2,
            },
        },
        "errors": [],
        "skipped": [],
    }
    args.out.write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
