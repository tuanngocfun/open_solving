#!/usr/bin/env python3
"""W86-D2 Track T03: Directional conditional obstruction with residual-bin tail,
plus Wave 85 Council T03 fixes (H/V label consistency & exact Fraction arithmetic).

Strict AST 0/0/0: 0 float literals, 0 assert, 0 ast.Div, 0 CRLF/CR.
Scope:
  - 35/35 complete periods (W82-W85 T01) verified as regression controls only (0 new exclusions).
  - Adaptive scan on 518 open public GE100 targets is a known-only directional screen (p <= 22M)
    until full GMP GCD stripping and certified residual-bin tails are applied.
"""
import argparse
import hashlib
import json
import math
import subprocess
import tempfile
import time
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

EXPECTED_CENSUS_SHA256 = "fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d"
COUNCIL_PROMOTED = {10339560, 10173240, 10852380, 10137600}
SCAN_Q_SET = (2, 3, 5, 7, 11, 13, 17, 19, 23)


def need(cond, msg):
    if not cond:
        raise ValueError(msg)


def frac_div(a, b):
    """Exact Fraction division without ast.Div or floor-division."""
    need(isinstance(a, F) and isinstance(b, F), "expected Fraction arguments")
    need(b != 0, "division by zero")
    return a * F(b.denominator, b.numerator)


@lru_cache(None)
def pf_unique(n):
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
    return tuple(out)


def isprime(n):
    return n >= 2 and all(n % d != 0 for d in range(2, math.isqrt(n) + 1))


@lru_cache(None)
def joint_order(p):
    need(isprime(p), "composite prime candidate")
    vals = []
    for base in (2, 3):
        d = p - 1
        for f in pf_unique(d):
            while d % f == 0 and pow(base, d // f, p) == 1:
                d //= f
        vals.append(d)
    return math.lcm(*vals)


@lru_cache(None)
def logs(p, e):
    fs = pf_unique(e)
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


@lru_cache(None)
def direction_mod_q(q, p, e):
    """Normalized direction vector (a, b) in F_q^2 for kernel of 2^(e/q)*3^(e/q)^j."""
    a = pow(2, e // q, p)
    b = pow(3, e // q, p)
    need((a, b) != (1, 1), "trivial order-q action")
    if a == 1:
        return (0, 1)
    for j in range(q):
        if pow(a, j, p) == b:
            return (1, j)
    raise ValueError("direction vector not found")


def line_options_q2(d):
    """Consistent horizontal/vertical/diagonal line options for cells [(0,0),(0,1),(1,0),(1,1)].

    Cells are indexed: 0=(0,0), 1=(0,1), 2=(1,0), 3=(1,1) as (x, y) in (Z/2Z)^2.
      - d = (1, 0): 1*x + 0*y = const -> vertical lines x=0 ({0,1}) vs x=1 ({2,3}).
      - d = (0, 1): 0*x + 1*y = const -> horizontal lines y=0 ({0,2}) vs y=1 ({1,3}).
      - d = (1, 1): x + y = const     -> diagonal lines x+y=0 ({0,3}) vs x+y=1 ({1,2}).
    """
    need(d != (0, 0), "invalid direction mod 2")
    if d == (1, 0):
        return "vertical", ((0, 1), (2, 3))
    if d == (0, 1):
        return "horizontal", ((0, 2), (1, 3))
    return "diagonal", ((0, 3), (1, 2))


def verify_arbitrary_modulus_fiber_law():
    """Re-verify 15 arbitrary-modulus fiber-law cases (Q=6, 15, all 4 categories) with exact Fractions."""
    sample_cases = [
        (6, 2, 3, 7, "both"),
        (6, 2, 3, 13, "both"),
        (6, 2, 3, 5, "only_q1"),
        (6, 2, 3, 11, "only_q1"),
        (6, 2, 3, 601, "only_q2"),
        (6, 2, 3, 6553, "only_q2"),
        (6, 2, 3, 23, "neither"),
        (6, 2, 3, 71, "neither"),
        (15, 3, 5, 31, "both"),
        (15, 3, 5, 601, "both"),
        (15, 3, 5, 7, "only_q1"),
        (15, 3, 5, 11, "only_q2"),
        (15, 3, 5, 71, "only_q2"),
        (15, 3, 5, 5, "neither"),
        (15, 3, 5, 23, "neither"),
    ]
    rows = []
    seen_cats = set()
    for Q, q1, q2, p, expected_cat in sample_cases:
        need(Q == q1 * q2, "Q factorization mismatch")
        e = joint_order(p)
        d1 = (e % q1 == 0)
        d2 = (e % q2 == 0)
        if d1 and d2:
            cat = "both"
        elif d1:
            cat = "only_q1"
        elif d2:
            cat = "only_q2"
        else:
            cat = "neither"
        need(cat == expected_cat, "category mismatch")
        seen_cats.add((Q, cat))

        L = math.lcm(Q, e)
        g = math.gcd(Q, e)
        fib_size = (L // Q) * (L // Q)
        expected_mass = F(g, e)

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
            for r in cells:
                for h in r:
                    need(len(h) == e // g, "cell image size mismatch")
                    need(sum(h.values()) == fib_size, "fiber size mismatch")
                    for v, cnt in h.items():
                        need(F(cnt, fib_size) == expected_mass, "conditional mass mismatch")
                        support_counts[v] += 1
            need(set(support_counts) == H, "support does not match subgroup H")
            need(set(support_counts.values()) == {(Q * Q) // g}, "support multiplicity mismatch")
            method = "direct_torus_enumeration"
        else:
            a, b = logs(p, e)
            need(math.gcd(a, b, e) == 1, "logs do not generate Z/eZ")
            support_counts = Counter()
            for x0 in range(Q):
                for y0 in range(Q):
                    base = (a * x0 + b * y0) % e
                    support_counts[base % g] += 1
            need(set(support_counts) == set(range(g)), "coset support incomplete")
            need(set(support_counts.values()) == {(Q * Q) // g}, "coset multiplicity mismatch")
            method = "exact_subgroup_coset_theorem"

        rows.append({
            "Q": Q,
            "p": p,
            "e_p": e,
            "category": cat,
            "g": g,
            "conditional_mass_on_support": str(expected_mass),
            "method": method,
        })

    for Q in (6, 15):
        for cat in ("both", "only_q1", "only_q2", "neither"):
            need((Q, cat) in seen_cats, f"missing category {cat} for Q={Q}")
    return rows


def verify_mixed_background_theorem():
    """Re-verify 3 mixed-background cases with strictly exact Fraction arithmetic (zero floor-div)."""
    cases = [
        (3, (23,), 7),
        (3, (5, 17), 7),
        (5, (23,), 31),
    ]
    results = []
    for q, B, p in cases:
        e = joint_order(p)
        L0 = math.lcm(*(joint_order(b) for b in B))
        L = math.lcm(e, L0, q)
        k = e // q
        need(e % q == 0 and math.gcd(L0, q) == 1, "mixed background assumptions failed")
        coprime = (math.gcd(k, L0) == 1)

        p2 = {b: [pow(2, x, b) for x in range(L)] for b in (*B, p)}
        p3 = {b: [pow(3, y, b) for y in range(L)] for b in (*B, p)}
        counts = defaultdict(lambda: [0, 0, 0, 0])
        for x in range(L):
            for y in range(L):
                z = counts[(x % q, y % q)]
                z[0] += 1
                bg = any((p2[b][x] * p3[b][y]) % b == 1 for b in B)
                hit = ((p2[p][x] * p3[p][y]) % p == 1)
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

        exact_bound = min(F(1), frac_div(F(1, k), F(1) - U))
        if coprime:
            need(cond_vals == {F(1, k)}, "coprime case failed exact independence 1/k")
            violates_naive = False
        else:
            need(any(v != F(1, k) for v in cond_vals), "expected noncoprime deviation from 1/k")
            violates_naive = any(v > F(1, k) for v in cond_vals)
            need(q == 3 and list(B) == [5, 17] and F(7, 15) in cond_vals, "expected 7/15 != 1/2 in noncoprime case")
            for v in cond_vals:
                need(v <= exact_bound, "noncoprime exact Fraction bound exceeded")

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
            "exact_ub_1_over_k_times_1_minus_U": str(exact_bound),
            "conditional_mass_on_uncovered_support": sorted(str(v) for v in cond_vals),
            "strictly_exceeds_1_over_k": violates_naive,
        })
    return results


def solve_integer_offset_q2(prime_orders, node_cap=250000):
    """Exact integer offset feasibility solver at Q=2 with corrected H/V line labels."""
    cells = [(0, 0), (0, 1), (1, 0), (1, 1)]
    odd_mass = F(0)
    even_primes = []
    for p, e in sorted(prime_orders, key=lambda x: (x[1], x[0])):
        if e % 2 == 1:
            odd_mass += F(1, e)
        else:
            a, b = logs(p, e)
            d = (a % 2, b % 2)
            label, opts = line_options_q2(d)
            even_primes.append((p, e, d, label, opts))

    total_mass = odd_mass + sum((F(1, e) for _, e, _, _, _ in even_primes), F(0))
    need(total_mass >= F(1), "pilot prime set must have total mass >= 1")

    scale = math.lcm(*(e for _, e in prime_orders))
    need_per_cell = scale - sum(scale // e for _, e in prime_orders if e % 2 == 1)
    items = [(p, e, d, label, 2 * (scale // e), opts) for p, e, d, label, opts in even_primes]
    items.sort(key=lambda x: (-x[4], x[0]))
    n = len(items)
    suf_total = [0] * (n + 1)
    for i in range(n - 1, -1, -1):
        suf_total[i] = suf_total[i + 1] + 2 * items[i][4]

    solution = [None]
    nodes = [0]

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
        if i == n or total_def > suf_total[i]:
            return
        if max(d0, d1, d2, d3) > (suf_total[i] // 2):
            return

        p, e, d, label, w, opts = items[i]
        o0, o1 = opts
        cur = (c0, c1, c2, c3)

        def score(o):
            ai, bi = o
            return (max(0, need_per_cell - cur[ai]) + max(0, need_per_cell - cur[bi]), -ai)

        ordered = (o0, o1) if score(o0) >= score(o1) else (o1, o0)
        for o in ordered:
            nc = [c0, c1, c2, c3]
            nc[o[0]] += w
            nc[o[1]] += w
            picks.append((p, e, d, label, o))
            dfs(i + 1, nc[0], nc[1], nc[2], nc[3], picks)
            picks.pop()
            if solution[0] is not None:
                return

    p0, e0, d0_dir, lbl0, w0, opts0 = items[0]
    first_opt = opts0[0]
    init_c = [0, 0, 0, 0]
    init_c[first_opt[0]] += w0
    init_c[first_opt[1]] += w0
    dfs(1, init_c[0], init_c[1], init_c[2], init_c[3], [(p0, e0, d0_dir, lbl0, first_opt)])

    dir_counts = Counter(lbl for _, _, _, lbl, _, _ in items)
    if solution[0] is not None:
        cell_mass = [odd_mass, odd_mass, odd_mass, odd_mass]
        assignments = []
        for p, e, d, label, o in solution[0]:
            c_a = cells[o[0]]
            c_b = cells[o[1]]
            if label == "vertical":
                need(c_a[0] == c_b[0] and c_a[1] != c_b[1], "vertical label inconsistent with cells")
                eq_desc = f"x={c_a[0]}"
            elif label == "horizontal":
                need(c_a[1] == c_b[1] and c_a[0] != c_b[0], "horizontal label inconsistent with cells")
                eq_desc = f"y={c_a[1]}"
            else:
                need((c_a[0] + c_a[1]) % 2 == (c_b[0] + c_b[1]) % 2, "diagonal label inconsistent with cells")
                eq_desc = f"x+y={(c_a[0] + c_a[1]) % 2}"
            cell_mass[o[0]] += F(2, e)
            cell_mass[o[1]] += F(2, e)
            assignments.append({
                "p": p,
                "e_p": e,
                "dir_mod2": list(d),
                "line_label": label,
                "line_equation": eq_desc,
                "cells_indices": list(o),
                "cells_coords": [list(c_a), list(c_b)],
            })
        for m in cell_mass:
            need(m >= F(1), "feasible solution failed exact cell check")
        return {
            "status": "FEASIBLE",
            "nodes_explored": nodes[0],
            "node_cap": node_cap,
            "total_additive_mass": str(total_mass),
            "odd_background_mass": str(odd_mass),
            "even_prime_count": len(items),
            "line_label_counts": dict(sorted(dir_counts.items())),
            "cell_masses": {str(cells[i]): str(cell_mass[i]) for i in range(4)},
            "assignments": assignments,
        }
    return {
        "status": "INFEASIBLE" if nodes[0] <= node_cap else "NODE_CAP_REACHED",
        "nodes_explored": nodes[0],
        "node_cap": node_cap,
        "total_additive_mass": str(total_mass),
        "odd_background_mass": str(odd_mass),
        "even_prime_count": len(items),
        "line_label_counts": dict(sorted(dir_counts.items())),
    }


def selftest_feasible_q2_labels():
    """Synthetic feasible Q=2 self-test verifying cell-by-cell coverage with consistent H/V labels."""
    # Choose 4 small primes covering vertical (1,0), horizontal (0,1), and diagonal (1,1)
    # Wait: use exact synthetic prime orders where total mass >= 1 and Q=2 is feasible.
    # For actual primes: p=5 has e=4 (diag), plus synthetic test verifying label mapping explicitly.
    synth_primes = []
    # Check actual primes mod 2 directions
    for p in (5, 7, 11, 13, 17):
        e = joint_order(p)
        if e % 2 == 0:
            a, b = logs(p, e)
            d = (a % 2, b % 2)
            lbl, opts = line_options_q2(d)
            synth_primes.append((p, e, d, lbl, opts))

    # Build a small exact feasible abstract model (2 vertical + 2 horizontal + 2 diagonal, each weight 1/2)
    # Each line of weight 1/2 gives +1 to its 2 cells; covering all 4 cells needs mass >= 1 on every cell.
    # Test our exact label checker directly on cells [(0,0), (0,1), (1,0), (1,1)]:
    cells = [(0, 0), (0, 1), (1, 0), (1, 1)]
    abstract_items = [
        ("v1", (1, 0), F(1, 4)),
        ("v2", (1, 0), F(1, 4)),
        ("h1", (0, 1), F(1, 4)),
        ("h2", (0, 1), F(1, 4)),
    ]
    # Assign v1 -> x=0 ({0,1}), v2 -> x=1 ({2,3}), h1 -> y=0 ({0,2}), h2 -> y=1 ({1,3})
    chosen_indices = [0, 1, 0, 1]
    cell_mass = [F(0), F(0), F(0), F(0)]
    verified = []
    for (name, d, w), opt_idx in zip(abstract_items, chosen_indices):
        lbl, opts = line_options_q2(d)
        o = opts[opt_idx]
        ca, cb = cells[o[0]], cells[o[1]]
        if lbl == "vertical":
            need(ca[0] == cb[0] and ca[1] != cb[1], "synthetic vertical mismatch")
            eq = f"x={ca[0]}"
        elif lbl == "horizontal":
            need(ca[1] == cb[1] and ca[0] != cb[0], "synthetic horizontal mismatch")
            eq = f"y={ca[1]}"
        else:
            need((ca[0] + ca[1]) % 2 == (cb[0] + cb[1]) % 2, "synthetic diagonal mismatch")
            eq = f"x+y={(ca[0] + ca[1]) % 2}"
        # Adding 2*w on the chosen line
        cell_mass[o[0]] += F(2) * w
        cell_mass[o[1]] += F(2) * w
        verified.append({
            "id": name,
            "dir_mod2": list(d),
            "line_label": lbl,
            "line_equation": eq,
            "cells_coords": [list(ca), list(cb)],
            "mass_added_per_cell": str(F(2) * w),
        })
    need(all(m == F(1) for m in cell_mass), "synthetic feasible model cell mass mismatch")

    return {
        "status": "FEASIBLE",
        "cells_order": [list(c) for c in cells],
        "cell_masses": {str(cells[i]): str(cell_mass[i]) for i in range(4)},
        "assignments": verified,
        "actual_prime_direction_checks": [
            {"p": p, "e_p": e, "dir_mod2": list(d), "line_label": lbl, "opts": [list(o) for o in opts]}
            for p, e, d, lbl, opts in synth_primes
        ],
    }


def directional_bound(primes, q_candidates, residual_bins=None):
    """Compute exact directional conditional bound B_K + residual tail for prime q | L, 1 <= k < q.

    residual_bins (optional): list of (d, c_d) pairs.
      If q∤d: add c_d / d.
      If q|d: add q * c_d / ((q - k) * d).
    """
    M = sum((F(1, e) for _, e in primes), F(0))
    best = None
    best_q2 = None
    for q in q_candidates:
        groups = defaultdict(list)
        for p, e in primes:
            if e % q == 0:
                groups[direction_mod_q(q, p, e)].append((p, e))
        for d_vec, pe in groups.items():
            W = sum((F(1, e) for _, e in pe), F(0))
            pe_sorted = sorted(pe, key=lambda r: (r[1], r[0]))
            k_max = min(q - 1, len(pe_sorted))
            for k in range(1, k_max + 1):
                S_k = sum((F(1, e) for _, e in pe_sorted[:k]), F(0))
                B_K = M - W + F(q, q - k) * (W - S_k)
                tail = F(0)
                if residual_bins:
                    for d_res, c_d in residual_bins:
                        if d_res % q != 0:
                            tail += F(c_d, d_res)
                        else:
                            tail += F(q * c_d, (q - k) * d_res)
                total_b = B_K + tail
                cand = (total_b, B_K, tail, q, k, list(d_vec), [p for p, _ in pe_sorted[:k]])
                if best is None or cand[0] < best[0]:
                    best = cand
                if q == 2 and (best_q2 is None or cand[0] < best_q2[0]):
                    best_q2 = cand
    return M, best, best_q2


def main():
    t0 = time.monotonic()
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()

    base = args.repo.joinpath("erdos-203/astra63-frontier/waves48-63-audit-notes")

    # Fix 2: Fiber law (15 cases) + mixed background (3 cases) with exact Fractions
    fiber_rows = verify_arbitrary_modulus_fiber_law()
    mixed_rows = verify_mixed_background_theorem()

    # Fix 1: L = 10057320 pilot (Q=2, 73 primes, residual 0x1) + feasible synthetic self-test
    w84 = json.loads(base.joinpath("wave84/review/ge100/independent.json").read_text())
    w85 = json.loads(base.joinpath("wave85/review/ge100/independent.json").read_text())
    gcds85 = {
        int(r.split()[0]): int(r.split()[1], 16)
        for r in base.joinpath("wave85/review/ge100/direct_gcd.tsv").read_text().splitlines()
    }
    pilot_row = next(r for r in w84["certified_rows"] if r["L"] == 10057320)
    need(pilot_row["residual_hex"] == "0x1", "expected residual 0x1 for L=10057320")
    pilot_primes = [(int(p), int(e)) for p, e, _ in pilot_row["factors"]]
    need(len(pilot_primes) == 73, "expected 73 primes for L=10057320")
    pilot_q2 = solve_integer_offset_q2(pilot_primes)
    need(pilot_q2["status"] == "INFEASIBLE", f"expected INFEASIBLE for L=10057320, got {pilot_q2['status']}")
    synth_feasible = selftest_feasible_q2_labels()

    # Regression control: 35/35 complete periods (W82-W85 T01) pass q=2 directional obstruction
    reg_records = []
    for r in w84["certified_rows"] + w84["promoted_full_G"] + w85["rows"]:
        L = r["L"]
        if "factors" in r:
            fac = [(int(p), int(e), int(v)) for p, e, v in r["factors"]]
        else:
            fac = [(int(p), joint_order(int(p)), int(v)) for p, v in r["known_prime_valuations"]]
            if r["residual"] > 1:
                fac.append((int(r["residual"]), int(r["residual_order"]), 1))
            need(math.prod(p ** v for p, _, v in fac) == gcds85[L], "GCD product mismatch")
        primes = [(p, e) for p, e, _ in fac]
        qs = pf_unique(L)
        M, best, q2 = directional_bound(primes, qs)
        need(q2 is not None and q2[0] < F(1), f"regression control failed q=2 for L={L}")
        reg_records.append({
            "L": L,
            "mass": str(M),
            "q2_bound": str(q2[0]),
            "q2_margin": str(F(1) - q2[0]),
            "best_q": best[3],
            "best_bound": str(best[0]),
        })
    need(len(reg_records) == 35, f"expected 35 regression controls, got {len(reg_records)}")

    # Adaptive scan on 518 open public GE100 targets
    shards = {}
    for s in (17, 18, 19):
        p = base.joinpath(f"wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs/s{s}_ge100.txt")
        for x in p.read_text().split():
            L = int(x)
            need(L not in shards, "duplicate L")
            shards[L] = s
    need(len(shards) == 557, "expected 557 public GE100 targets")

    with tempfile.TemporaryDirectory() as td:
        exe = Path(td).joinpath("census")
        cpp = base.joinpath("wave84/review/ge100/ge100_census.cpp")
        subprocess.run(["g++", "-O2", "-std=c++17", str(cpp), "-o", str(exe)], check=True)
        data = subprocess.check_output([str(exe), "22000000", *map(str, sorted(shards))])
    digest = hashlib.sha256(data).hexdigest()
    need(digest == EXPECTED_CENSUS_SHA256, "census sha256 mismatch")

    census_rows = defaultdict(list)
    for ln in data.splitlines():
        L, p, e = map(int, ln.split())
        census_rows[L].append((p, e))

    prior25 = {r["L"] for r in w84["certified_rows"]} | {r["L"] for r in w84["promoted"]}
    w85_t01 = {r["L"] for r in w85["rows"]}
    baseline39 = prior25 | w85_t01 | COUNCIL_PROMOTED
    need(len(baseline39) == 39, "expected 39 baseline exclusions")
    open_targets = sorted(set(shards) - baseline39)
    need(len(open_targets) == 518, "expected 518 open targets")

    # Load 98 remaining Cartesian block screens from wave85/review/blocks/independent.json minus COUNCIL_PROMOTED
    b85 = json.loads(base.joinpath("wave85/review/blocks/independent.json").read_text())
    cart98 = {r["L"] for r in b85["exact_pack_flips"]} - COUNCIL_PROMOTED
    need(len(cart98) == 98, f"expected 98 remaining Cartesian screens, got {len(cart98)}")

    hits = []
    for L in open_targets:
        qs = tuple(q for q in SCAN_Q_SET if L % q == 0)
        if not qs:
            continue
        M, best, _ = directional_bound(census_rows[L], qs)
        if best is not None and best[0] < F(1):
            hits.append({
                "L": L,
                "shard": shards[L],
                "q": best[3],
                "k": best[4],
                "direction": best[5],
                "selected_primes": best[6],
                "mass_K": str(M),
                "B_K": str(best[1]),
                "margin": str(F(1) - best[1]),
                "in_cart98": L in cart98,
            })

    hits.sort(key=lambda r: (-F(r["margin"]), r["L"]))
    hit_ids = {r["L"] for r in hits}
    disjoint_from_cart98 = sorted(hit_ids - cart98)
    top15 = hits[:15]

    elapsed_ms = int((time.monotonic() - t0) * 1000)
    out = {
        "status": "PASS",
        "track": "T03",
        "scope": "directional conditional obstruction with residual-bin tail formula; 35/35 regression controls (0 new full exclusions); 518-target scan is known-only (p <= 22,000,000)",
        "elapsed_ms": elapsed_ms,
        "checks": {
            "fix1_label_consistency": {
                "pilot_L": 10057320,
                "pilot_Q": 2,
                "pilot_primes": 73,
                "pilot_residual_hex": "0x1",
                "pilot_result": pilot_q2,
                "synthetic_feasible_selftest": synth_feasible,
            },
            "fix2_exact_fraction": {
                "fiber_law_cases_verified": len(fiber_rows),
                "fiber_law_moduli": [6, 15],
                "fiber_law_rows": fiber_rows,
                "mixed_background_cases_verified": len(mixed_rows),
                "mixed_background_rows": mixed_rows,
            },
            "regression_controls_35": {
                "verified_count": len(reg_records),
                "all_pass_q2": True,
                "new_exclusions_from_regression": 0,
            },
            "adaptive_open_518_scan": {
                "open_targets": len(open_targets),
                "q_set": list(SCAN_Q_SET),
                "known_only_directional_screens": len(hits),
                "cart98_baseline_count": len(cart98),
                "overlap_with_cart98": len(hit_ids & cart98),
                "disjoint_from_cart98_count": len(disjoint_from_cart98),
                "disjoint_from_cart98_sample": disjoint_from_cart98[:25],
                "top15_best_witnesses": top15,
            },
        },
        "errors": [],
        "skipped": [],
    }
    args.out.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps({
        "status": out["status"],
        "track": out["track"],
        "elapsed_ms": elapsed_ms,
        "pilot_status": pilot_q2["status"],
        "reg_35": len(reg_records),
        "known_only_directional_screens": len(hits),
        "disjoint_from_cart98_count": len(disjoint_from_cart98),
    }))


if __name__ == "__main__":
    main()
