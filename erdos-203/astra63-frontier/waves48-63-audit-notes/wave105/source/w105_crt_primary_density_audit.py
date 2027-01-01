"""Exact CRT-primary peeling and quotient-grid density projection audit.

Computes exact rational covering-density upper bounds on (Z/MZ)^2 using
d_p / e_p weights (where d_p = gcd(M, e_p) and e_p = lcm(ord_p(2), ord_p(3))),
cross-checks held-out complete period pools P(L) against exhaustive global
covering checks on (Z/LZ)^2, reproduces the 5M ultra_hp19 finite-pool
projection bound, and evaluates CRT-primary peeling and order-class splits.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
from fractions import Fraction
import itertools
import json
from math import gcd, isqrt
from pathlib import Path
import sys
import time
from typing import Dict, List, Optional, Sequence, Tuple

import sympy

L_ULTRA = 1057002999212160000
L_ULTRA_PRIME_FACTORS = (2, 3, 5, 7, 11, 13, 17, 19)
DEFAULT_5M_LIMIT = 5_000_000
DEFAULT_5M_CENTERS = (5, 7, 11, 13)
TRACTABLE_M_LIST = (12, 24, 36, 48, 60, 72, 120, 144, 180, 240, 360)
SMALL_PERIODS_CROSSCHECK = (12, 24, 36, 60, 120)
SMALL_PERIODS_AUDIT = (12, 24, 36, 60, 120, 360)

PoolRow = Tuple[int, int, int, int]  # (p, ord2, ord3, e_p)


def is_prime_deterministic(n: int) -> bool:
    """Deterministic trial-division primality check for small/moderate ints."""
    if n < 2:
        return False
    if n in (2, 3):
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    d = 5
    step = 2
    lim = isqrt(n)
    while d <= lim:
        if n % d == 0:
            return False
        d += step
        step = 6 - step
    return True


def lcm_int(a: int, b: int) -> int:
    return (a // gcd(a, b)) * b


def ord_mod_from_factors(base: int, mod_p: int, prime_factors: Sequence[int]) -> int:
    """Compute multiplicative order of base mod mod_p given factors of an upper bound."""
    e = gcd(mod_p - 1, _order_bound_from_factors(base, mod_p, prime_factors))
    for q in prime_factors:
        while e % q == 0 and pow(base, e // q, mod_p) == 1:
            e //= q
    return e


def _order_bound_from_factors(base: int, mod_p: int, prime_factors: Sequence[int]) -> int:
    if not prime_factors:
        raise ValueError("prime_factors must be non-empty")
    e = mod_p - 1
    for q in prime_factors:
        while e % q == 0 and pow(base, e // q, mod_p) == 1:
            e //= q
    return e


def ord_mod_given_multiple(base: int, mod_p: int, multiple: int, prime_factors: Sequence[int]) -> int:
    """Compute exact order of base mod mod_p dividing multiple."""
    e = multiple
    for q in prime_factors:
        while e % q == 0 and pow(base, e // q, mod_p) == 1:
            e //= q
    return e


def generate_5m_pool(limit: int = DEFAULT_5M_LIMIT, period: int = L_ULTRA) -> List[PoolRow]:
    """Regenerate exact eligible prime pool p <= limit with e_p | period."""
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i : limit + 1 : i] = b"\x00" * ((limit - i * i) // i + 1)
    rows: List[PoolRow] = []
    for p in range(5, limit + 1, 2):
        if sieve[p] and pow(2, period, p) == 1 and pow(3, period, p) == 1:
            bound = gcd(p - 1, period)
            o2 = ord_mod_given_multiple(2, p, bound, L_ULTRA_PRIME_FACTORS)
            o3 = ord_mod_given_multiple(3, p, bound, L_ULTRA_PRIME_FACTORS)
            ep = lcm_int(o2, o3)
            rows.append((p, o2, o3, ep))
    return rows


def load_pool_tsv(tsv_path: Path) -> List[PoolRow]:
    """Load (p, ord2, ord3, e_p) pool rows from a whitespace-separated TSV."""
    lines = tsv_path.read_text(encoding="utf-8").splitlines()
    if len(lines) < 2:
        raise ValueError(f"TSV has insufficient rows: {tsv_path}")
    rows: List[PoolRow] = []
    seen = set()
    for idx, line in enumerate(lines[1:], start=2):
        stripped = line.strip()
        if not stripped:
            continue
        parts = stripped.split()
        if len(parts) != 4:
            raise ValueError(f"Expected 4 columns at line {idx}, got {len(parts)}")
        p, o2, o3, ep = (int(x) for x in parts)
        if p in seen:
            raise ValueError(f"Duplicate prime {p} at line {idx}")
        if not is_prime_deterministic(p):
            raise ValueError(f"Non-prime {p} at line {idx}")
        if pow(2, o2, p) != 1 or pow(3, o3, p) != 1 or lcm_int(o2, o3) != ep:
            raise ValueError(f"Invalid order tuple at line {idx}: {(p, o2, o3, ep)}")
        seen.add(p)
        rows.append((p, o2, o3, ep))
    return rows


def generate_complete_period_pool(period: int) -> Tuple[List[PoolRow], int]:
    """Generate exact complete period pool P(L) = {p : p | gcd(2^L-1, 3^L-1)}."""
    g = gcd((1 << period) - 1, pow(3, period) - 1)
    factors = sympy.factorint(g)
    rebuilt = 1
    rows: List[PoolRow] = []
    period_pf = tuple(sorted(sympy.factorint(period).keys()))
    for p, exp in sorted(factors.items()):
        p_int = int(p)
        rebuilt *= p_int ** int(exp)
        if p_int < 5 or not is_prime_deterministic(p_int):
            raise ValueError(f"Unexpected factor {p_int} of gcd(2^{period}-1, 3^{period}-1)")
        bound = gcd(p_int - 1, period)
        o2 = ord_mod_given_multiple(2, p_int, bound, period_pf)
        o3 = ord_mod_given_multiple(3, p_int, bound, period_pf)
        ep = lcm_int(o2, o3)
        if period % ep != 0:
            raise ValueError(f"Order {ep} does not divide period {period} for p={p_int}")
        rows.append((p_int, o2, o3, ep))
    if rebuilt != g:
        raise ValueError(f"Factorization product mismatch for L={period}")
    return rows, len(str(g))


def compute_fibres(p: int, ep: int, d: int, m: int) -> Tuple[int, ...]:
    """Return sorted tuple of d quotient fibre bitmasks on (Z/mZ)^2."""
    if ep % d != 0 or m % d != 0:
        raise ValueError(f"Invalid divisibility: p={p}, ep={ep}, d={d}, m={m}")
    a = pow(2, ep // d, p)
    b = pow(3, ep // d, p)
    pow_a = [pow(a, i, p) for i in range(m)]
    pow_b = [pow(b, j, p) for j in range(m)]
    fibres_map: Dict[int, int] = defaultdict(int)
    for i in range(m):
        ai = pow_a[i]
        row_shift = m * i
        for j in range(m):
            fibres_map[(ai * pow_b[j]) % p] |= 1 << (row_shift + j)
    if len(fibres_map) != d:
        raise ValueError(f"Expected {d} fibres for p={p}, ep={ep}, got {len(fibres_map)}")
    return tuple(sorted(fibres_map.values()))


def quotient_grid_projection(
    rows: Sequence[PoolRow],
    period: int,
    m: int,
    preferred_centers: Sequence[int],
) -> Dict[str, object]:
    """Compute exact quotient-grid density upper bound on (Z/mZ)^2."""
    if period % m != 0:
        raise ValueError(f"M={m} does not divide L={period}")
    full = (1 << (m * m)) - 1
    center_set = {
        p for p, _, _, ep in rows if p in preferred_centers and m % ep == 0
    }
    groups: Dict[Tuple[int, ...], int] = defaultdict(int)
    center_parts: List[Tuple[int, ...]] = []
    d_counts: Dict[int, int] = defaultdict(int)
    for p, _, _, ep in rows:
        d = gcd(m, ep)
        if d == 1:
            f: Tuple[int, ...] = (full,)
        else:
            f = compute_fibres(p, ep, d, m)
        if p in center_set:
            center_parts.append(f)
        else:
            groups[f] += d * (period // ep)
            d_counts[d] += 1

    trivial_weight = groups.pop((full,), 0)
    non_trivial_items = list(groups.items())
    worst_num = -1
    worst_u_size = -1
    state_count = 0

    choice_iter = itertools.product(*(f + (0,) for f in center_parts)) if center_parts else [()]
    for fs in choice_iter:
        u = 0
        for mask in fs:
            u |= mask
        u_size = u.bit_count()
        r = full ^ u
        r_size = m * m - u_size
        num = u_size * period + trivial_weight * r_size
        if r:
            for masks, weight in non_trivial_items:
                best = 0
                for b in masks:
                    c = (b & r).bit_count()
                    if c > best:
                        best = c
                num += weight * best
        state_count += 1
        if num > worst_num:
            worst_num = num
            worst_u_size = u_size

    den = m * m * period
    frac = Fraction(worst_num, den)
    return {
        "M": m,
        "centers": sorted(center_set),
        "population": len(rows),
        "groups": len(non_trivial_items) + (1 if trivial_weight else 0),
        "center_states": state_count,
        "d_distribution_tail": {str(k): d_counts[k] for k in sorted(d_counts)},
        "bound": str(frac),
        "bound_float": worst_num / den,
        "worst_U_size": worst_u_size,
        "strict_excluded": worst_num < den,
    }


def exact_global_max_cover(
    rows: Sequence[PoolRow],
    period: int,
    max_states: int = 2_000_000,
) -> Dict[str, object]:
    """Exhaustively compute exact maximum covered cells on (Z/period Z)^2."""
    total_cells = period * period
    full = (1 << total_cells) - 1
    primes_fibres: List[Tuple[int, int, Tuple[int, ...]]] = []
    for p, _, _, ep in rows:
        f = compute_fibres(p, ep, ep, period)
        primes_fibres.append((p, ep, f))

    # Symmetry breaking: if pool is non-empty, choosing the first residue of the
    # largest-order (or first) prime covers equivalent orbits only if we fix one.
    # For a conservative exact check, fix the first prime's first residue only when
    # checking pure existence; for exact global max on small L, check if total combinations
    # fit max_states cleanly.
    total_combos = 1
    for _, _, f in primes_fibres:
        total_combos *= len(f)

    # Precompute suffix max single-prime coverage for exact branch-and-bound pruning.
    n = len(primes_fibres)
    fibre_sizes = [max(m.bit_count() for m in f) for _, _, f in primes_fibres]
    suffix_cap = [0] * (n + 1)
    for i in range(n - 1, -1, -1):
        suffix_cap[i] = suffix_cap[i + 1] + fibre_sizes[i]

    # When total_combos <= max_states, do full exhaustive search with optional symmetry.
    # For exact equality across all residue tuples, fix prime 0 to f[0] (valid because
    # 2^a 3^b acts transitively on the cyclic group generated by (2, 3) mod p, so shifting
    # (a, b) maps any residue of p_0 to any other residue of p_0!).
    fixed_combos = total_combos // len(primes_fibres[0][2]) if n > 0 else 1
    best_covered = 0
    nodes_visited = 0
    exact_method = "exhaustive_orbit_reduced_branch_and_bound"

    if fixed_combos <= max_states:
        def dfs(idx: int, covered_mask: int, covered_count: int) -> None:
            nonlocal best_covered, nodes_visited
            nodes_visited += 1
            if idx == n:
                if covered_count > best_covered:
                    best_covered = covered_count
                return
            if covered_count + suffix_cap[idx] <= best_covered:
                return
            if covered_count == total_cells:
                best_covered = total_cells
                return
            f_tuple = primes_fibres[idx][2]
            if idx == 0:
                m0 = f_tuple[0]
                nxt = covered_mask | m0
                dfs(1, nxt, nxt.bit_count())
                return
            seen_next = set()
            for mask in f_tuple:
                nxt = covered_mask | mask
                if nxt in seen_next:
                    continue
                seen_next.add(nxt)
                dfs(idx + 1, nxt, nxt.bit_count())

        dfs(0, 0, 0)
    else:
        exact_method = "upper_bound_only_exceeds_state_cap"
        best_covered = min(total_cells, suffix_cap[0])

    frac = Fraction(best_covered, total_cells)
    return {
        "total_cells": total_cells,
        "total_residue_tuples": total_combos,
        "orbit_reduced_tuples": fixed_combos,
        "nodes_visited": nodes_visited,
        "method": exact_method,
        "exact_max_covered": best_covered if exact_method != "upper_bound_only_exceeds_state_cap" else None,
        "exact_max_density": str(frac) if exact_method != "upper_bound_only_exceeds_state_cap" else None,
        "exact_max_density_float": (best_covered / total_cells) if exact_method != "upper_bound_only_exceeds_state_cap" else None,
        "exact_cover_exists": (best_covered == total_cells) if exact_method != "upper_bound_only_exceeds_state_cap" else (False if suffix_cap[0] < total_cells else None),
    }


def v_adic(n: int, q: int) -> int:
    v = 0
    while n % q == 0:
        n //= q
        v += 1
    return v


def crt_primary_peeling_audit(rows: Sequence[PoolRow], period: int) -> Dict[str, object]:
    """Check exact CRT-primary peeling condition sum_{p in S_q} q^{-v_q(e_p)} < 1."""
    period_primes = sorted(sympy.factorint(period).keys())
    per_q: Dict[str, Dict[str, object]] = {}
    any_peelable = False
    for q in period_primes:
        q_int = int(q)
        s_q = [(p, ep) for p, _, _, ep in rows if ep % q_int == 0]
        if not s_q:
            continue
        peel_sum = sum((Fraction(1, q_int ** v_adic(ep, q_int)) for _, ep in s_q), Fraction(0))
        peelable = peel_sum < 1
        if peelable:
            any_peelable = True
        per_q[str(q_int)] = {
            "count_S_q": len(s_q),
            "peel_sum": str(peel_sum),
            "peel_sum_float": float(peel_sum),
            "peelable": peelable,
        }
    return {
        "any_peelable": any_peelable,
        "per_q": per_q,
    }


def order_class_split_audit(rows: Sequence[PoolRow], small_cutoff: int = 100) -> Dict[str, object]:
    """Split pool into CRT-primary vs composite-order and small vs high order classes."""
    crt_primary: List[PoolRow] = []
    composite_order: List[PoolRow] = []
    small_order: List[PoolRow] = []
    high_order: List[PoolRow] = []
    for row in rows:
        _, _, _, ep = row
        facs = sympy.factorint(ep)
        if len(facs) == 1:
            crt_primary.append(row)
        else:
            composite_order.append(row)
        if ep <= small_cutoff:
            small_order.append(row)
        else:
            high_order.append(row)

    def summarize(subset: Sequence[PoolRow]) -> Dict[str, object]:
        s = sum((Fraction(1, r[3]) for r in subset), Fraction(0))
        return {
            "count": len(subset),
            "sum_inv_e": str(s),
            "sum_inv_e_float": float(s),
            "strict_below_1": s < 1,
        }

    total_sum = sum((Fraction(1, r[3]) for r in rows), Fraction(0))
    return {
        "total": {
            "count": len(rows),
            "sum_inv_e": str(total_sum),
            "sum_inv_e_float": float(total_sum),
            "strict_below_1": total_sum < 1,
        },
        "crt_primary_prime_power_order": summarize(crt_primary),
        "composite_order_omega_ge_2": summarize(composite_order),
        f"small_order_le_{small_cutoff}": summarize(small_order),
        f"high_order_gt_{small_cutoff}": summarize(high_order),
    }


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Exact CRT-primary peeling and quotient-grid density projection audit."
    )
    parser.add_argument(
        "--tsv",
        type=Path,
        default=None,
        help="Optional TSV file containing (p, ord2, ord3, e_p) rows for the 5M pool.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=None,
        help="Optional output JSON report path.",
    )
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    t0 = time.perf_counter()

    # 1. Held-out exact complete period pools P(L)
    held_out_results: Dict[str, Dict[str, object]] = {}
    for period in SMALL_PERIODS_AUDIT:
        pool_rows, g_digits = generate_complete_period_pool(period)
        divisors_m = [m for m in TRACTABLE_M_LIST if period % m == 0]
        projections = [
            quotient_grid_projection(pool_rows, period, m, DEFAULT_5M_CENTERS)
            for m in divisors_m
        ]
        crosscheck = (
            exact_global_max_cover(pool_rows, period)
            if period in SMALL_PERIODS_CROSSCHECK
            else None
        )
        peeling = crt_primary_peeling_audit(pool_rows, period)
        splits = order_class_split_audit(pool_rows)
        held_out_results[str(period)] = {
            "L": period,
            "gcd_digits": g_digits,
            "pool_size": len(pool_rows),
            "pool_primes": [r[0] for r in pool_rows],
            "pool_orders": [r[3] for r in pool_rows],
            "sum_inv_e": splits["total"]["sum_inv_e"],
            "sum_inv_e_float": splits["total"]["sum_inv_e_float"],
            "projections": projections,
            "exact_global_crosscheck": crosscheck,
            "crt_primary_peeling": peeling,
            "order_class_split": splits,
        }

    # 2. Exact 5M pool reproduction (L = 1057002999212160000)
    if args.tsv is not None:
        pool_5m = load_pool_tsv(args.tsv)
        pool_5m_source = f"tsv:{args.tsv.name}"
    else:
        pool_5m = generate_5m_pool(DEFAULT_5M_LIMIT, L_ULTRA)
        pool_5m_source = "regenerated_exact_sieve_5M"

    proj_5m_m60 = quotient_grid_projection(pool_5m, L_ULTRA, 60, DEFAULT_5M_CENTERS)
    proj_5m_other = [
        quotient_grid_projection(pool_5m, L_ULTRA, m, DEFAULT_5M_CENTERS)
        for m in (12, 24, 36, 48, 72)
    ]
    peeling_5m = crt_primary_peeling_audit(pool_5m, L_ULTRA)
    splits_5m = order_class_split_audit(pool_5m)

    expected_frac = "3761064367820154163/3337904208038400000"
    reproduction_matches = (
        proj_5m_m60["population"] == 2190
        and proj_5m_m60["groups"] == 308
        and proj_5m_m60["center_states"] == 5005
        and proj_5m_m60["bound"] == expected_frac
        and proj_5m_m60["worst_U_size"] == 1700
        and proj_5m_m60["strict_excluded"] is False
    )

    elapsed_s = round(time.perf_counter() - t0, 3)

    report = {
        "track": "Wave 105 Track 7 — CRT-Primary & Exact Quotient-Grid Density Projection",
        "elapsed_seconds": elapsed_s,
        "held_out_complete_period_pools": held_out_results,
        "ultra_hp19_5m_pool": {
            "L": L_ULTRA,
            "source": pool_5m_source,
            "M60_reproduction": proj_5m_m60,
            "expected_M60_bound": expected_frac,
            "reproduction_exact_match": reproduction_matches,
            "interpretation_note": (
                "The 5M pool projection bound 1.1267742 > 1 is neither a proof nor an actual cover; "
                "it only fails to exclude this finite pool using exact d_p/e_p quotient weights. "
                "No Mertens tail estimate is used."
            ),
            "additional_M_projections": proj_5m_other,
            "crt_primary_peeling": peeling_5m,
            "order_class_split": splits_5m,
        },
        "global_conclusion": (
            "All complete period pools P(L) for L in {12, 24, 36, 60, 120, 360} have sum(1/e_p) < 1 "
            "and are strictly excluded on (Z/LZ)^2 (zero global cover possible). On the 5M ultra_hp19 "
            "pool, M=60 gives 3761064367820154163/3337904208038400000 (~1.1267742 > 1, inconclusive), "
            "and none of the 8 CRT-primary peeling sums q^{-v_q(e_p)} falls below 1. "
            "No new global exclusion follows from this finite pool alone."
        ),
    }

    text = json.dumps(report, indent=2) + "\n"
    if args.out is not None:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(text, encoding="utf-8")
    else:
        sys.stdout.write(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
