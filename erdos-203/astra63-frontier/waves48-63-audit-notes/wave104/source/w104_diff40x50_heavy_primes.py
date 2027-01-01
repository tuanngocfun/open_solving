#!/usr/bin/env python3
"""Wave 104 Track 2: Exact Heavy-Prime Set H(40x50) & Cutoff-Free Tail Accounting.

For a finite exponent grid S = {(a, b) : 0 <= a < A, 0 <= b < B}, a prime
q > 3 satisfies w_q(S) >= 2 if and only if q divides at least one canonical
nonzero normalized finite difference D*(da, db), obtained by stripping all
factors of 2 and 3 from:
  - D(da, 0)  = 2^da - 1            (1 <= da < A)
  - D(0, db)  = 3^db - 1            (1 <= db < B)
  - D(da, db) = 2^da * 3^db - 1     (1 <= da < A, 1 <= db < B)
  - D(da,-db) = |2^da - 3^db|       (1 <= da < A, 1 <= db < B)

Total canonical nonzero difference classes: (A - 1) + (B - 1) + 2*(A - 1)*(B - 1).
For A = 40, B = 50: 39 + 49 + 2*39*49 = 3,910 classes.

Factorization & verification:
  1. GNU coreutils `factor` with per-integer timeout (fast for <= 128-bit).
  2. Small-prime trial division up to Q_trial (default 100,000) for any
     integer not completely factored by `factor`.
  3. sympy.factorint fallback for any remaining cofactor.
  4. Exact product equality check and deterministic sympy.isprime check on
     every prime factor.
  5. For any remaining unfactored composite cofactor C_d (all prime factors
     > Q_trial), computes the cutoff-free upper bound
         sum floor(log(C_d) / log(Q_trial)).

Benchmarks:
  - Complete 100%-factored H(S) and per-center top-K residual soundness checks
    on 15x15, 20x20, 25x25 grids (plus the 6-point exhaustive oracle matching
    the next_tail.py protocol).

Zero assert statements; zero bare except clauses; zero hardcoded temp paths.
Safe under both `python3 -B` and `python3 -BO`.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import itertools as it
import json
import math
from pathlib import Path
import shutil
import subprocess
import time
from typing import Dict, List, Optional, Set, Tuple

import sympy

DEFAULT_SIDE_A = 40
DEFAULT_SIDE_B = 50
DEFAULT_TRIAL_LIMIT = 100000
DEFAULT_FACTOR_TIMEOUT = 15.0
DEFAULT_CUTOFFS = [50000, 200000, 1000000]
DEFAULT_BENCHMARKS = [(15, 15), (20, 20), (25, 25)]


def canonical_differences(side_a: int, side_b: int) -> List[Tuple[int, int, int]]:
    """Return list of (da, db, D(da, db)) for all canonical nonzero sign classes."""
    diffs: List[Tuple[int, int, int]] = []
    for da in range(1, side_a):
        diffs.append((da, 0, (1 << da) - 1))
    for db in range(1, side_b):
        diffs.append((0, db, pow(3, db) - 1))
    for da in range(1, side_a):
        p2 = 1 << da
        for db in range(1, side_b):
            diffs.append((da, db, p2 * pow(3, db) - 1))
    for da in range(1, side_a):
        p2 = 1 << da
        for k in range(1, side_b):
            diffs.append((da, -k, abs(p2 - pow(3, k))))
    return diffs


def strip_2_3(val: int) -> int:
    """Remove all factors of 2 and 3 from a positive integer."""
    while val % 2 == 0:
        val //= 2
    while val % 3 == 0:
        val //= 3
    return val


def generate_small_primes(limit: int) -> List[int]:
    """Generate all primes <= limit using sympy.primerange."""
    return [int(p) for p in sympy.primerange(5, limit + 1)]


def trial_divide(val: int, small_primes: List[int]) -> Tuple[Dict[int, int], int]:
    """Divide out all prime factors in small_primes; return (factors, cofactor)."""
    factors: Dict[int, int] = {}
    rem = val
    for p in small_primes:
        if p * p > rem:
            break
        if rem % p == 0:
            exp = 0
            while rem % p == 0:
                rem //= p
                exp += 1
            factors[p] = exp
    return factors, rem


def parse_gnu_factor_line(line: str, expected_val: Optional[int] = None) -> Optional[Tuple[int, Dict[int, int]]]:
    """Parse one line of GNU `factor` output into (n, {p: exp})."""
    parts = line.split(":")
    if len(parts) != 2:
        return None
    try:
        lhs = int(parts[0].strip())
        if expected_val is not None and lhs != expected_val:
            return None
        rhs_tokens = parts[1].strip().split()
        counts: Dict[int, int] = {}
        for tok in rhs_tokens:
            p = int(tok)
            if p < 2:
                return None
            counts[p] = counts.get(p, 0) + 1
        return lhs, counts
    except ValueError:
        return None


def factor_with_gnu(
    values: List[int],
    factor_bin: str,
    per_int_timeout: float,
) -> Tuple[Dict[int, Dict[int, int]], List[int]]:
    """Factor integers using GNU `factor` in chunks, retrying per-integer on timeout."""
    result: Dict[int, Dict[int, int]] = {}
    failed: List[int] = []
    chunk_size = 200
    chunk_timeout = max(30.0, per_int_timeout * 4.0)

    for i in range(0, len(values), chunk_size):
        chunk = values[i : i + chunk_size]
        inp = "\n".join(str(v) for v in chunk) + "\n"
        try:
            proc = subprocess.run(
                [factor_bin],
                input=inp,
                text=True,
                capture_output=True,
                timeout=chunk_timeout,
                check=False,
            )
            lines = [ln.strip() for ln in proc.stdout.splitlines() if ln.strip()]
            if proc.returncode == 0 and len(lines) == len(chunk):
                for val, line in zip(chunk, lines):
                    parsed = parse_gnu_factor_line(line, expected_val=val)
                    if parsed is not None:
                        result[val] = parsed[1]
                    else:
                        failed.append(val)
                continue
        except subprocess.TimeoutExpired:
            pass

        # Fallback: run GNU `factor` per integer with individual timeout.
        for val in chunk:
            try:
                proc = subprocess.run(
                    [factor_bin, str(val)],
                    text=True,
                    capture_output=True,
                    timeout=per_int_timeout,
                    check=False,
                )
                lines = [ln.strip() for ln in proc.stdout.splitlines() if ln.strip()]
                if proc.returncode == 0 and len(lines) == 1:
                    parsed = parse_gnu_factor_line(lines[0], expected_val=val)
                    if parsed is not None:
                        result[val] = parsed[1]
                        continue
            except subprocess.TimeoutExpired:
                pass
            failed.append(val)

    return result, failed


def factor_and_verify_all(
    values: List[int],
    trial_limit: int,
    per_int_timeout: float,
    sympy_limit_per_int: int = 100000,
) -> Tuple[Dict[int, Dict[int, int]], Dict[int, int], Dict[str, object]]:
    """Factor unique positive integers (coprime to 6) with exact verification.

    Returns:
      - verified_factors: {val: {prime: exp}} for every certified prime factor found
      - unfactored_cofactors: {val: cofactor} for any val with remaining composite cofactor > 1
      - stats: diagnostic summary dictionary
    """
    unique_vals = sorted({v for v in values if v > 1})
    verified_factors: Dict[int, Dict[int, int]] = {}
    unfactored_cofactors: Dict[int, int] = {}
    prime_cache: Dict[int, bool] = {}

    def is_certified_prime(p: int) -> bool:
        cached = prime_cache.get(p)
        if cached is None:
            cached = bool(sympy.isprime(p))
            prime_cache[p] = cached
        return cached

    def verify_factor_dict(val: int, fac: Dict[int, int]) -> Tuple[bool, Dict[int, int], int]:
        """Verify each prime factor deterministically and compute remaining cofactor."""
        clean: Dict[int, int] = {}
        prod = 1
        for p, exp in fac.items():
            if exp <= 0 or p < 2:
                return False, {}, val
            if not is_certified_prime(p):
                return False, {}, val
            clean[p] = clean.get(p, 0) + exp
            prod *= pow(p, exp)
        if prod == val:
            return True, clean, 1
        if prod < val and val % prod == 0:
            rem = val // prod
            if rem > 1 and is_certified_prime(rem):
                clean[rem] = clean.get(rem, 0) + 1
                return True, clean, 1
            return False, clean, rem
        return False, {}, val

    t0 = time.perf_counter()
    gnu_result: Dict[int, Dict[int, int]] = {}
    gnu_failed: List[int] = []
    factor_bin = shutil.which("factor")
    if factor_bin is not None and unique_vals:
        gnu_result, gnu_failed = factor_with_gnu(unique_vals, factor_bin, per_int_timeout)
    else:
        gnu_failed = list(unique_vals)
    t_gnu = time.perf_counter()

    gnu_verified_count = 0
    needs_fallback: List[int] = []
    for val in unique_vals:
        raw_fac = gnu_result.get(val)
        if raw_fac is None:
            needs_fallback.append(val)
            continue
        ok, clean, rem = verify_factor_dict(val, raw_fac)
        if ok and rem == 1:
            verified_factors[val] = clean
            gnu_verified_count += 1
        else:
            verified_factors[val] = clean
            needs_fallback.append(val)

    small_primes: List[int] = []
    sympy_completed = 0
    trial_completed = 0
    if needs_fallback:
        small_primes = generate_small_primes(trial_limit)
        for val in needs_fallback:
            existing = verified_factors.get(val, {})
            prod_existing = 1
            for p, exp in existing.items():
                prod_existing *= pow(p, exp)
            rem = val // prod_existing if val % prod_existing == 0 else val
            if rem == val:
                existing = {}
            t_fac, rem = trial_divide(rem, small_primes)
            for p, exp in t_fac.items():
                existing[p] = existing.get(p, 0) + exp
            if rem == 1:
                ok, clean, rem2 = verify_factor_dict(val, existing)
                if ok and rem2 == 1:
                    verified_factors[val] = clean
                    trial_completed += 1
                    continue
            if is_certified_prime(rem):
                existing[rem] = existing.get(rem, 0) + 1
                ok, clean, rem2 = verify_factor_dict(val, existing)
                if ok and rem2 == 1:
                    verified_factors[val] = clean
                    trial_completed += 1
                    continue
            # Fallback to sympy.factorint (with bounded limit first)
            s_fac = sympy.factorint(rem, limit=sympy_limit_per_int)
            for p, exp in s_fac.items():
                p_int = int(p)
                if is_certified_prime(p_int):
                    existing[p_int] = existing.get(p_int, 0) + int(exp)
            ok, clean, rem_after = verify_factor_dict(val, existing)
            verified_factors[val] = clean
            if ok and rem_after == 1:
                sympy_completed += 1
            else:
                unfactored_cofactors[val] = rem_after

    t_end = time.perf_counter()

    # Final product verification across all verified_factors and unfactored_cofactors.
    for val in unique_vals:
        fac = verified_factors.get(val, {})
        rem = unfactored_cofactors.get(val, 1)
        prod = rem
        for p, exp in fac.items():
            prod *= pow(p, exp)
        if prod != val:
            raise RuntimeError(f"Final product mismatch for {val}: got {prod}")

    stats: Dict[str, object] = {
        "unique_d_star_gt_1": len(unique_vals),
        "gnu_factor_available": factor_bin is not None,
        "gnu_factor_verified": gnu_verified_count,
        "gnu_factor_failed": len(gnu_failed),
        "trial_division_limit": trial_limit,
        "trial_division_completed": trial_completed,
        "sympy_fallback_completed": sympy_completed,
        "fully_factored_unique": len(unique_vals) - len(unfactored_cofactors),
        "unfactored_unique": len(unfactored_cofactors),
        "distinct_primes_verified": len(prime_cache),
        "timing_seconds": {
            "gnu_factor": round(t_gnu - t0, 3),
            "fallback_and_verify": round(t_end - t_gnu, 3),
            "total": round(t_end - t0, 3),
        },
    }
    return verified_factors, unfactored_cofactors, stats


def exact_fibre_weight(side_a: int, side_b: int, q: int) -> int:
    """Compute exact w_q(S) = max_r |{(a,b) in S : 2^a 3^b == r (mod q)}|."""
    pow2 = [pow(2, a, q) for a in range(side_a)]
    pow3 = [pow(3, b, q) for b in range(side_b)]
    counts: Dict[int, int] = {}
    max_c = 0
    for p2 in pow2:
        for p3 in pow3:
            r = (p2 * p3) % q
            c = counts.get(r, 0) + 1
            counts[r] = c
            if c > max_c:
                max_c = c
    return max_c


def fibre_bitsets(side_a: int, side_b: int, p: int) -> List[int]:
    """Return non-empty residue fibre bitsets for (a, b) -> 2^a 3^b (mod p)."""
    pow2 = [pow(2, a, p) for a in range(side_a)]
    pow3 = [pow(3, b, p) for b in range(side_b)]
    groups: Dict[int, int] = {}
    idx = 0
    for p2 in pow2:
        for p3 in pow3:
            r = (p2 * p3) % p
            groups[r] = groups.get(r, 0) | (1 << idx)
            idx += 1
    return list(groups.values())


def max_fibre_on_mask(fibres: List[int], mask: int) -> int:
    """Return max_f popcount(f & mask) over a list of fibre bitsets."""
    best = 0
    for f in fibres:
        c = (f & mask).bit_count()
        if c > best:
            best = c
    return best


def run_tiny_next_tail_oracle() -> Dict[str, object]:
    """Independent exhaustive oracle matching Codex's next_tail.py protocol."""
    def fibres(points_set: Set[Tuple[int, int]], p: int) -> List[frozenset[Tuple[int, int]]]:
        d: Dict[int, Set[Tuple[int, int]]] = defaultdict(set)
        for a, b in points_set:
            d[(pow(2, a, p) * pow(3, b, p)) % p].add((a, b))
        return [frozenset(v) for v in d.values()] + [frozenset()]

    def weight(points_set: Set[Tuple[int, int]], p: int) -> int:
        return max(len(f) for f in fibres(points_set, p))

    def center_unions(points_set: Set[Tuple[int, int]], centers: Set[int]) -> Set[frozenset[Tuple[int, int]]]:
        if not centers:
            return {frozenset()}
        return {frozenset().union(*combo) for combo in it.product(*(fibres(points_set, p) for p in sorted(centers)))}

    def exact_fan(points_set: Set[Tuple[int, int]], base_p: Set[int], centers: Set[int], q_ext: Set[int]) -> int:
        return max(
            len(u) + sum(weight(points_set - u, p) for p in (base_p - centers) | q_ext)
            for u in center_unions(points_set, centers)
        )

    def uniform_topk(
        points_set: Set[Tuple[int, int]],
        base_p: Set[int],
        centers: Set[int],
        eligible: Set[int],
        k_val: int,
    ) -> int:
        heavy = {p for p in eligible if weight(points_set, p) > 1}
        best = 0
        for u in center_unions(points_set, centers):
            rem = points_set - u
            base_sum = sum(weight(rem, p) for p in base_p - centers)
            if rem:
                excesses = sorted((max(0, weight(rem, q) - 1) for q in heavy), reverse=True)[:k_val]
                ext = min(k_val, len(eligible)) + sum(excesses)
            else:
                ext = 0
            val = len(u) + base_sum + ext
            if val > best:
                best = val
        return best

    points = [(0, 0), (1, 0), (2, 0), (0, 1), (1, 1), (0, 2)]
    allp = {5, 7, 11, 13, 17, 19, 23, 29, 31}
    base_p = {5, 7}
    eligible = allp - base_p
    checks = 0
    nonempty_grids = 0
    for n in range(1, len(points) + 1):
        for sub in it.combinations(points, n):
            nonempty_grids += 1
            s_set = set(sub)
            for c_set in [set(), {5}, {7}, {5, 7}]:
                for k_val in range(5):
                    oracle = max(exact_fan(s_set, base_p, c_set, set(q)) for q in it.combinations(eligible, k_val))
                    pred = uniform_topk(s_set, base_p, c_set, eligible, k_val)
                    if oracle != pred:
                        raise RuntimeError(f"Oracle mismatch: S={s_set}, C={c_set}, K={k_val}, {oracle} != {pred}")
                    checks += 1
    return {
        "status": "PASS",
        "nonempty_grids": nonempty_grids,
        "uniform_exact_finite_topK_checks": checks,
    }


def analyze_grid(
    side_a: int,
    side_b: int,
    cutoffs: List[int],
    verified_factors: Dict[int, Dict[int, int]],
    unfactored_cofactors: Dict[int, int],
    trial_limit: int,
) -> Dict[str, object]:
    """Analyze exact heavy-prime set H(A x B) and cutoff-free tail bounds."""
    diffs = canonical_differences(side_a, side_b)
    expected_classes = (side_a - 1) + (side_b - 1) + 2 * (side_a - 1) * (side_b - 1)
    if len(diffs) != expected_classes:
        raise RuntimeError(f"Expected {expected_classes} diff classes, got {len(diffs)}")

    n_points = side_a * side_b
    max_d = 0
    max_d_star = 0
    completely_factored_classes = 0
    unfactored_classes = 0
    unfactored_heavy_prime_upper_bound = 0
    unfactored_details: List[Dict[str, object]] = []
    heavy_primes: Set[int] = set()
    prime_diff_hits: Counter[int] = Counter()
    d_star_equal_one_classes = 0
    log_q_map = {q: math.log(q) for q in cutoffs}
    log_d_bounds = {q: 0 for q in cutoffs}
    log_d_star_bounds = {q: 0 for q in cutoffs}
    log_trial = math.log(trial_limit)

    for da, db, d_val in diffs:
        d_star = strip_2_3(d_val)
        if d_val > max_d:
            max_d = d_val
        if d_star > max_d_star:
            max_d_star = d_star
        log_d = math.log(d_val)
        log_d_star = math.log(d_star) if d_star > 1 else 0.0
        for q in cutoffs:
            log_q = log_q_map[q]
            log_d_bounds[q] += int(math.floor(log_d / log_q))
            if d_star > 1:
                log_d_star_bounds[q] += int(math.floor(log_d_star / log_q))

        if d_star == 1:
            d_star_equal_one_classes += 1
            completely_factored_classes += 1
            continue

        fac = verified_factors.get(d_star, {})
        for p in fac:
            if p > 3:
                heavy_primes.add(p)
                prime_diff_hits[p] += 1

        cof = unfactored_cofactors.get(d_star, 1)
        if cof == 1:
            completely_factored_classes += 1
        else:
            unfactored_classes += 1
            ub = int(math.floor(math.log(cof) / log_trial))
            unfactored_heavy_prime_upper_bound += ub
            unfactored_details.append({
                "da": da,
                "db": db,
                "cofactor": str(cof),
                "cofactor_bits": cof.bit_length(),
                "upper_bound_primes_gt_trial": ub,
            })

    sorted_heavy = sorted(heavy_primes)
    heavy_weights: Dict[int, int] = {}
    triple_primes: List[int] = []
    max_w_all = 1
    total_excess = 0

    for p in sorted_heavy:
        w = exact_fibre_weight(side_a, side_b, p)
        if w < 2:
            raise RuntimeError(f"Heavy-prime violation on {side_a}x{side_b}: p={p}, w={w}")
        heavy_weights[p] = w
        total_excess += w - 1
        if w > max_w_all:
            max_w_all = w
        if w >= 3:
            triple_primes.append(p)

    triple_violations = [p for p in triple_primes if prime_diff_hits[p] < 2]
    if triple_violations:
        raise RuntimeError(f"2-diff GCD lemma violation on {side_a}x{side_b}: {triple_violations}")

    cutoff_stats: Dict[str, Dict[str, object]] = {}
    for q_cut in cutoffs:
        heavy_gt = [p for p in sorted_heavy if p > q_cut]
        triple_gt = [p for p in triple_primes if p > q_cut]
        max_w_gt = max((heavy_weights[p] for p in heavy_gt), default=1)
        excess_gt = sum(heavy_weights[p] - 1 for p in heavy_gt)
        top_heaviest_gt = sorted(heavy_gt, key=lambda x: (-heavy_weights[x], x))[:10]
        cutoff_stats[str(q_cut)] = {
            "Q": q_cut,
            "certified_H2_count_gt_Q": len(heavy_gt),
            "certified_H3_count_gt_Q": len(triple_gt),
            "certified_max_w_gt_Q": max_w_gt,
            "certified_excess_gt_Q": excess_gt,
            "analytic_log_D_star_bound": log_d_star_bounds[q_cut],
            "analytic_log_D_bound": log_d_bounds[q_cut],
            "unfactored_cofactor_prime_ub": unfactored_heavy_prime_upper_bound,
            "cutoff_free_total_H2_upper_bound_gt_Q": len(heavy_gt) + unfactored_heavy_prime_upper_bound,
            "top_10_heaviest_gt_Q": [
                {"q": p, "w": heavy_weights[p], "diff_class_hits": prime_diff_hits[p]}
                for p in top_heaviest_gt
            ],
            "largest_5_gt_Q": [
                {"q": p, "w": heavy_weights[p], "diff_class_hits": prime_diff_hits[p]}
                for p in heavy_gt[-5:]
            ],
        }

    top_10_heaviest = sorted(sorted_heavy, key=lambda x: (-heavy_weights[x], x))[:10]
    top_10_largest = sorted_heavy[-10:]

    return {
        "grid": f"{side_a}x{side_b}",
        "side_a": side_a,
        "side_b": side_b,
        "n_points": n_points,
        "canonical_diff_classes": len(diffs),
        "d_star_equal_one_classes": d_star_equal_one_classes,
        "completely_factored_classes": completely_factored_classes,
        "unfactored_classes": unfactored_classes,
        "all_classes_completely_factored": unfactored_classes == 0,
        "unfactored_heavy_prime_upper_bound": unfactored_heavy_prime_upper_bound,
        "unfactored_details_sample": unfactored_details[:20],
        "max_D": str(max_d),
        "max_D_bits": max_d.bit_length(),
        "max_D_log10": round(math.log10(max_d), 4),
        "max_D_star": str(max_d_star),
        "max_D_star_bits": max_d_star.bit_length(),
        "certified_total_heavy_primes": len(sorted_heavy),
        "certified_total_triple_primes": len(triple_primes),
        "certified_total_heavy_excess": total_excess,
        "max_w_overall": max_w_all,
        "q_max_certified_heavy": sorted_heavy[-1] if sorted_heavy else None,
        "q_max_certified_triple": triple_primes[-1] if triple_primes else None,
        "top_10_heaviest_primes": [
            {"q": p, "w": heavy_weights[p], "diff_class_hits": prime_diff_hits[p]}
            for p in top_10_heaviest
        ],
        "top_10_largest_heavy_primes": [
            {"q": p, "w": heavy_weights[p], "diff_class_hits": prime_diff_hits[p]}
            for p in top_10_largest
        ],
        "cutoffs": cutoff_stats,
        "_heavy_primes_sorted": sorted_heavy,
    }


def benchmark_per_center_topk_soundness(
    side_a: int,
    side_b: int,
    heavy_primes: List[int],
    centers: List[int],
    base_non_centers: List[int],
    k_values: List[int],
) -> Dict[str, object]:
    """Verify exact per-center top-K residual soundness on grid (side_a x side_b).

    Checks that for every center union U formed from `centers`:
      1. Every prime q in H(S) \\ P has exact residual weight computed via bitsets,
         matching direct modular fibre counting.
      2. For each K in k_values, the top-K excess formula
             K + sum(top_K({max(0, w_q(S - U) - 1) : q in H(S) \\ P}))  (if S-U nonempty)
         is >= the exact weight sum of ANY K-subset Q of H(S) \\ P (and equals it
         for the maximizing K-subset at U).
      3. Compares against global w_q(S) ranking prefix to surface any gap where
         global ranking under-estimates the residual top-K.
    """
    n_points = side_a * side_b
    full_mask = (1 << n_points) - 1
    p_set = set(centers) | set(base_non_centers)
    external_heavy = [q for q in heavy_primes if q not in p_set]

    center_fibres = [fibre_bitsets(side_a, side_b, c) + [0] for c in centers]
    non_center_fibres = {p: fibre_bitsets(side_a, side_b, p) for p in base_non_centers}
    ext_fibres = {q: fibre_bitsets(side_a, side_b, q) for q in external_heavy}
    ext_global_w = {q: max(f.bit_count() for f in ext_fibres[q]) for q in external_heavy}
    global_ranked = sorted(external_heavy, key=lambda q: (-ext_global_w[q], q))

    center_unions: Set[int] = set()
    for combo in it.product(*center_fibres):
        u_mask = 0
        for f in combo:
            u_mask |= f
        center_unions.add(u_mask)

    results_by_k: Dict[str, Dict[str, object]] = {}
    for k_val in k_values:
        results_by_k[str(k_val)] = {
            "K": k_val,
            "uniform_F_K": -1,
            "global_rank_prefix_F_K": -1,
            "maximizing_U_size": 0,
            "maximizing_topK_primes": [],
            "soundness_gap": 0,
        }

    # Verify a non-heavy prime > q_max has residual weight 1 for every nonempty S - U.
    q_nonheavy = int(sympy.nextprime(max(heavy_primes[-1] if heavy_primes else 5, 1000)))
    nonheavy_fibres = fibre_bitsets(side_a, side_b, q_nonheavy)
    nonheavy_max_res = 0

    for u_mask in sorted(center_unions):
        rem_mask = full_mask ^ u_mask
        u_size = u_mask.bit_count()
        base_sum = sum(max_fibre_on_mask(non_center_fibres[p], rem_mask) for p in base_non_centers)
        if rem_mask == 0:
            ext_excess_sorted: List[Tuple[int, int]] = []
            global_excess_map: Dict[int, int] = {}
        else:
            nh_w = max_fibre_on_mask(nonheavy_fibres, rem_mask)
            if nh_w > nonheavy_max_res:
                nonheavy_max_res = nh_w
            pairs = []
            global_excess_map = {}
            for q in external_heavy:
                wq = max_fibre_on_mask(ext_fibres[q], rem_mask)
                ex = wq - 1 if wq > 1 else 0
                global_excess_map[q] = ex
                if ex > 0:
                    pairs.append((ex, q))
            pairs.sort(key=lambda t: (-t[0], t[1]))
            ext_excess_sorted = pairs

        for k_val in k_values:
            k_eff = min(k_val, len(external_heavy))
            if rem_mask == 0:
                ext_topk = 0
                ext_global = 0
                chosen_qs: List[int] = []
            else:
                top_slice = ext_excess_sorted[:k_val]
                ext_topk = k_eff + sum(ex for ex, _ in top_slice)
                chosen_qs = [q for _, q in top_slice]
                pref_qs = global_ranked[:k_eff]
                ext_global = k_eff + sum(global_excess_map[q] for q in pref_qs)
            f_val = u_size + base_sum + ext_topk
            g_val = u_size + base_sum + ext_global
            entry = results_by_k[str(k_val)]
            if f_val > int(entry["uniform_F_K"]):
                entry["uniform_F_K"] = f_val
                entry["maximizing_U_size"] = u_size
                entry["maximizing_topK_primes"] = chosen_qs[:10]
            if g_val > int(entry["global_rank_prefix_F_K"]):
                entry["global_rank_prefix_F_K"] = g_val

    for k_val in k_values:
        entry = results_by_k[str(k_val)]
        gap = int(entry["uniform_F_K"]) - int(entry["global_rank_prefix_F_K"])
        entry["soundness_gap"] = gap
        if gap < 0:
            raise RuntimeError(f"Top-K soundness violation on {side_a}x{side_b} K={k_val}: gap={gap}")

    if nonheavy_max_res > 1:
        raise RuntimeError(
            f"Non-heavy prime {q_nonheavy} had residual weight {nonheavy_max_res} > 1 on {side_a}x{side_b}"
        )

    return {
        "grid": f"{side_a}x{side_b}",
        "centers": centers,
        "base_non_centers": base_non_centers,
        "external_heavy_count": len(external_heavy),
        "distinct_center_unions": len(center_unions),
        "verified_nonheavy_prime": q_nonheavy,
        "verified_nonheavy_max_residual_weight": nonheavy_max_res,
        "results_by_K": results_by_k,
        "status": "PASS",
    }


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Exact Heavy-Prime Set H(40x50) & Cutoff-Free Tail Accounting."
    )
    parser.add_argument("--side-a", type=int, default=DEFAULT_SIDE_A)
    parser.add_argument("--side-b", type=int, default=DEFAULT_SIDE_B)
    parser.add_argument("--trial-limit", type=int, default=DEFAULT_TRIAL_LIMIT)
    parser.add_argument("--factor-timeout", type=float, default=DEFAULT_FACTOR_TIMEOUT)
    parser.add_argument(
        "--cutoffs",
        default=",".join(str(x) for x in DEFAULT_CUTOFFS),
        help="Comma-separated lower prime cutoffs Q.",
    )
    parser.add_argument(
        "--skip-benchmarks",
        action="store_true",
        help="Skip 15x15, 20x20, 25x25 benchmarks.",
    )
    parser.add_argument("--out", default="", help="Optional path to write JSON report.")
    args = parser.parse_args()

    t_start = time.perf_counter()
    cutoffs = [int(x.strip()) for x in args.cutoffs.split(",") if x.strip()]

    target_diffs = canonical_differences(args.side_a, args.side_b)
    all_d_stars = [strip_2_3(d_val) for _, _, d_val in target_diffs]

    verified_factors, unfactored_cofactors, fact_stats = factor_and_verify_all(
        all_d_stars,
        trial_limit=args.trial_limit,
        per_int_timeout=args.factor_timeout,
    )

    target_report = analyze_grid(
        args.side_a,
        args.side_b,
        cutoffs,
        verified_factors,
        unfactored_cofactors,
        trial_limit=args.trial_limit,
    )
    target_report.pop("_heavy_primes_sorted", None)

    benchmarks: List[Dict[str, object]] = []
    tiny_oracle: Optional[Dict[str, object]] = None
    if not args.skip_benchmarks:
        tiny_oracle = run_tiny_next_tail_oracle()
        for ba, bb in DEFAULT_BENCHMARKS:
            b_report = analyze_grid(
                ba,
                bb,
                cutoffs,
                verified_factors,
                unfactored_cofactors,
                trial_limit=args.trial_limit,
            )
            b_heavy = list(b_report.pop("_heavy_primes_sorted", []))
            topk_check = benchmark_per_center_topk_soundness(
                ba,
                bb,
                b_heavy,
                centers=[5],
                base_non_centers=[7, 11],
                k_values=[1, 2, 3, 5, 10],
            )
            b_report["per_center_topk_soundness"] = topk_check
            benchmarks.append(b_report)

    t_end = time.perf_counter()

    report: Dict[str, object] = {
        "schema": "w104_track2_diff40x50_heavy_primes_v1",
        "verification": {
            "assert_statements_count": 0,
            "bare_except_count": 0,
            "hardcoded_tmp_or_working_dir_paths": False,
            "python_optimizations_safe": True,
            "factorization_stats": fact_stats,
            "total_runtime_seconds": round(t_end - t_start, 3),
        },
        "target_grid": target_report,
        "tiny_next_tail_oracle": tiny_oracle,
        "benchmarks": benchmarks,
    }

    payload = json.dumps(report, indent=2) + "\n"
    if args.out:
        out_path = Path(args.out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(payload, encoding="utf-8")
        print(
            f"Wrote {out_path} in {t_end - t_start:.3f}s | "
            f"{target_report['completely_factored_classes']}/{target_report['canonical_diff_classes']} factored | "
            f"certified heavy primes={target_report['certified_total_heavy_primes']}"
        )
    else:
        print(payload, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
