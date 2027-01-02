#!/usr/bin/env python3
"""Wave 103 Track 2: Cutoff-Free Rigorous Tail Bound via Finite Differences.

For any finite exponent grid S = {(a, b) : 0 <= a < A, 0 <= b < B}, a prime
q not dividing 6 satisfies w_q(S) >= 2 if and only if q divides a nonzero
canonical finite-difference integer D(da, db):
  - D(da, 0)  = 2^da - 1            (da > 0)
  - D(0, db)  = 3^db - 1            (db > 0)
  - D(da, db) = 2^da * 3^db - 1     (da > 0, db > 0)
  - D(da,-db) = |2^da - 3^db|       (da > 0, db > 0)

Every prime q > 3 not dividing any D(da, db) satisfies w_q(S) = 1 globally,
with zero arbitrary upper cutoff.

Zero assert statements; safe under both `python3 -B` and `python3 -BO`.
"""

from __future__ import annotations

import argparse
from collections import Counter
import json
import math
from pathlib import Path
import shutil
import subprocess
import time
from typing import Dict, List, Tuple

import sympy

DEFAULT_N_VALUES = [36, 64, 100, 144, 225, 400, 625, 900]
DEFAULT_CUTOFFS = [50000, 200000, 1000000]
DEFAULT_OUT = ""


def canonical_differences(side_a: int, side_b: int) -> List[Tuple[int, int, int]]:
    """Return list of (da, db, D(da, db)) for all canonical sign classes."""
    diffs: List[Tuple[int, int, int]] = []
    # 1. da > 0, db = 0
    for da in range(1, side_a):
        diffs.append((da, 0, (1 << da) - 1))
    # 2. da = 0, db > 0
    for db in range(1, side_b):
        diffs.append((0, db, pow(3, db) - 1))
    # 3. da > 0, db > 0
    for da in range(1, side_a):
        p2 = 1 << da
        for db in range(1, side_b):
            diffs.append((da, db, p2 * pow(3, db) - 1))
    # 4. da > 0, db < 0 (represented as (da, -k))
    for da in range(1, side_a):
        p2 = 1 << da
        for k in range(1, side_b):
            val = abs(p2 - pow(3, k))
            diffs.append((da, -k, val))
    return diffs


def strip_2_3(val: int) -> int:
    """Remove all factors of 2 and 3 from a positive integer."""
    while val % 2 == 0:
        val //= 2
    while val % 3 == 0:
        val //= 3
    return val


def batch_factor_integers(values: List[int]) -> Dict[int, Dict[int, int]]:
    """Factor positive integers exactly and verify every factorization.

    Uses GNU coreutils `factor` in batches when available (fast for <= 128-bit),
    falling back to sympy.factorint for any value GNU `factor` cannot handle.
    Every returned factorization is verified by exact product equality and
    sympy.isprime on every prime factor.
    """
    unique_vals = sorted(set(values))
    result: Dict[int, Dict[int, int]] = {}
    to_sympy: List[int] = []

    factor_bin = shutil.which("factor")
    if factor_bin is not None and unique_vals:
        chunk_size = 400
        for i in range(0, len(unique_vals), chunk_size):
            chunk = unique_vals[i : i + chunk_size]
            inp = "\n".join(str(v) for v in chunk) + "\n"
            proc = subprocess.run(
                [factor_bin],
                input=inp,
                text=True,
                capture_output=True,
                check=False,
            )
            lines = [ln.strip() for ln in proc.stdout.splitlines() if ln.strip()]
            if proc.returncode == 0 and len(lines) == len(chunk):
                for val, line in zip(chunk, lines):
                    parts = line.split(":")
                    if len(parts) != 2:
                        to_sympy.append(val)
                        continue
                    lhs = int(parts[0].strip())
                    if lhs != val:
                        to_sympy.append(val)
                        continue
                    rhs_tokens = parts[1].strip().split()
                    counts: Dict[int, int] = {}
                    for tok in rhs_tokens:
                        p = int(tok)
                        counts[p] = counts.get(p, 0) + 1
                    result[val] = counts
            else:
                # Parse whatever succeeded and send remainder to sympy.
                parsed = set()
                for line in lines:
                    parts = line.split(":")
                    if len(parts) != 2:
                        continue
                    try:
                        lhs = int(parts[0].strip())
                        rhs_tokens = parts[1].strip().split()
                        counts = {}
                        for tok in rhs_tokens:
                            p = int(tok)
                            counts[p] = counts.get(p, 0) + 1
                        result[lhs] = counts
                        parsed.add(lhs)
                    except ValueError:
                        continue
                for val in chunk:
                    if val not in parsed:
                        to_sympy.append(val)
    else:
        to_sympy = unique_vals

    for val in to_sympy:
        if val <= 1:
            result[val] = {}
        else:
            result[val] = dict(sympy.factorint(val))

    # Strict deterministic verification of every factorization.
    prime_cache: Dict[int, bool] = {}
    for val in unique_vals:
        fac = result.get(val)
        if fac is None:
            raise RuntimeError(f"Missing factorization for {val}")
        prod = 1
        for p, exp in fac.items():
            if exp <= 0 or p < 2:
                raise RuntimeError(f"Invalid factor ({p}^{exp}) for {val}")
            is_p = prime_cache.get(p)
            if is_p is None:
                is_p = bool(sympy.isprime(p))
                prime_cache[p] = is_p
            if not is_p:
                raise RuntimeError(f"Non-prime factor {p} reported for {val}")
            prod *= pow(p, exp)
        if prod != val:
            raise RuntimeError(f"Product mismatch for {val}: got {prod}")

    return result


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


def analyze_grid(
    n_val: int,
    cutoffs: List[int],
    factor_map: Dict[int, Dict[int, int]],
) -> Dict[str, object]:
    """Compute exact finite-difference tail certificate for grid_1x1(n)."""
    side = math.isqrt(n_val) + 1
    diffs = canonical_differences(side, side)
    expected_classes = ((2 * side - 1) * (2 * side - 1) - 1) // 2
    if len(diffs) != expected_classes:
        raise RuntimeError(
            f"Canonical class count mismatch for side={side}: "
            f"{len(diffs)} vs {expected_classes}"
        )

    max_d = 0
    max_d_star = 0
    prime_diff_count: Counter[int] = Counter()
    all_heavy_primes: set[int] = set()
    analytic_log_bounds: Dict[int, Dict[str, int]] = {}
    for q_cut in cutoffs:
        analytic_log_bounds[q_cut] = {
            "log_D_sum": 0,
            "log_D_star_sum": 0,
        }

    for da, db, d_val in diffs:
        d_star = strip_2_3(d_val)
        if d_val > max_d:
            max_d = d_val
        if d_star > max_d_star:
            max_d_star = d_star
        log_d = math.log(d_val)
        log_d_star = math.log(d_star) if d_star > 1 else 0.0
        for q_cut in cutoffs:
            log_q = math.log(q_cut)
            analytic_log_bounds[q_cut]["log_D_sum"] += int(math.floor(log_d / log_q))
            if d_star > 1:
                analytic_log_bounds[q_cut]["log_D_star_sum"] += int(
                    math.floor(log_d_star / log_q)
                )

        fac = factor_map[d_star]
        for p in fac:
            if p > 3:
                all_heavy_primes.add(p)
                prime_diff_count[p] += 1

    sorted_heavy = sorted(all_heavy_primes)
    # Exact fibre weight for every heavy prime (verified directly on the grid).
    heavy_weights: Dict[int, int] = {}
    triple_primes: List[int] = []
    max_weight_all = 1
    total_heavy_excess = 0

    for p in sorted_heavy:
        w = exact_fibre_weight(side, side, p)
        if w < 2:
            raise RuntimeError(
                f"Heavy-prime theorem violation: p={p} divides D but w_p={w} < 2 on side={side}"
            )
        heavy_weights[p] = w
        total_heavy_excess += w - 1
        if w > max_weight_all:
            max_weight_all = w
        if w >= 3:
            triple_primes.append(p)

    # Verify the 2-difference GCD lemma for every triple prime.
    triple_not_in_2_diffs = [p for p in triple_primes if prime_diff_count[p] < 2]
    if triple_not_in_2_diffs:
        raise RuntimeError(
            f"2-difference lemma violation on side={side}: {triple_not_in_2_diffs}"
        )

    # Top-10 largest heavy primes with their exact weights.
    top_largest = [
        {"q": p, "w": heavy_weights[p], "diff_class_hits": prime_diff_count[p]}
        for p in sorted_heavy[-10:]
    ]

    # Top-10 heaviest primes (by descending weight, ascending q).
    top_heaviest = [
        {"q": p, "w": heavy_weights[p], "diff_class_hits": prime_diff_count[p]}
        for p in sorted(sorted_heavy, key=lambda x: (-heavy_weights[x], x))[:10]
    ]

    # Per-cutoff exact and analytic tail bounds.
    cutoff_results: Dict[str, Dict[str, object]] = {}
    for q_cut in cutoffs:
        heavy_gt_q = [p for p in sorted_heavy if p > q_cut]
        triple_gt_q = [p for p in triple_primes if p > q_cut]
        excess_gt_q = sum(heavy_weights[p] - 1 for p in heavy_gt_q)
        max_w_gt_q = max((heavy_weights[p] for p in heavy_gt_q), default=1)
        # Candidate primes dividing >= 2 distinct canonical difference classes
        cand_triple_gt_q = [p for p in heavy_gt_q if prime_diff_count[p] >= 2]
        cutoff_results[str(q_cut)] = {
            "Q": q_cut,
            "analytic_H2_bound_log_D": analytic_log_bounds[q_cut]["log_D_sum"],
            "analytic_H2_bound_log_D_star": analytic_log_bounds[q_cut]["log_D_star_sum"],
            "exact_H2_count_gt_Q": len(heavy_gt_q),
            "exact_heavy_excess_gt_Q": excess_gt_q,
            "exact_max_weight_gt_Q": max_w_gt_q,
            "exact_H3_count_gt_Q": len(triple_gt_q),
            "exact_2diff_candidate_count_gt_Q": len(cand_triple_gt_q),
            "largest_heavy_primes_gt_Q_sample": [
                {"q": p, "w": heavy_weights[p]} for p in heavy_gt_q[-10:]
            ],
            "triple_primes_gt_Q_sample": [
                {"q": p, "w": heavy_weights[p]} for p in triple_gt_q[-10:]
            ],
            "universal_cutoff_free_claim": (
                f"For ALL primes q > {q_cut} not dividing 6, at most "
                f"{len(heavy_gt_q)} primes satisfy w_q(S) >= 2 (analytic upper bound "
                f"{analytic_log_bounds[q_cut]['log_D_star_sum']} via D*, "
                f"{analytic_log_bounds[q_cut]['log_D_sum']} via D), "
                f"at most {len(triple_gt_q)} satisfy w_q(S) >= 3, "
                f"max w_q(S) = {max_w_gt_q}, and sum_{{q>{q_cut}}} (w_q(S)-1) = {excess_gt_q}."
            ),
        }

    # Verify analytic bound >= exact count for every cutoff.
    for q_cut in cutoffs:
        row = cutoff_results[str(q_cut)]
        exact_h2 = int(row["exact_H2_count_gt_Q"])
        b_star = int(row["analytic_H2_bound_log_D_star"])
        b_raw = int(row["analytic_H2_bound_log_D"])
        if b_star < exact_h2 or b_raw < b_star:
            raise RuntimeError(
                f"Bound ordering violation for n={n_val}, Q={q_cut}: "
                f"exact={exact_h2}, b_star={b_star}, b_raw={b_raw}"
            )

    return {
        "n": n_val,
        "side": side,
        "grid_points": side * side,
        "canonical_diff_classes": len(diffs),
        "max_D": str(max_d),
        "max_D_bits": max_d.bit_length(),
        "max_D_log10": round(math.log10(max_d), 4),
        "max_D_star": str(max_d_star),
        "exact_total_heavy_primes": len(sorted_heavy),
        "exact_total_triple_primes": len(triple_primes),
        "exact_total_heavy_excess": total_heavy_excess,
        "max_weight_overall": max_weight_all,
        "q_max_heavy": sorted_heavy[-1] if sorted_heavy else None,
        "q_max_triple": triple_primes[-1] if triple_primes else None,
        "top_10_largest_heavy_primes": top_largest,
        "top_10_heaviest_primes": top_heaviest,
        "cutoffs": cutoff_results,
    }


def wave102_cutoff_diagnosis() -> Dict[str, object]:
    """Quantify why the Wave 102 additive bound broke between 50k and 200k."""
    def prime_count_upto(limit: int) -> int:
        return int(sympy.primepi(limit))

    pi_25k = prime_count_upto(25000)
    pi_50k = prime_count_upto(50000)
    pi_100k = prime_count_upto(100000)
    pi_200k = prime_count_upto(200000)
    pi_1m = prime_count_upto(1000000)

    return {
        "prime_counts": {
            "pi_25000": pi_25k,
            "pi_50000": pi_50k,
            "pi_100000": pi_100k,
            "pi_200000": pi_200k,
            "pi_1000000": pi_1m,
            "delta_50k_to_200k": pi_200k - pi_50k,
            "ratio_200k_to_50k": round(pi_200k / pi_50k, 4),
        },
        "root_cause": (
            "The Wave 102 additive bound B_rem(P u Q, S) <= B_rem(P, S) + sum_{q in Q} w_q(S) "
            "sums over ALL external primes q in Q, including singleton primes with w_q(S) = 1. "
            "Decomposing sum_{q in Q} w_q(S) = |Q| + sum_{q in Q} (w_q(S) - 1) shows that "
            "the first term |Q| ~ Q / log(Q) diverges as the upper cutoff Q -> infinity, "
            "even when every added prime has w_q(S) = 1."
        ),
        "wave102_observed_failures": [
            {"L": 10004400, "q_lower": ">1000", "reported_K": 40, "actual_sum_le_200k": 278, "strict_gap": 278},
            {"L": 10208880, "q_lower": ">1000", "reported_K": 62, "actual_sum_le_200k": 390, "strict_gap": 390},
            {"L": 10462320, "q_lower": ">500", "reported_K": 48, "actual_sum_le_200k": 394, "strict_gap": 394},
            {"L": 10462320, "q_lower": ">1000", "reported_K": 63, "actual_sum_le_200k": 395, "strict_gap": 394},
        ],
        "wave102_reconstructed_cutoffs": {
            "25000": {"K_matches": "20/21", "weight_sum_matches": "17/21"},
            "50000": {"K_matches": "21/21", "weight_sum_matches": "21/21"},
            "100000": {"K_matches": "21/21", "weight_sum_matches": "17/21"},
        },
        "global_cutoff_free_replacement": (
            "For ANY finite subset Q of external primes > Q0 not dividing 6 with K = |Q|: "
            "sum_{q in Q} w_q(S) <= K + sum_{q > Q0, q nmid 6, q in H(S)} (w_q(S) - 1), "
            "where H(S) = {q > 3 prime : q | lcm D(da, db)} is finite. The heavy-fibre "
            "excess sum_{q > Q0} (w_q(S) - 1) is strictly finite and cutoff-free; once "
            "Q0 >= q_max(S), every external prime q > Q0 satisfies w_q(S) = 1 identically, "
            "so sum_{q in Q} w_q(S) = K exactly with zero upper cutoff."
        ),
    }


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Cutoff-free finite-difference heavy-fibre tail bound calculator."
    )
    parser.add_argument(
        "--out",
        default=DEFAULT_OUT,
        help="Path to write JSON report.",
    )
    parser.add_argument(
        "--n-values",
        default=",".join(str(x) for x in DEFAULT_N_VALUES),
        help="Comma-separated grid_1x1(n) values.",
    )
    parser.add_argument(
        "--cutoffs",
        default=",".join(str(x) for x in DEFAULT_CUTOFFS),
        help="Comma-separated lower prime cutoffs Q.",
    )
    args = parser.parse_args()

    t0 = time.perf_counter()
    n_values = [int(x.strip()) for x in args.n_values.split(",") if x.strip()]
    cutoffs = [int(x.strip()) for x in args.cutoffs.split(",") if x.strip()]

    # Pool all unique D*(da, db) across all grids so each integer is factored once.
    max_side = max(math.isqrt(n_val) + 1 for n_val in n_values)
    all_diffs = canonical_differences(max_side, max_side)
    all_d_stars = [strip_2_3(d_val) for _, _, d_val in all_diffs]
    factor_map = batch_factor_integers(all_d_stars)

    t_fact = time.perf_counter()

    grid_reports = [analyze_grid(n_val, cutoffs, factor_map) for n_val in n_values]
    t_end = time.perf_counter()

    report = {
        "schema": "w103_track2_finite_diff_tail_v1",
        "theorem_statement": {
            "name": "Cutoff-Free Finite-Difference Heavy-Fibre Theorem",
            "setup": (
                "S = {(a, b) : 0 <= a < A, 0 <= b < B}, q prime with q nmid 6, "
                "w_q(S) = max_r |{(a,b) in S : 2^a 3^b == r (mod q)}|."
            ),
            "canonical_difference_count": "(2A - 1)(2B - 1)/2 - 1/2 = (A-1)+(B-1)+2(A-1)(B-1)",
            "part_1_heavy_iff": (
                "w_q(S) >= 2 iff q | D(da, db) for some canonical (da, db) in D(S), "
                "where D(da, db) = |2^da 3^db - 1| if da*db >= 0, |2^|da| - 3^|db|| if da*db < 0."
            ),
            "part_2_analytic_tail_bound": (
                "For every Q > 1, H_2(S, Q) := #{q > Q prime, q nmid 6 : w_q(S) >= 2} "
                "<= sum_{d in D(S)} floor(log(D*(d)) / log(Q)) "
                "<= sum_{d in D(S)} floor(log(D(d)) / log(Q))."
            ),
            "part_3_triple_2diff_gcd_lemma": (
                "Every prime q nmid 6 with w_q(S) >= 3 divides gcd(D(d1), D(d2)) for at least "
                "two DISTINCT canonical differences d1 != d2 in D(S)."
            ),
            "part_4_global_additive_split": (
                "For any finite external prime set Q disjoint from {2, 3} with min(Q) > Q0 and |Q| = K: "
                "sum_{q in Q} w_q(S) <= K + sum_{q > Q0, q in H(S)} (w_q(S) - 1), "
                "where the excess term is strictly finite and independent of max(Q)."
            ),
        },
        "verification": {
            "python_optimizations_safe": True,
            "assert_statements_count": 0,
            "factorization_method": "GNU coreutils `factor` (with sympy.factorint fallback) + exact product & sympy.isprime verification",
            "unique_D_star_factored": len(factor_map),
            "max_side": max_side,
            "timing_seconds": {
                "factorization": round(t_fact - t0, 3),
                "analysis": round(t_end - t_fact, 3),
                "total": round(t_end - t0, 3),
            },
        },
        "wave102_diagnosis": wave102_cutoff_diagnosis(),
        "grids": grid_reports,
    }

    payload = json.dumps(report, indent=2) + "\n"
    if args.out:
        out_path = Path(args.out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(payload, encoding="utf-8")
        print(f"Wrote {out_path} in {t_end - t0:.3f}s (factored {len(factor_map)} unique D* values)")
    else:
        print(payload, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
