#!/usr/bin/env python3
"""Wave 105 Track 3: True Reciprocal A/B H3 Bridge and Finite Local-Cover Census.

Computes exact reciprocal-product series directly from their definitions:
    A(t) = prod_{x in A} (1 - x*t)^{-1} = sum_{k>=0} h_k(A) t^k   (mod q)
    B(t) = prod_{y in B} (1 - y*t)^{-1} = sum_{k>=0} h_k(B) t^k   (mod q)
    C(t) = prod_{u in C} (1 - u*t)      = sum_{k>=0} (-1)^k e_k(C) t^k (mod q)
    D(t) = prod_{v in D} (1 - v*t)      = sum_{k>=0} (-1)^k e_k(D) t^k (mod q)

Scope guardrail:
    Local F_q cover statistics and reciprocal-series diagnostics do NOT close
    Issue #4 or resolve global Erdos Problem #203.
"""

from __future__ import annotations

import argparse
import itertools
import json
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def poly_inv_from_set(S: Sequence[int], q: int) -> List[int]:
    """Return coefficients of prod_{x in S} (1 - x*t) mod q."""
    poly = [1]
    for x in S:
        xm = x % q
        nxt = [0] * (len(poly) + 1)
        for i, coeff in enumerate(poly):
            nxt[i] = (nxt[i] + coeff) % q
            nxt[i + 1] = (nxt[i + 1] - coeff * xm) % q
        poly = nxt
    return poly


def geometric_moments(S: Sequence[int], max_k: int, q: int) -> List[int]:
    """Compute h_k(S) mod q by multiplying geometric series prod_{x in S} (1-xt)^{-1}."""
    coeffs = [1] + [0] * max_k
    for x in sorted(S):
        xm = x % q
        nxt = [0] * (max_k + 1)
        for i in range(max_k + 1):
            acc = 0
            p_pow = 1
            for j in range(i + 1):
                acc = (acc + coeffs[i - j] * p_pow) % q
                p_pow = (p_pow * xm) % q
            nxt[i] = acc
        coeffs = nxt
    return coeffs


def reciprocal_series_via_inversion(inv_poly: Sequence[int], max_k: int, q: int) -> List[int]:
    """Invert inv_poly (with inv_poly[0] == 1) mod q up to degree max_k."""
    require(len(inv_poly) >= 1 and inv_poly[0] % q == 1, "inv_poly[0] must be 1 mod q")
    h = [1] + [0] * max_k
    deg = len(inv_poly) - 1
    for k in range(1, max_k + 1):
        acc = 0
        upper = min(k, deg)
        for j in range(1, upper + 1):
            acc = (acc + inv_poly[j] * h[k - j]) % q
        h[k] = (-acc) % q
    return h


def recurrence_residuals(inv_poly: Sequence[int], h: Sequence[int], q: int) -> List[int]:
    """Check sum_{j=0}^{deg} inv_poly[j] * h[k-j] == 0 (mod q) for k >= deg+1."""
    deg = len(inv_poly) - 1
    res: List[int] = []
    for k in range(deg + 1, len(h)):
        val = 0
        for j in range(deg + 1):
            val = (val + inv_poly[j] * h[k - j]) % q
        res.append(val)
    return res


def power_sum(S: Sequence[int], r: int, q: int) -> int:
    return sum(pow(x % q, r, q) for x in S) % q


def legendre_symbol(a: int, q: int) -> int:
    """Return Legendre symbol (a/q) in {-1, 0, 1} for odd prime q."""
    am = a % q
    if am == 0:
        return 0
    val = pow(am, (q - 1) // 2, q)
    return 1 if val == 1 else -1


def is_antipodal(S: Sequence[int], q: int) -> bool:
    st = {x % q for x in S}
    return all(((-x) % q) in st for x in st)


def verify_cover(A: Sequence[int], B: Sequence[int], C: Sequence[int], D: Sequence[int], m: int, q: int) -> Tuple[int, int]:
    """Return (covered_pairs, total_pairs) for condition (x+y in C) or (x+m*y in D) mod q."""
    Cs = {u % q for u in C}
    Ds = {v % q for v in D}
    total = len(A) * len(B)
    covered = 0
    for x in A:
        for y in B:
            if (x + y) % q in Cs or (x + m * y) % q in Ds:
                covered += 1
    return covered, total


def positive_control_q13() -> Dict[str, object]:
    """Verify the canonical q=13, m=2, (4,11,7,6) local cover positive control."""
    q = 13
    m = 2
    A = [1, 2, 11, 12]
    B = [y for y in range(q) if y not in (6, 7)]
    C = [0, 1, 2, 6, 7, 11, 12]
    D = [4, 5, 6, 7, 8, 9]

    covered, total = verify_cover(A, B, C, D, m, q)
    require(covered == 44 and total == 44, "q=13 positive control cover mismatch")

    max_k = 15
    a_geom = geometric_moments(A, max_k, q)
    b_geom = geometric_moments(B, max_k, q)
    inv_A = poly_inv_from_set(A, q)
    inv_B = poly_inv_from_set(B, q)
    c_poly = poly_inv_from_set(C, q)
    d_poly = poly_inv_from_set(D, q)

    a_inv = reciprocal_series_via_inversion(inv_A, max_k, q)
    b_inv = reciprocal_series_via_inversion(inv_B, max_k, q)
    require(a_geom == a_inv, "A geometric vs inversion mismatch")
    require(b_geom == b_inv, "B geometric vs inversion mismatch")

    res_A = recurrence_residuals(inv_A, a_geom, q)
    res_B = recurrence_residuals(inv_B, b_geom, q)
    require(all(v == 0 for v in res_A), "A recurrence residual nonzero")
    require(all(v == 0 for v in res_B), "B recurrence residual nonzero")

    targets_A = {"A6": a_geom[6], "A8": a_geom[8], "A12": a_geom[12], "A14": a_geom[14]}
    targets_B = {"B12": b_geom[12], "B14": b_geom[14]}
    require(targets_A == {"A6": 7, "A8": 3, "A12": 1, "A14": 5}, "A moment target mismatch")
    require(targets_B == {"B12": 1, "B14": 3}, "B moment target mismatch")

    a1 = a_geom[1]
    a2 = a_geom[2]
    b1 = b_geom[1]
    b2 = b_geom[2]
    p2_A = power_sum(A, 2, q)
    p2_B = power_sum(B, 2, q)

    # Active-slot proxy comparison for k in 2..6 (a=4, b=11)
    proxy_a_violations = [
        {"k": k, "true_Ak": a_geom[k], "proxy_truncated_zero": 0}
        for k in range(len(A) + 1, 15)
        if a_geom[k] != 0
    ]
    proxy_b_violations = [
        {"k": k, "true_Bk": b_geom[k], "proxy_truncated_zero": 0}
        for k in range(len(B) + 1, 15)
        if b_geom[k] != 0
    ]

    return {
        "q": q,
        "m": m,
        "sizes": [len(A), len(B), len(C), len(D)],
        "A": A,
        "B": B,
        "C": C,
        "D": D,
        "covered_pairs": covered,
        "total_pairs": total,
        "all_covered": covered == total,
        "A_moments_0_15": a_geom,
        "B_moments_0_15": b_geom,
        "C_poly_coeffs": c_poly,
        "D_poly_coeffs": d_poly,
        "targets_A": targets_A,
        "targets_B": targets_B,
        "geom_equals_inversion_A": a_geom == a_inv,
        "geom_equals_inversion_B": b_geom == b_inv,
        "recurrence_residuals_A_all_zero": all(v == 0 for v in res_A),
        "recurrence_residuals_B_all_zero": all(v == 0 for v in res_B),
        "A1_mod_q": a1,
        "B1_mod_q": b1,
        "C1_mod_q": power_sum(C, 1, q),
        "D1_mod_q": power_sum(D, 1, q),
        "A_is_antipodal": is_antipodal(A, q),
        "A_odd_moments_all_zero": all(a_geom[k] == 0 for k in range(1, max_k + 1, 2)),
        "v2_diagnostics": {
            "h2_A": a2,
            "h2_B": b2,
            "p2_A": p2_A,
            "p2_B": p2_B,
            "legendre_h2_A": legendre_symbol(a2, q),
            "legendre_p2_A": legendre_symbol(p2_A, q),
            "legendre_h2_B": legendre_symbol(b2, q),
            "legendre_p2_B": legendre_symbol(p2_B, q),
        },
        "proxy_truncation_violations_A_k_le_14": proxy_a_violations,
        "proxy_truncation_violations_B_k_le_14": proxy_b_violations,
    }


def _bitmask_to_list(mask: int, q: int) -> List[int]:
    return [i for i in range(q) if (mask >> i) & 1]


def census_exhaustive_tight(q: int, m: int, max_a: Optional[int] = None, max_b: Optional[int] = None) -> Dict[str, object]:
    """Exhaustive census of tight non-trivial local covers (A, B, C, D_min) over F_q.

    Conditions:
        - |A| >= 2, |B| >= 2, |C| >= 1, |D_min| >= 1
        - c + d_min <= q (sub-q / balanced tight local cover regime)
        - D_min = {(x + m*y) mod q : x in A, y in B, (x + y) mod q not in C}
        - A translated/canonical? NO: we scan ALL subsets so A_1 mod q is NOT forced.
    """
    all_mask = (1 << q) - 1
    pop = [bin(i).count("1") for i in range(1 << q)]

    # Precompute sum table and shifted sum table for fast bitmask evaluation
    add_bit = [[1 << ((x + y) % q) for y in range(q)] for x in range(q)]
    mad_bit = [[1 << ((x + m * y) % q) for y in range(q)] for x in range(q)]

    hi_a = q - 1 if max_a is None else min(max_a, q - 1)
    hi_b = q - 1 if max_b is None else min(max_b, q - 1)

    total_tight = 0
    a1_zero_count = 0
    a1_zero_non_antipodal = 0
    b1_zero_count = 0
    both_a1_b1_zero = 0

    h2_a_zero = 0
    h2_a_sq = 0
    h2_a_nonsq = 0
    p2_a_zero = 0
    p2_a_sq = 0
    p2_a_nonsq = 0

    proxy_a_trunc_viol = 0
    proxy_b_trunc_viol = 0
    proxy_either_trunc_viol = 0
    proxy_testable_a_gt_2 = 0
    proxy_testable_b_gt_2 = 0

    examples_a1_zero: List[Dict[str, object]] = []
    examples_a1_zero_non_antipodal: List[Dict[str, object]] = []
    examples_p2_zero: List[Dict[str, object]] = []
    examples_p2_nonsq: List[Dict[str, object]] = []
    examples_proxy_viol: List[Dict[str, object]] = []

    # Cache moments by subset mask for speed
    a_mom_cache: Dict[int, List[int]] = {}

    def get_mom(mask: int) -> List[int]:
        cached = a_mom_cache.get(mask)
        if cached is None:
            lst = _bitmask_to_list(mask, q)
            cached = geometric_moments(lst, 6, q)
            a_mom_cache[mask] = cached
        return cached

    a_masks = [mask for mask in range(1, all_mask) if 2 <= pop[mask] <= hi_a]
    b_masks = [mask for mask in range(1, all_mask) if 2 <= pop[mask] <= hi_b]

    for a_mask in a_masks:
        A_list = _bitmask_to_list(a_mask, q)
        a_sz = len(A_list)
        a_mom = get_mom(a_mask)
        a1 = a_mom[1]
        a2 = a_mom[2]
        p2a = power_sum(A_list, 2, q)
        leg_h2a = legendre_symbol(a2, q)
        leg_p2a = legendre_symbol(p2a, q)
        anti_a = is_antipodal(A_list, q)
        a_has_nonzero_above_a = any(a_mom[k] != 0 for k in range(a_sz + 1, 7))

        for b_mask in b_masks:
            B_list = _bitmask_to_list(b_mask, q)
            b_sz = len(B_list)
            # Compute A+B mask and map each sum residue s to union of x+my
            sum_mask = 0
            # Map s -> bitmask of x+my for pairs with x+y=s
            by_sum: Dict[int, int] = {}
            for x in A_list:
                row_add = add_bit[x]
                row_mad = mad_bit[x]
                for y in B_list:
                    s = (x + y) % q
                    sum_mask |= row_add[y]
                    by_sum[s] = by_sum.get(s, 0) | row_mad[y]

            # Iterate only over non-empty proper subsets C of sum_mask
            sum_elems = _bitmask_to_list(sum_mask, q)
            n_sum = len(sum_elems)
            # Only enumerate subsets of sum_elems up to size q-1
            for c_sz in range(1, min(n_sum, q)):
                for c_tuple in itertools.combinations(sum_elems, c_sz):
                    c_mask = 0
                    for u in c_tuple:
                        c_mask |= (1 << u)
                    d_mask = 0
                    for s in sum_elems:
                        if not ((c_mask >> s) & 1):
                            d_mask |= by_sum[s]
                    d_sz = pop[d_mask]
                    if d_sz == 0 or c_sz + d_sz > q:
                        continue

                    total_tight += 1
                    b_mom = get_mom(b_mask)
                    b1 = b_mom[1]
                    b_has_nonzero_above_b = any(b_mom[k] != 0 for k in range(b_sz + 1, 7))

                    if a1 == 0:
                        a1_zero_count += 1
                        if not anti_a:
                            a1_zero_non_antipodal += 1
                            if len(examples_a1_zero_non_antipodal) < 5:
                                examples_a1_zero_non_antipodal.append({
                                    "q": q,
                                    "m": m,
                                    "sizes": [a_sz, b_sz, c_sz, d_sz],
                                    "A": A_list,
                                    "B": B_list,
                                    "C": list(c_tuple),
                                    "D": _bitmask_to_list(d_mask, q),
                                    "A1_mod_q": a1,
                                    "B1_mod_q": b1,
                                    "A_moments_0_6": a_mom,
                                    "B_moments_0_6": b_mom,
                                })
                        if len(examples_a1_zero) < 5:
                            examples_a1_zero.append({
                                "q": q,
                                "m": m,
                                "sizes": [a_sz, b_sz, c_sz, d_sz],
                                "A": A_list,
                                "B": B_list,
                                "C": list(c_tuple),
                                "D": _bitmask_to_list(d_mask, q),
                                "A1_mod_q": a1,
                                "B1_mod_q": b1,
                                "A_is_antipodal": anti_a,
                                "A_moments_0_6": a_mom,
                            })
                    if b1 == 0:
                        b1_zero_count += 1
                        if a1 == 0:
                            both_a1_b1_zero += 1

                    if leg_h2a == 0:
                        h2_a_zero += 1
                    elif leg_h2a == 1:
                        h2_a_sq += 1
                    else:
                        h2_a_nonsq += 1

                    if leg_p2a == 0:
                        p2_a_zero += 1
                        if len(examples_p2_zero) < 3:
                            examples_p2_zero.append({
                                "q": q, "m": m, "sizes": [a_sz, b_sz, c_sz, d_sz],
                                "A": A_list, "B": B_list, "C": list(c_tuple), "D": _bitmask_to_list(d_mask, q),
                                "p2_A": p2a, "h2_A": a2,
                            })
                    elif leg_p2a == 1:
                        p2_a_sq += 1
                    else:
                        p2_a_nonsq += 1
                        if len(examples_p2_nonsq) < 3:
                            examples_p2_nonsq.append({
                                "q": q, "m": m, "sizes": [a_sz, b_sz, c_sz, d_sz],
                                "A": A_list, "B": B_list, "C": list(c_tuple), "D": _bitmask_to_list(d_mask, q),
                                "p2_A": p2a, "h2_A": a2,
                            })

                    if a_sz < 6:
                        proxy_testable_a_gt_2 += 1
                    if b_sz < 6:
                        proxy_testable_b_gt_2 += 1
                    if a_has_nonzero_above_a:
                        proxy_a_trunc_viol += 1
                    if b_has_nonzero_above_b:
                        proxy_b_trunc_viol += 1
                    if a_has_nonzero_above_a or b_has_nonzero_above_b:
                        proxy_either_trunc_viol += 1
                        if len(examples_proxy_viol) < 5:
                            examples_proxy_viol.append({
                                "q": q, "m": m, "sizes": [a_sz, b_sz, c_sz, d_sz],
                                "A": A_list, "B": B_list, "C": list(c_tuple), "D": _bitmask_to_list(d_mask, q),
                                "A_moments_0_6": a_mom,
                                "B_moments_0_6": b_mom,
                                "A1_mod_q": a1,
                            })

    return {
        "q": q,
        "m": m,
        "mode": "exhaustive_tight_c_plus_d_le_q",
        "size_bounds": {"a_min": 2, "a_max": hi_a, "b_min": 2, "b_max": hi_b},
        "total_tight_covers": total_tight,
        "A1_zero_count": a1_zero_count,
        "A1_zero_non_antipodal_count": a1_zero_non_antipodal,
        "B1_zero_count": b1_zero_count,
        "both_A1_B1_zero_count": both_a1_b1_zero,
        "h2_A_legendre": {"zero": h2_a_zero, "square": h2_a_sq, "nonsquare": h2_a_nonsq},
        "p2_A_legendre": {"zero": p2_a_zero, "square": p2_a_sq, "nonsquare": p2_a_nonsq},
        "proxy_truncation_violations": {
            "A_has_nonzero_hk_k_gt_a_up_to_6": proxy_a_trunc_viol,
            "B_has_nonzero_hk_k_gt_b_up_to_6": proxy_b_trunc_viol,
            "either_A_or_B_violates": proxy_either_trunc_viol,
            "testable_a_lt_6": proxy_testable_a_gt_2,
            "testable_b_lt_6": proxy_testable_b_gt_2,
        },
        "examples_A1_zero": examples_a1_zero,
        "examples_A1_zero_non_antipodal": examples_a1_zero_non_antipodal,
        "examples_p2_zero": examples_p2_zero,
        "examples_p2_nonsq": examples_p2_nonsq,
        "examples_proxy_violations": examples_proxy_viol,
    }


def census_structured_large_q(q: int, m: int, a_size: int, b_omit: int) -> Dict[str, object]:
    """Structured exact census for q in {11, 13}: antipodal A of size a_size vs B = F_q minus S (|S|=b_omit)."""
    half = list(range(1, (q + 1) // 2))
    pairs = [(x, q - x) for x in half]
    require(a_size % 2 == 0, "a_size must be even for antipodal scan")
    n_pairs = a_size // 2

    total_tight = 0
    a1_zero_count = 0
    b1_zero_count = 0
    p2_zero = 0
    p2_sq = 0
    p2_nonsq = 0
    h2_zero = 0
    h2_sq = 0
    h2_nonsq = 0
    proxy_a_viol = 0
    examples: List[Dict[str, object]] = []

    for chosen_pairs in itertools.combinations(pairs, n_pairs):
        A_list = sorted(v for pr in chosen_pairs for v in pr)
        a_mom = geometric_moments(A_list, 14, q)
        a1 = a_mom[1]
        a2 = a_mom[2]
        p2a = power_sum(A_list, 2, q)
        leg_p2 = legendre_symbol(p2a, q)
        leg_h2 = legendre_symbol(a2, q)
        a_viol = any(a_mom[k] != 0 for k in range(a_size + 1, 7))

        for omit in itertools.combinations(range(q), b_omit):
            omit_set = set(omit)
            B_list = [y for y in range(q) if y not in omit_set]
            sum_set = {(x + y) % q for x in A_list for y in B_list}
            # Test natural canonical C: symmetric/complemented subsets around sum_set?
            # Check exact tight cover with C = sum_set \ {t} (one step) and also C = F_q \ D for antipodal D
            # Specifically check C = A + {0} union ...? Use exact minimal D for antipodal C of size q - d_target
            d_target_range = range(1, min(q, 8))
            for d_sz in d_target_range:
                if d_sz % 2 == 0:
                    # Try contiguous symmetric interval around midpoints like D={4,5,6,7,8,9} for q=13
                    # center = q/2 -> start = (q - d_sz)//2 + 1
                    start = (q - d_sz) // 2 + 1
                    D_cand = {(start + i) % q for i in range(d_sz)}
                    C_min = {(x + y) % q for x in A_list for y in B_list if (x + m * y) % q not in D_cand}
                    if len(C_min) > 0 and len(C_min) + d_sz <= q:
                        total_tight += 1
                        if a1 == 0:
                            a1_zero_count += 1
                        b_mom = geometric_moments(B_list, 14, q)
                        if b_mom[1] == 0:
                            b1_zero_count += 1
                        if leg_p2 == 0:
                            p2_zero += 1
                        elif leg_p2 == 1:
                            p2_sq += 1
                        else:
                            p2_nonsq += 1
                        if leg_h2 == 0:
                            h2_zero += 1
                        elif leg_h2 == 1:
                            h2_sq += 1
                        else:
                            h2_nonsq += 1
                        if a_viol:
                            proxy_a_viol += 1
                        if len(examples) < 5:
                            examples.append({
                                "q": q, "m": m,
                                "sizes": [len(A_list), len(B_list), len(C_min), d_sz],
                                "A": A_list,
                                "B_omitted": list(omit),
                                "C": sorted(C_min),
                                "D": sorted(D_cand),
                                "A1_mod_q": a1,
                                "B1_mod_q": b_mom[1],
                                "A6_mod_q": a_mom[6],
                                "p2_A": p2a,
                                "h2_A": a2,
                                "legendre_p2_A": leg_p2,
                                "legendre_h2_A": leg_h2,
                            })

    return {
        "q": q,
        "m": m,
        "mode": f"structured_antipodal_a{a_size}_bomit{b_omit}_centered_D",
        "total_tight_covers": total_tight,
        "A1_zero_count": a1_zero_count,
        "B1_zero_count": b1_zero_count,
        "p2_A_legendre": {"zero": p2_zero, "square": p2_sq, "nonsquare": p2_nonsq},
        "h2_A_legendre": {"zero": h2_zero, "square": h2_sq, "nonsquare": h2_nonsq},
        "proxy_A_trunc_viol_k_le_6": proxy_a_viol,
        "examples": examples,
    }


def w103_proxy_diagnostic_counts() -> Dict[str, int]:
    """Reproduce the exact formal coordinate-count diagnostics from Wave 103/104."""
    tuples = [(4, 11, 7, 6), (2, 2, 2, 2), (3, 3, 3, 3), (4, 4, 4, 4), (5, 5, 5, 5), (3, 5, 4, 4), (4, 6, 5, 5)]
    missing_slots = sum(k > x or k > y for (x, y, _, _) in tuples for k in range(2, 7))
    total_slots = len(tuples) * 5
    formal_contra = sum(any(w % 2 == 0 for w in range(alpha + 1, k + 1)) for alpha in (2, 3, 4) for k in range(2, 7))
    total_formal = 3 * 5
    require(missing_slots == 17 and total_slots == 35, "missing slot diagnostic mismatch")
    require(formal_contra == 7 and total_formal == 15, "formal contra diagnostic mismatch")
    return {
        "missing_active_slots": missing_slots,
        "total_active_slot_checks": total_slots,
        "formal_recurrence_contradictions": formal_contra,
        "total_formal_recurrence_checks": total_formal,
    }


def run_all() -> Dict[str, object]:
    pos = positive_control_q13()
    diag = w103_proxy_diagnostic_counts()

    # Exact exhaustive tight covers for q=5 (all A, B sizes 2..4) and q=7 (A, B sizes 2..3 for speed + exactness)
    census_q5 = census_exhaustive_tight(5, 2)
    census_q7_small = census_exhaustive_tight(7, 2, max_a=3, max_b=3)
    census_q7_a4_b3 = census_exhaustive_tight(7, 2, max_a=4, max_b=3)

    # Structured exact census for q=11 and q=13 (antipodal A + large B, matching H3 geometry)
    census_q11_a4 = census_structured_large_q(11, 2, a_size=4, b_omit=2)
    census_q13_a4 = census_structured_large_q(13, 2, a_size=4, b_omit=2)

    return {
        "track": "Wave 105 Track 3 - Issue #4 True Reciprocal A/B H3 Bridge",
        "guardrail": (
            "Erdos Problem #203 and Issue #4 remain OPEN. "
            "Proxy eliminations are diagnostics only; this census tests actual F_q local covers."
        ),
        "positive_control_q13_m2": pos,
        "w103_proxy_diagnostics": diag,
        "finite_census": {
            "q5_m2_exhaustive": census_q5,
            "q7_m2_exhaustive_a2_3_b2_3": census_q7_small,
            "q7_m2_exhaustive_a2_4_b2_3": census_q7_a4_b3,
            "q11_m2_structured_antipodal_a4_bomit2": census_q11_a4,
            "q13_m2_structured_antipodal_a4_bomit2": census_q13_a4,
        },
        "proxy_vs_true_reciprocal_summary": {
            "failed_proxy_assumptions": [
                "TRUNCATION_ZERO_TAIL: assuming A_k = 0 for k > |A| or B_k = 0 for k > |B| fails on actual reciprocal series (e.g. q=13,m=2 positive control has A6=7, A8=3, A12=1, A14=5, B12=1, B14=3 mod 13).",
                "A1_NONZERO_PREMISE: the reviewed all-N full-row r1 theorem requires A_1 != 0 (mod q), which FAILS directly on the canonical q=13,m=2,(4,11,7,6) cover (A_1 = 0 mod 13) and on actual local covers at q=5,7,11,13.",
                "V2_NONZERO_SQUARE_NORMALIZATION: actual local covers induce v_2/p_2/h_2 values that can be 0 or nonsquares mod q; nonzero-square normalization is not universal.",
            ],
            "necessary_assumptions_for_r1_theorem": [
                "p >= 5, N >= 4, eps = 1",
                "A_1 = sum_{x in A} x != 0 (mod p) — MUST be checked independently per admissible cover",
                "Exact realization-aware linking of cover equations C(x+y)*D(x+my)=0 to the r1/r2 coefficient system (still open)",
            ],
        },
        "status": "PASS",
    }


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Wave 105 Track 3: True Reciprocal A/B H3 Bridge")
    parser.add_argument("--out", type=Path, default=None, help="Optional JSON output file path.")
    args = parser.parse_args(argv)

    report = run_all()
    payload = json.dumps(report, indent=2) + "\n"
    if args.out is not None:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(payload, encoding="utf-8")
    else:
        sys.stdout.write(payload)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
