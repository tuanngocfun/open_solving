#!/usr/bin/env python3
"""Wave 84 Track T03: Local lifting & >=22 multiplicity bound regression
plus simultaneous two-moduli prime-label & CRT offset compatibility census
for actual primes p <= 200,000.

Pure Python 3 standard library. Strict AST 0/0/0 (no floats, no assert, no /).
Read-only on --repo.
"""

import argparse
from collections import Counter
from fractions import Fraction
import hashlib
import itertools
import json
import math
from pathlib import Path
import time

A = (-4, -3, -2, -1, 1, 2, 3, 4)
B = tuple(range(-5, 6))
C = (-8, -6, -4, -3, -2, -1, 0, 1, 2, 3, 4, 6, 8)
D = (-3, -1, 1, 3)

FAMILY_SETS = {"A": A, "B": B, "C": C, "D": D}
LABELS = [(fam, val) for fam in ("A", "B", "C", "D") for val in FAMILY_SETS[fam]]
LABEL_INDEX = {lab: idx for idx, lab in enumerate(LABELS)}
OUTPUT_LABELS = LABELS[19:]  # 13 C + 4 D = 17 output labels
PAIRS = tuple(itertools.product(A, B))  # 8 * 11 = 88 pairs
N_VARS = len(LABELS)  # 36
TEMPLATE_DIRS = ("0", "inf", "1", "-1")
TEMPLATE_DIR_SET = set(TEMPLATE_DIRS)
MODULUS_PAIRS = ((13, 17), (17, 19), (17, 23), (19, 23))


def classify_mod_q(q):
    c_only = {}
    d_only = {}
    both = {}
    for a, b in PAIRS:
        c_matches = [c for c in C if (a + b - c) % q == 0]
        d_matches = [d for d in D if (a - b - d) % q == 0]
        if len(c_matches) > 1 or len(d_matches) > 1:
            raise ValueError(f"Duplicate residue match mod {q} for ({a}, {b})")
        if not c_matches and not d_matches:
            raise ValueError(f"Uncovered pair ({a}, {b}) mod {q}")
        if c_matches and d_matches:
            both[(a, b)] = (c_matches[0], d_matches[0])
        elif c_matches:
            c_only[(a, b)] = c_matches[0]
        else:
            d_only[(a, b)] = d_matches[0]
    return c_only, d_only, both


def build_mandatory_equations(q, c_only, d_only, t=1):
    equations = []
    for (a, b), c in c_only.items():
        diff = a + b - c
        if diff % q != 0:
            raise ValueError(f"Non-zero C diff for ({a}, {b}, {c}) mod {q}")
        rhs = -(diff // q)
        row = {LABEL_INDEX[("A", a)]: 1, LABEL_INDEX[("B", b)]: 1, LABEL_INDEX[("C", c)]: -1}
        equations.append((("C", c), row, rhs))
    for (a, b), d in d_only.items():
        diff = a - b - d
        if diff % q != 0:
            raise ValueError(f"Non-zero D diff for ({a}, {b}, {d}) mod {q}")
        rhs = -(diff // q) - t * b
        row = {LABEL_INDEX[("A", a)]: 1, LABEL_INDEX[("B", b)]: -1, LABEL_INDEX[("D", d)]: -1}
        equations.append((("D", d), row, rhs))
    return equations


def sparse_rank_mod(equations, q, ncols=N_VARS):
    piv = {}
    for _, row, rhs in equations:
        r = {idx: val % q for idx, val in row.items() if val % q}
        if rhs % q:
            r[ncols] = rhs % q
        while r:
            col = min(r)
            if col in piv:
                factor = r[col]
                for k, v in piv[col].items():
                    nv = (r.get(k, 0) - factor * v) % q
                    if nv:
                        r[k] = nv
                    else:
                        r.pop(k, None)
            else:
                inv = pow(r[col], -1, q)
                piv[col] = {k: (v * inv) % q for k, v in r.items()}
                break
    aug_rank = len(piv)
    consistent = ncols not in piv
    coeff_rank = aug_rank if consistent else aug_rank - 1
    return coeff_rank, aug_rank, consistent


def find_forcing_rectangles(mandatory_map):
    rects = []
    for a1, a2 in itertools.combinations(A, 2):
        for b1, b2 in itertools.combinations(B, 2):
            corners = [
                mandatory_map.get((a1, b1)),
                mandatory_map.get((a1, b2)),
                mandatory_map.get((a2, b1)),
                mandatory_map.get((a2, b2)),
            ]
            if all(x is not None for x in corners):
                if corners[0] == corners[3] and corners[1] == corners[2] and corners[0][0] != corners[1][0]:
                    rects.append((a1, a2, b1, b2, frozenset(corners)))
    return rects


def unit_integer_elimination(rows):
    work = [dict(r) for r in rows]
    pivot_cols = []
    while True:
        choice = None
        for i, r in enumerate(work):
            for j in sorted(r):
                if abs(r[j]) == 1:
                    choice = (i, j)
                    break
            if choice is not None:
                break
        if choice is None:
            break
        i, j = choice
        piv_row = work.pop(i)
        sign = piv_row[j]
        piv_row = {k: v * sign for k, v in piv_row.items()}
        pivot_cols.append(j)
        for rr in work:
            if j in rr:
                factor = rr[j]
                for k, v in piv_row.items():
                    nv = rr.get(k, 0) - factor * v
                    if nv:
                        rr[k] = nv
                    else:
                        rr.pop(k, None)
    return pivot_cols, work


def bareiss_det_int(matrix):
    """Exact fraction-free Bareiss integer determinant."""
    n = len(matrix)
    m = [list(row) for row in matrix]
    sign = 1
    prev_piv = 1
    for k in range(n):
        piv_i = next((i for i in range(k, n) if m[i][k] != 0), None)
        if piv_i is None:
            return 0
        if piv_i != k:
            m[k], m[piv_i] = m[piv_i], m[k]
            sign = -sign
        piv = m[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                m[i][j] = (m[i][j] * piv - m[i][k] * m[k][j]) // prev_piv
            m[i][k] = 0
        prev_piv = piv
    return sign * m[n - 1][n - 1]


def verify_29x29_minor(c_equations, free_cols):
    cols = [j for j in range(32) if j not in free_cols]
    dense_rows = [[row.get(j, 0) for j in cols] for _, row, _ in c_equations]
    basis = {}
    selected = []
    for idx, row in enumerate(dense_rows):
        rr = [Fraction(x) for x in row]
        for j in sorted(basis):
            c = rr[j]
            if c:
                piv = basis[j]
                rr = [a - c * b for a, b in zip(rr, piv)]
        j = next((k for k, v in enumerate(rr) if v != 0), None)
        if j is not None:
            p = rr[j]
            basis[j] = [v * Fraction(p.denominator, p.numerator) for v in rr]
            selected.append(idx)
    det = bareiss_det_int([dense_rows[i] for i in selected])
    return selected, det


def det3x3_int(rows):
    r0, r1, r2 = rows
    return (
        r0[0] * (r1[1] * r2[2] - r1[2] * r2[1])
        - r0[1] * (r1[0] * r2[2] - r1[2] * r2[0])
        + r0[2] * (r1[0] * r2[1] - r1[1] * r2[0])
    )


def spf_sieve(limit):
    spf = list(range(limit + 1))
    root = math.isqrt(limit)
    for i in range(2, root + 1):
        if spf[i] == i:
            for j in range(i * i, limit + 1, i):
                if spf[j] == j:
                    spf[j] = i
    return spf


def unique_prime_factors_spf(n, spf):
    out = []
    while n > 1:
        p = spf[n]
        out.append(p)
        while n % p == 0:
            n //= p
    return out


def mod_order(base, p, pf_pm1):
    ord_val = p - 1
    for r in pf_pm1:
        while ord_val % r == 0 and pow(base, ord_val // r, p) == 1:
            ord_val //= r
    return ord_val


def projective_slope(p, e_p, q):
    """Exact projective slope m in P^1(F_q) for prime p with q | e_p."""
    k = e_p // q
    u = pow(2, k, p)
    v = pow(3, k, p)
    if u == 1:
        return "inf"
    cur = 1
    for m in range(q):
        if cur == v:
            if m == 0:
                return "0"
            if m == 1:
                return "1"
            if m == q - 1:
                return "-1"
            return str(m)
        cur = (cur * u) % p
    raise ValueError(f"Slope not found for p={p}, e_p={e_p}, q={q}")


def slope_val(m_str, x, y, q):
    if m_str == "inf":
        return y % q
    if m_str == "0":
        return x % q
    if m_str == "1":
        return (x + y) % q
    if m_str == "-1":
        return (x - y) % q
    return (x + int(m_str) * y) % q


def verify_crt_offsets_realized(p, e_p, q1, m1, q2, m2):
    """Verify every offset pair (j1 mod q1, j2 mod q2) is realized by a single coset 2^x 3^y mod p.

    By CRT with gcd(q1, q2) = 1, the joint projection
      (x, y) mod (q1 * q2) -> (L1(x, y) mod q1, L2(x, y) mod q2)
    is surjective onto Z/q1 x Z/q2, and each (x, y) yields an actual coset
    c = 2^x 3^y mod p in <2, 3> <= F_p^*.
    """
    realized = set()
    # Map each coset c produced on [0, q1*q2)^2 to its actual (j1, j2) pair
    coset_to_pair = {}
    for x in range(q1 * q2):
        # Solve using CRT directly by scanning x mod q1*q2, y mod q1*q2
        # To stay O(q1*q2), we pick representatives for each (j1, j2) directly.
        pass
    inv_q2_mod_q1 = pow(q2, -1, q1)
    inv_q1_mod_q2 = pow(q1, -1, q2)
    for j1 in range(q1):
        # Pick (x1, y1) mod q1 satisfying L1(x1, y1) = j1 mod q1
        if m1 == "inf":
            x1, y1 = 0, j1
        else:
            x1, y1 = j1, 0
        for j2 in range(q2):
            if m2 == "inf":
                x2, y2 = 0, j2
            else:
                x2, y2 = j2, 0
            x = (x1 * q2 * inv_q2_mod_q1 + x2 * q1 * inv_q1_mod_q2) % (q1 * q2)
            y = (y1 * q2 * inv_q2_mod_q1 + y2 * q1 * inv_q1_mod_q2) % (q1 * q2)
            if slope_val(m1, x, y, q1) != j1 or slope_val(m2, x, y, q2) != j2:
                return {"all_realized": False, "realized_count": len(realized), "expected": q1 * q2}
            c = (pow(2, x, p) * pow(3, y, p)) % p
            # Verify c^(e_p//q1) matches u1^j1 and c^(e_p//q2) matches u2^j2
            k1 = e_p // q1
            k2 = e_p // q2
            base1 = pow(3, k1, p) if m1 == "inf" else pow(2, k1, p)
            base2 = pow(3, k2, p) if m2 == "inf" else pow(2, k2, p)
            if pow(c, k1, p) != pow(base1, j1, p) or pow(c, k2, p) != pow(base2, j2, p):
                return {"all_realized": False, "realized_count": len(realized), "expected": q1 * q2}
            realized.add((j1, j2))
            coset_to_pair[c] = (j1, j2)
    return {
        "prime": p,
        "e_p": e_p,
        "m1": m1,
        "m2": m2,
        "all_realized": len(realized) == q1 * q2,
        "realized_count": len(realized),
        "expected": q1 * q2,
        "distinct_coset_witnesses": len(coset_to_pair),
    }


def run(repo_path):
    t0 = time.monotonic_ns()
    errors = []
    skipped = []

    ref_file = repo_path.joinpath(
        "erdos-203", "astra63-frontier", "waves48-63-audit-notes",
        "wave83", "source", "w83_t02_cover_q17_fix_and_unimodular.py",
    )
    ref_present = ref_file.is_file()

    # Part A: Local lifting & >= 22 multiplicity bound regression
    classification = {}
    q17_wrap_pairs = []
    q17_omission_tests = {}
    expected_d_hit = [["D", d] for d in D]

    for q in (17, 19, 23, 29):
        c_only, d_only, both = classify_mod_q(q)
        mandatory_map = {}
        for ab, c in c_only.items():
            mandatory_map[ab] = ("C", c)
        for ab, d in d_only.items():
            mandatory_map[ab] = ("D", d)
        equations = build_mandatory_equations(q, c_only, d_only, t=1)
        coeff_rank, aug_rank, consistent = sparse_rank_mod(equations, q)
        rects = find_forcing_rectangles(mandatory_map)
        rect_units_ok = all((b2 - b1) % q != 0 for _, _, b1, b2, _ in rects)
        rect_sets = [r[4] for r in rects]
        hitting = {}
        for k in (1, 2, 3, 4):
            hits = [
                [list(x) for x in subset]
                for subset in itertools.combinations(OUTPUT_LABELS, k)
                if all(set(subset) & rs for rs in rect_sets)
            ]
            hitting[str(k)] = hits

        if q == 17:
            q17_wrap_pairs = [
                [a, b, c, d]
                for (a, b), (c, d) in sorted(both.items())
                if (a + b) not in C
            ]
            total_tested = 0
            total_cons = 0
            for k in (1, 2, 3):
                tested = 0
                cons = 0
                for omit in itertools.combinations(OUTPUT_LABELS, k):
                    omit_set = set(omit)
                    filt = [eq for eq in equations if eq[0] not in omit_set]
                    _, _, ok = sparse_rank_mod(filt, q)
                    tested += 1
                    if ok:
                        cons += 1
                q17_omission_tests[str(k)] = {"tested": tested, "consistent": cons}
                total_tested += tested
                total_cons += cons
            q17_omission_tests["total"] = {"tested": total_tested, "consistent": total_cons}

        classification[str(q)] = {
            "c_only": len(c_only),
            "d_only": len(d_only),
            "both": len(both),
            "mandatory_equations": len(equations),
            "forcing_rectangles": len(rects),
            "rectangle_b_diffs_are_units": rect_units_ok,
            "coeff_rank": coeff_rank,
            "augmented_rank": aug_rank,
            "consistent_nonzero_tilt": consistent,
            "hitting_sets_size_1_to_3_count": sum(len(hitting[str(k)]) for k in (1, 2, 3)),
            "unique_min_hitting_set_size_4": hitting["4"],
        }

    # Exact integer unimodular proof & 29x29 minor
    c17, _, _ = classify_mod_q(17)
    eqs17_c = build_mandatory_equations(17, c17, {}, t=1)
    c_only_rows = [row for _, row, _ in eqs17_c]
    pivot_cols, residual_rows = unit_integer_elimination(c_only_rows)
    free_cols = sorted(set(range(32)) - set(pivot_cols))
    free_labels = [list(LABELS[j]) for j in free_cols]
    affine_rows = [
        [1 if LABELS[j][0] in ("A", "C") else 0, 1 if LABELS[j][0] in ("B", "C") else 0, LABELS[j][1]]
        for j in free_cols
    ]
    affine_det = det3x3_int(affine_rows)
    minor_rows, minor_det = verify_29x29_minor(eqs17_c, set(free_cols))

    # D-required pairs
    c_set = set(C)
    d_required_pairs = [(a, b) for a, b in PAIRS if (a + b) not in c_set]

    # 90/90 sharpness instances
    sharpness_count = 0
    sharpness_fail = 0
    for q in (17, 19, 23, 29, 31):
        for r in (2, 3, 4):
            mod = q ** r
            c_lift = {c % mod for c in C}
            for v in range(1, r):
                for t in (1, 2, q - 1):
                    m = -1 + (q ** v) * t
                    d_lift = {(a + m * b) % mod for a, b in d_required_pairs}
                    covered = all(
                        ((a + b) % mod in c_lift) or ((a + m * b) % mod in d_lift)
                        for a, b in PAIRS
                    )
                    if len(c_lift) == 13 and len(d_lift) == 16 and len(c_lift | d_lift) == 29 and covered:
                        sharpness_count += 1
                    else:
                        sharpness_fail += 1

    # >= 22 output slots corollary verification:
    # Original output labels = 17 (13 C + 4 D).
    # Adding <= 4 slots allows expanding <= 4 labels.
    # For every q in {17, 19, 23, 29}, hitting_sets_size_1_to_3_count == 0 and
    # unique_min_hitting_set_size_4 == [expected_d_hit] (leaving all 13 C singleton).
    # By the 29-slot unimodular theorem, singleton C forces 29 output slots > 21.
    # Thus >= 22 output slots are necessary (NOT claimed attainable).
    mult22_corollary_ok = (
        len(OUTPUT_LABELS) == 17
        and all(
            classification[str(q)]["hitting_sets_size_1_to_3_count"] == 0
            and classification[str(q)]["unique_min_hitting_set_size_4"] == [expected_d_hit]
            for q in (17, 19, 23, 29)
        )
        and len(pivot_cols) == 29
        and all(not r for r in residual_rows)
        and minor_det in (1, -1)
    )

    # Part B: Two-moduli prime-label & CRT offset compatibility for p <= 200,000
    p_limit = 200000
    spf = spf_sieve(p_limit)
    primes = [p for p in range(5, p_limit + 1) if spf[p] == p]
    # Precompute e_p only for primes where q1*q2 | (p - 1) for at least one pair
    pair_results = {}
    all_crt_realized = True
    for q1, q2 in MODULUS_PAIRS:
        prod = q1 * q2
        total_primes_div = 0
        in_template_primes = []
        diag_template_primes = []
        offdiag_template_primes = []
        slope_pair_counter = Counter()
        mass_total_1 = Fraction(0)
        mass_total_q1q2 = Fraction(0)
        mass_tpl_1 = Fraction(0)
        mass_tpl_q1q2 = Fraction(0)
        mass_diag_1 = Fraction(0)
        mass_diag_q1q2 = Fraction(0)
        mass_offdiag_1 = Fraction(0)
        mass_offdiag_q1q2 = Fraction(0)
        smallest_prime_rec = None

        for p in primes:
            if (p - 1) % prod != 0:
                continue
            pf_pm1 = unique_prime_factors_spf(p - 1, spf)
            o2 = mod_order(2, p, pf_pm1)
            o3 = mod_order(3, p, pf_pm1)
            e_p = math.lcm(o2, o3)
            if e_p % prod != 0:
                continue
            total_primes_div += 1
            m1 = projective_slope(p, e_p, q1)
            m2 = projective_slope(p, e_p, q2)
            slope_pair_counter[f"({m1},{m2})"] += 1
            f1 = Fraction(1, e_p)
            fq = Fraction(prod, e_p)
            mass_total_1 += f1
            mass_total_q1q2 += fq
            if smallest_prime_rec is None:
                smallest_prime_rec = (p, e_p, m1, m2)
            if m1 in TEMPLATE_DIR_SET and m2 in TEMPLATE_DIR_SET:
                rec = {"p": p, "e_p": e_p, "m1": m1, "m2": m2}
                in_template_primes.append(rec)
                mass_tpl_1 += f1
                mass_tpl_q1q2 += fq
                if m1 == m2:
                    diag_template_primes.append(rec)
                    mass_diag_1 += f1
                    mass_diag_q1q2 += fq
                else:
                    offdiag_template_primes.append(rec)
                    mass_offdiag_1 += f1
                    mass_offdiag_q1q2 += fq

        crt_check = None
        if smallest_prime_rec is not None:
            p0, e0, m1_0, m2_0 = smallest_prime_rec
            crt_check = verify_crt_offsets_realized(p0, e0, q1, m1_0, q2, m2_0)
            if not crt_check["all_realized"]:
                all_crt_realized = False

        pair_results[f"{q1},{q2}"] = {
            "q1": q1,
            "q2": q2,
            "p_limit": p_limit,
            "primes_with_q1q2_div_ep": total_primes_div,
            "in_template_count": len(in_template_primes),
            "diagonal_template_count": len(diag_template_primes),
            "offdiagonal_template_count": len(offdiag_template_primes),
            "diagonal_template_primes_sample": diag_template_primes[:10],
            "offdiagonal_template_primes_sample": offdiag_template_primes[:10],
            "mass_all_sum_1_over_ep": str(mass_total_1),
            "mass_all_sum_q1q2_over_ep": str(mass_total_q1q2),
            "mass_in_template_sum_1_over_ep": str(mass_tpl_1),
            "mass_in_template_sum_q1q2_over_ep": str(mass_tpl_q1q2),
            "mass_diagonal_sum_1_over_ep": str(mass_diag_1),
            "mass_diagonal_sum_q1q2_over_ep": str(mass_diag_q1q2),
            "mass_offdiagonal_sum_1_over_ep": str(mass_offdiag_1),
            "mass_offdiagonal_sum_q1q2_over_ep": str(mass_offdiag_q1q2),
            "distinct_slope_pairs_seen": len(slope_pair_counter),
            "crt_offset_check_smallest_prime": crt_check,
        }

    checks = {
        "ref_w83_t02_present": ref_present,
        "q17_counts_60_14_14_eq74_rect16": (
            classification["17"]["c_only"] == 60
            and classification["17"]["d_only"] == 14
            and classification["17"]["both"] == 14
            and classification["17"]["mandatory_equations"] == 74
            and classification["17"]["forcing_rectangles"] == 16
        ),
        "q17_omissions_0_of_833": (
            q17_omission_tests["total"] == {"tested": 833, "consistent": 0}
        ),
        "q19_23_29_counts_60_16_12_eq76_rect22": all(
            classification[str(q)]["c_only"] == 60
            and classification[str(q)]["d_only"] == 16
            and classification[str(q)]["both"] == 12
            and classification[str(q)]["mandatory_equations"] == 76
            and classification[str(q)]["forcing_rectangles"] == 22
            for q in (19, 23, 29)
        ),
        "unimodular_29_unit_pivots_no_residual": (
            len(pivot_cols) == 29 and all(not r for r in residual_rows)
        ),
        "direct_29x29_minor_det_pm1": minor_det in (1, -1),
        "affine_det_minus_1": affine_det == -1,
        "sharpness_90_of_90": sharpness_count == 90 and sharpness_fail == 0,
        "mult22_necessary_corollary_verified": mult22_corollary_ok,
        "two_moduli_all_4_pairs_scanned": len(pair_results) == 4,
        "crt_offset_compatibility_verified_on_smallest_primes": all_crt_realized,
    }

    elapsed_ms = (time.monotonic_ns() - t0) // 1000000
    all_ok = all(v is True for v in checks.values())
    if not all_ok:
        errors = [k for k, v in checks.items() if v is not True]

    return {
        "track": "T03",
        "status": "PASS" if all_ok else "FAIL",
        "repo": str(repo_path),
        "elapsed_ms": elapsed_ms,
        "checks": checks,
        "errors": errors,
        "skipped": skipped,
        "part_a_local_lifting_regression": {
            "modular_classification": classification,
            "q17_wrap_pairs": q17_wrap_pairs,
            "q17_omission_tests_74eq": q17_omission_tests,
            "unimodular_proof": {
                "num_unit_pivots": len(pivot_cols),
                "free_labels": free_labels,
                "affine_det": affine_det,
                "direct_29x29_minor_rows_count": len(minor_rows),
                "direct_29x29_minor_det": minor_det,
            },
            "sharpness_90": {
                "instances_verified": sharpness_count,
                "instances_failed": sharpness_fail,
            },
            "multiplicity_22_corollary": {
                "original_output_labels": len(OUTPUT_LABELS),
                "max_extra_slots_if_le_21": 4,
                "min_hitting_set_size_for_forcing_rects": 4,
                "unique_size_4_hitting_set": expected_d_hit,
                "necessary_minimum_output_slots": 22,
                "attainment_claimed": False,
                "scope": "Fixed projections and singleton A/B, allowing C/D multiplicities; necessary bound only, not claimed attainable.",
            },
        },
        "part_b_two_moduli_crt_census": {
            "census_scope": "Pinned finite-prime census (p <= 200,000), NOT an all-primes obstruction.",
            "template_directions": list(TEMPLATE_DIRS),
            "pairs": pair_results,
        },
        "scope_boundaries": [
            "Part A proves local fixed-projection lifting obstructions (29 slots for singleton A/B/C; >= 22 necessary allowing C/D multiplicities with singleton A/B, attainment not claimed).",
            "Part B is a pinned finite-prime census (p <= 200,000) of primes with q1*q2 | e_p and exact CRT offset surjectivity verification on the smallest prime per pair; NOT an all-primes obstruction.",
            "NOT a global proof or counterexample for Erdos #203; Issue #4 remains OPEN.",
        ],
    }


def main():
    parser = argparse.ArgumentParser(description="Wave 84 Track T03 two-moduli CRT verifier.")
    parser.add_argument("--repo", default="/tmp/repo_w82", help="Path to repo checkout.")
    parser.add_argument("--out", required=True, help="Output JSON path.")
    args = parser.parse_args()

    result = run(Path(args.repo))
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")

    sha_script = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    sha_out = hashlib.sha256(out_path.read_bytes()).hexdigest()
    print(f"track={result['track']} status={result['status']} elapsed_ms={result['elapsed_ms']}")
    print(f"checks_passed={sum(1 for v in result['checks'].values() if v is True)}/{len(result['checks'])}")
    print(f"script_sha256={sha_script}")
    print(f"output_sha256={sha_out}")
    if result["status"] != "PASS":
        raise SystemExit(f"FAILED: {result['errors']}")


if __name__ == "__main__":
    main()
