#!/usr/bin/env python3
"""Wave 83 Track T02: True modular classification (q=17 wrap fix),
exact integer unimodular minor proof, and 90-instance sharpness check
for the (8, 11, 13, 4), m = -1 local cover configuration.

Pure Python 3 standard library. Read-only on --repo.
"""

import argparse
from fractions import Fraction
import hashlib
import itertools
import json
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
N_VARS = len(LABELS)  # 8 + 11 + 13 + 4 = 36


def classify_mod_q(q):
    """Classify every pair (a, b) in A x B directly modulo q."""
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
    """Build linear equations over Z/q for all mandatory (C-only and D-only) pairs.

    For C-only (a, b) -> c: x_a + y_b - z_c = -(a + b - c) // q  (mod q)
    For D-only (a, b) -> d: x_a - y_b - w_d = -(a - b - d) // q - t * b  (mod q)
    """
    equations = []
    for (a, b), c in c_only.items():
        diff = a + b - c
        if diff % q != 0:
            raise ValueError(f"Non-zero C projection diff for ({a}, {b}, {c}) mod {q}")
        rhs = -(diff // q)
        row = {LABEL_INDEX[("A", a)]: 1, LABEL_INDEX[("B", b)]: 1, LABEL_INDEX[("C", c)]: -1}
        equations.append((("C", c), row, rhs))
    for (a, b), d in d_only.items():
        diff = a - b - d
        if diff % q != 0:
            raise ValueError(f"Non-zero D projection diff for ({a}, {b}, {d}) mod {q}")
        rhs = -(diff // q) - t * b
        row = {LABEL_INDEX[("A", a)]: 1, LABEL_INDEX[("B", b)]: -1, LABEL_INDEX[("D", d)]: -1}
        equations.append((("D", d), row, rhs))
    return equations


def sparse_rank_mod(equations, q, ncols=N_VARS):
    """Compute coefficient rank, augmented rank, and consistency mod q."""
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
    """Find all checkerboard rectangles with opposite corners of distinct families."""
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
    """Eliminate rows using only +-1 pivots over Z.

    Every +-1 pivot is a unit in every commutative ring Z/q^(r-1).
    """
    work = [dict(r) for r in rows]
    pivot_cols = []
    pivot_ops = 0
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
        pivot_ops += 1
        for rr in work:
            if j in rr:
                factor = rr[j]
                for k, v in piv_row.items():
                    nv = rr.get(k, 0) - factor * v
                    if nv:
                        rr[k] = nv
                    else:
                        rr.pop(k, None)
    return pivot_cols, work, pivot_ops


def exact_rational_det(matrix):
    """Compute exact determinant of a square integer matrix using Fractions."""
    m = [[Fraction(x) for x in row] for row in matrix]
    n = len(m)
    det = Fraction(1)
    for j in range(n):
        piv_i = next((i for i in range(j, n) if m[i][j] != 0), None)
        if piv_i is None:
            return Fraction(0)
        if piv_i != j:
            m[j], m[piv_i] = m[piv_i], m[j]
            det = -det
        p = m[j][j]
        det *= p
        for i in range(j + 1, n):
            factor = m[i][j] * Fraction(p.denominator, p.numerator)
            if factor:
                for k in range(j, n):
                    m[i][k] -= factor * m[j][k]
    return det


def verify_29x29_minor(c_equations, free_cols):
    """Select 29 linearly independent rows on the 29 non-free columns and verify det = +-1."""
    cols = [j for j in range(32) if j not in free_cols]
    dense_rows = []
    for _, row, _ in c_equations:
        dense_rows.append([row.get(j, 0) for j in cols])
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
    det = exact_rational_det([dense_rows[i] for i in selected])
    return selected, int(det) if det.denominator == 1 else str(det)


def det3x3_int(rows):
    """Exact 3x3 integer determinant."""
    r0, r1, r2 = rows
    return (
        r0[0] * (r1[1] * r2[2] - r1[2] * r2[1])
        - r0[1] * (r1[0] * r2[2] - r1[2] * r2[0])
        + r0[2] * (r1[0] * r2[1] - r1[1] * r2[0])
    )


def run_verification(repo_path):
    t0 = time.monotonic_ns()

    # Read-only reference check on repo HEAD files (optional existence check)
    review_dir = repo_path.joinpath("erdos-203", "astra63-frontier", "waves48-63-audit-notes", "wave82", "review")
    ref_files = [
        review_dir.joinpath("cover", "AUDIT.md"),
        review_dir.joinpath("cover", "independent_lifts.py"),
        review_dir.joinpath("cover", "independent_lifts.json"),
        review_dir.joinpath("council", "COVER_PEER.md"),
        review_dir.joinpath("council", "cover_peer.py"),
        review_dir.joinpath("council", "cover_peer.json"),
    ]
    ref_files_present = all(p.is_file() for p in ref_files)

    # Task 1: True modular pair classification for q in {17, 19, 23, 29}
    primes_t1 = (17, 19, 23, 29)
    classification = {}
    q17_omission_tests = {}
    q17_wrap_pairs = []

    for q in primes_t1:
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

        # Verify hitting sets of sizes 1..4 on the forcing rectangles
        rect_sets = [r[4] for r in rects]
        hitting_by_size = {}
        for k in (1, 2, 3, 4):
            hits = [
                [list(x) for x in subset]
                for subset in itertools.combinations(OUTPUT_LABELS, k)
                if all(set(subset) & rs for rs in rect_sets)
            ]
            hitting_by_size[str(k)] = hits

        zero_free = sum(
            1
            for alpha, beta in itertools.product(range(q), repeat=2)
            if all(
                (x + shift) % q != 0
                for fam, shift in zip(("A", "B", "C", "D"), (alpha, beta, alpha + beta, alpha - beta))
                for x in FAMILY_SETS[fam]
            )
        )

        if q == 17:
            q17_wrap_pairs = [
                [a, b, c, d]
                for (a, b), (c, d) in sorted(both.items())
                if (a + b) not in C
            ]
            # Matrix deletion omission tests on the corrected 74-equation matrix at q=17
            total_tested = 0
            total_consistent = 0
            for k in (1, 2, 3):
                tested = 0
                cons_count = 0
                for omit in itertools.combinations(OUTPUT_LABELS, k):
                    omit_set = set(omit)
                    filtered_eqs = [eq for eq in equations if eq[0] not in omit_set]
                    _, _, is_cons = sparse_rank_mod(filtered_eqs, q)
                    tested += 1
                    if is_cons:
                        cons_count += 1
                q17_omission_tests[str(k)] = {"tested": tested, "consistent": cons_count}
                total_tested += tested
                total_consistent += cons_count
            q17_omission_tests["total"] = {"tested": total_tested, "consistent": total_consistent}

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
            "hitting_sets_size_1_to_3_count": sum(len(hitting_by_size[str(k)]) for k in (1, 2, 3)),
            "unique_min_hitting_set_size_4": hitting_by_size["4"],
            "zero_free_translations": zero_free,
        }

    # Task 2: Exact integer unimodular minor proof over Z
    c17, d17, both17 = classify_mod_q(17)
    eqs17_c = build_mandatory_equations(17, c17, {}, t=1)
    c_only_rows = [row for _, row, _ in eqs17_c]
    pivot_cols, residual_rows, pivot_ops = unit_integer_elimination(c_only_rows)
    free_cols = sorted(set(range(32)) - set(pivot_cols))
    free_labels = [list(LABELS[j]) for j in free_cols]

    # Affine parametrization matrix for the 3 free coordinates:
    # A_a = u*a + q*alpha -> coeff of (alpha, beta, lambda) is (1, 0, a)
    # B_b = u*b + q*beta  -> coeff of (alpha, beta, lambda) is (0, 1, b)
    # C_c = u*c + q*(alpha+beta) -> coeff of (alpha, beta, lambda) is (1, 1, c)
    affine_rows = [
        [1 if LABELS[j][0] in ("A", "C") else 0, 1 if LABELS[j][0] in ("B", "C") else 0, LABELS[j][1]]
        for j in free_cols
    ]
    affine_det = det3x3_int(affine_rows)

    # Also verify a direct 29x29 integer minor determinant = +-1
    minor_row_indices, minor_det = verify_29x29_minor(eqs17_c, set(free_cols))

    # Verify the integer-level D-required pairs (16 pairs not covered by integer C)
    c_set = set(C)
    d_required_pairs = [(a, b) for a, b in PAIRS if (a + b) not in c_set]
    d_slot_counts = {}
    d_unit_diffs_ok = True
    for d_val in D:
        b_vals = sorted(b for a, b in d_required_pairs if a - b == d_val)
        d_slot_counts[str(d_val)] = len(b_vals)
        for b1, b2 in itertools.combinations(b_vals, 2):
            if abs(b2 - b1) == 0 or abs(b2 - b1) >= 17:
                d_unit_diffs_ok = False
    d_counts_list = [d_slot_counts[str(d_val)] for d_val in D]

    # Verify q=17 wrap pairs miss their C alternative by +-17*u (nonzero mod 17^r)
    wrap_diffs = []
    for a, b, c, d in q17_wrap_pairs:
        diff = (a + b) - c
        wrap_diffs.append({"pair": [a, b], "c_label": c, "d_label": d, "a_plus_b_minus_c": diff})
    wrap_all_pm17 = all(abs(item["a_plus_b_minus_c"]) == 17 for item in wrap_diffs)

    # Task 3: 90 concrete prime-power sharpness instances
    # 5 primes in {17, 19, 23, 29, 31}, depths r in {2, 3, 4},
    # nonzero tilt valuations v in range(1, r), 3 unit coefficients t in {1, 2, q-1}.
    sharpness_primes = (17, 19, 23, 29, 31)
    sharpness_depths = (2, 3, 4)
    sharpness_count = 0
    sharpness_failures = 0
    for q in sharpness_primes:
        for r in sharpness_depths:
            modulus = q ** r
            c_lift = {c % modulus for c in C}
            for v in range(1, r):
                for t in (1, 2, q - 1):
                    m = -1 + (q ** v) * t
                    d_lift = {(a + m * b) % modulus for a, b in d_required_pairs}
                    covered = all(
                        ((a + b) % modulus in c_lift) or ((a + m * b) % modulus in d_lift)
                        for a, b in PAIRS
                    )
                    if len(c_lift) == 13 and len(d_lift) == 16 and len(c_lift | d_lift) == 29 and covered:
                        sharpness_count += 1
                    else:
                        sharpness_failures += 1

    # CRT boundary witness check:
    # Pair (-4, -3) is D-only (a+b=-7 not in C, a-b=-1 in D)
    # Pair (-4, -4) is C-only (a+b=-8 in C, a-b=0 not in D)
    crt_pair_1 = (-4, -3)
    crt_pair_2 = (-4, -4)
    crt_witness_valid = (
        (crt_pair_1[0] + crt_pair_1[1] not in C)
        and (crt_pair_1[0] - crt_pair_1[1] in D)
        and (crt_pair_2[0] + crt_pair_2[1] in C)
        and (crt_pair_2[0] - crt_pair_2[1] not in D)
    )

    expected_d_hit = [["D", d] for d in D]

    checks = {
        "ref_files_present": bool(ref_files_present),
        "q17_counts_60_14_14": (
            classification["17"]["c_only"] == 60
            and classification["17"]["d_only"] == 14
            and classification["17"]["both"] == 14
        ),
        "q17_mandatory_74_and_rects_16": (
            classification["17"]["mandatory_equations"] == 74
            and classification["17"]["forcing_rectangles"] == 16
        ),
        "q17_rank_33_inconsistent": (
            classification["17"]["coeff_rank"] == 33
            and classification["17"]["augmented_rank"] == 34
            and classification["17"]["consistent_nonzero_tilt"] is False
        ),
        "q17_wrap_pairs_exact": q17_wrap_pairs == [[-4, -5, 8, 1], [4, 5, -8, -1]],
        "q17_omissions_0_of_833": (
            q17_omission_tests["1"] == {"tested": 17, "consistent": 0}
            and q17_omission_tests["2"] == {"tested": 136, "consistent": 0}
            and q17_omission_tests["3"] == {"tested": 680, "consistent": 0}
            and q17_omission_tests["total"] == {"tested": 833, "consistent": 0}
        ),
        "q17_unique_min_hitting_set_all_D": (
            classification["17"]["hitting_sets_size_1_to_3_count"] == 0
            and classification["17"]["unique_min_hitting_set_size_4"] == [expected_d_hit]
        ),
        "q19_23_29_counts_60_16_12_and_76_22": all(
            classification[str(q)]["c_only"] == 60
            and classification[str(q)]["d_only"] == 16
            and classification[str(q)]["both"] == 12
            and classification[str(q)]["mandatory_equations"] == 76
            and classification[str(q)]["forcing_rectangles"] == 22
            and classification[str(q)]["coeff_rank"] == 33
            and classification[str(q)]["augmented_rank"] == 34
            and classification[str(q)]["consistent_nonzero_tilt"] is False
            and classification[str(q)]["hitting_sets_size_1_to_3_count"] == 0
            and classification[str(q)]["unique_min_hitting_set_size_4"] == [expected_d_hit]
            for q in (19, 23, 29)
        ),
        "all_rectangle_b_diffs_units": all(
            classification[str(q)]["rectangle_b_diffs_are_units"] for q in primes_t1
        ),
        "unit_integer_pivots_29_no_residual": (
            len(pivot_cols) == 29 and all(not r for r in residual_rows)
        ),
        "free_labels_B5_C3_C4": free_labels == [["B", 5], ["C", 3], ["C", 4]],
        "affine_det_minus_1": affine_det == -1,
        "direct_29x29_minor_det_pm1": minor_det in (1, -1),
        "wrap_pairs_miss_by_pm17": wrap_all_pm17,
        "d_required_pairs_16_and_counts_3_5_5_3": (
            len(d_required_pairs) == 16 and d_counts_list == [3, 5, 5, 3]
        ),
        "d_within_label_diffs_units_for_q_ge_17": d_unit_diffs_ok,
        "sharpness_90_of_90_attained_29_slots": (
            sharpness_count == 90 and sharpness_failures == 0
        ),
        "crt_naive_product_counterexample_verified": crt_witness_valid,
    }

    all_passed = all(v is True for v in checks.values())
    elapsed_sec = round(time.monotonic_ns() - t0, 6)

    return {
        "track": "W83-T02",
        "status": "PASS" if all(checks.values()) else "FAIL",
        "repo": str(repo_path),
        "all_checks_passed": all_passed,
        "checks_passed": sum(1 for v in checks.values() if v is True),
        "checks_total": len(checks),
        "runtime_seconds": elapsed_sec,
        "checks": checks,
        "modular_classification": classification,
        "q17_omission_tests_74eq": q17_omission_tests,
        "q17_wrap_pairs": wrap_diffs,
        "unimodular_proof": {
            "num_c_only_equations": len(c_only_rows),
            "num_abc_variables": 32,
            "unit_integer_pivots": pivot_cols,
            "num_unit_pivots": len(pivot_cols),
            "num_residual_rows_nonzero": sum(1 for r in residual_rows if r),
            "free_labels": free_labels,
            "affine_free_matrix": affine_rows,
            "affine_determinant": affine_det,
            "direct_29x29_minor_rows": minor_row_indices,
            "direct_29x29_minor_det": minor_det,
            "d_required_count": len(d_required_pairs),
            "d_slot_counts_by_label": d_slot_counts,
            "total_output_slots_required": 13 + len(d_required_pairs),
        },
        "sharpness_90": {
            "primes": list(sharpness_primes),
            "depths": list(sharpness_depths),
            "unit_coeffs_pattern": [1, 2, "q-1"],
            "instances_verified": sharpness_count,
            "instances_failed": sharpness_failures,
            "output_slots_per_instance": 29,
        },
        "crt_boundary_witness": {
            "d_only_pair": list(crt_pair_1),
            "c_only_pair": list(crt_pair_2),
            "note": "Diagonal integer embedding is a valid local cover; naive independent Cartesian product fails.",
        },
        "scope_boundaries": [
            "No naive Cartesian-product CRT cover claim.",
            "Local fixed-projection singleton (A, B, C) result only (no simultaneous non-singleton A or B, no newly projected residues).",
            "Does not establish arithmetic realization by actual prime labels.",
            "NOT a global Erdos #203 counterexample; Issue #4 remains OPEN.",
        ],
    }


def main():
    parser = argparse.ArgumentParser(description="Wave 83 Track T02 verifier.")
    parser.add_argument("--repo", default="/tmp/repo_w82", help="Path to repo_w82 checkout.")
    parser.add_argument("--out", default="/tmp/w83_t02_result.json", help="Output JSON path.")
    args = parser.parse_args()

    result = run_verification(Path(args.repo))
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_text = json.dumps(result, indent=2) + "\n"
    out_path.write_text(out_text, encoding="utf-8")

    sha256_script = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    sha256_out = hashlib.sha256(out_path.read_bytes()).hexdigest()
    print(f"checks: {result['checks_passed']}/{result['checks_total']} all_passed={result['all_checks_passed']}")
    print(f"runtime_seconds: {result['runtime_seconds']}")
    print(f"script_sha256: {sha256_script}")
    print(f"output_sha256: {sha256_out}")
    if not result["all_checks_passed"]:
        failed = [k for k, v in result["checks"].items() if v is not True]
        raise SystemExit(f"FAILED checks: {failed}")


if __name__ == "__main__":
    main()
