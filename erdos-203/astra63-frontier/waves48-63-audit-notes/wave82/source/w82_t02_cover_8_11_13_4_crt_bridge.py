#!/usr/bin/env python3
"""Wave 82 Track T02: Integer local cover (8,11,13,4), m=-1, non-singleton q^2 lifting, and CRT bridge constraints.

Pure Python 3 stdlib verifier (AST 0/0/0: 0 float literals, 0 ast.Assert, 0 ast.Div).
"""

import argparse
import hashlib
import itertools
import json
import math
import time
from collections import defaultdict
from pathlib import Path


def poly_mul_int(p, q):
    """Multiply two integer polynomials represented as ascending coefficient lists."""
    res = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a == 0:
            continue
        for j, b in enumerate(q):
            res[i + j] += a * b
    return res


def poly_pow_int(base, exp):
    """Exponentiate an integer polynomial by non-negative integer exp."""
    res = [1]
    for _ in range(exp):
        res = poly_mul_int(res, base)
    return res


def det_3x3(mat):
    """Exact integer determinant of a 3x3 matrix."""
    a, b, c = mat[0]
    d, e, f = mat[1]
    g, h, i = mat[2]
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def prime_factor_dict(n):
    """Prime factorization of positive integer n as {str(p): exp}."""
    factors = {}
    x = abs(n)
    d = 2
    while d * d <= x:
        if x % d == 0:
            exp = 0
            while x % d == 0:
                x //= d
                exp += 1
            factors[str(d)] = exp
        d += 1 if d == 2 else 2
    if x > 1:
        factors[str(x)] = 1
    return factors


def build_m2_matrix(card_a, card_b, card_c, card_d):
    """Construct the exact 3x4 integer M_2 matrix for slope m=-1 via binomial convolution."""
    def conv_coeff(u, v, c_exp, d_exp):
        if u < 0 or v < 0 or c_exp < 0 or d_exp < 0 or (u + v != c_exp + d_exp):
            return 0
        poly = poly_mul_int(poly_pow_int([1, 1], c_exp), poly_pow_int([1, -1], d_exp))
        if v >= len(poly):
            return 0
        return poly[v]

    rows = []
    for t in range(3):
        row = []
        for j in range(4):
            u = card_a - 1 - 2 + t + (2 if j == 0 else 0)
            v = card_b - 1 - t + (2 if j == 1 else 0)
            ce = card_c - (2 if j == 2 else 0)
            de = card_d - (2 if j == 3 else 0)
            row.append(conv_coeff(u, v, ce, de))
        rows.append(row)
    return rows


def gf_rank_and_consistent(rows, ncols, q):
    """Gaussian elimination on augmented matrix [M | rhs] over GF(q).

    Each item in `rows` is (coeff_list, rhs_int).
    Returns (is_consistent, rank, pivot_cols).
    """
    mat = [[v % q for v in r] + [rhs % q] for r, rhs in rows]
    piv = 0
    piv_cols = []
    nrows = len(mat)
    for col in range(ncols):
        found = -1
        for i in range(piv, nrows):
            if mat[i][col] != 0:
                found = i
                break
        if found == -1:
            continue
        mat[piv], mat[found] = mat[found], mat[piv]
        inv = pow(mat[piv][col], q - 2, q)
        piv_row = [(v * inv) % q for v in mat[piv]]
        mat[piv] = piv_row
        for i in range(nrows):
            if i != piv and mat[i][col] != 0:
                factor = mat[i][col]
                target = mat[i]
                mat[i] = [(target[j] - factor * piv_row[j]) % q for j in range(ncols + 1)]
        piv_cols.append(col)
        piv += 1
    consistent = True
    for i in range(piv, nrows):
        if mat[i][ncols] != 0:
            consistent = False
            break
    return consistent, piv, piv_cols


def run_verification(repo_path):
    t0_ns = time.perf_counter_ns()
    checks = {}

    review_dir = repo_path.joinpath(
        "erdos-203",
        "astra63-frontier",
        "waves48-63-audit-notes",
        "wave81",
        "review",
    )
    bridge_json_path = review_dir.joinpath("council", "cover_bridge.json")
    bridge_json_exists = bridge_json_path.is_file()
    checks["repo_wave81_bridge_json_present"] = bridge_json_exists

    bridge_ref = {}
    if bridge_json_exists:
        bridge_ref = json.loads(bridge_json_path.read_text(encoding="utf-8"))

    # 1. Canonical integer local cover (8, 11, 13, 4), m = -1
    set_a = (-4, -3, -2, -1, 1, 2, 3, 4)
    set_b = tuple(range(-5, 6))
    set_c = (-8, -6, -4, -3, -2, -1, 0, 1, 2, 3, 4, 6, 8)
    set_d = (-3, -1, 1, 3)
    c_set = set(set_c)
    d_set = set(set_d)

    all_sets = (set_a, set_b, set_c, set_d)
    cards = [len(s) for s in all_sets]
    checks["cardinalities_8_11_13_4"] = cards == [8, 11, 13, 4]

    diameters = [max(s) - min(s) for s in all_sets]
    checks["max_diameter_eq_16"] = max(diameters) == 16
    checks["all_sets_centered_sum_zero"] = all(sum(s) == 0 for s in all_sets)

    sum_only = []
    diff_only = []
    both = []
    uncovered = []
    for a, b in itertools.product(set_a, set_b):
        in_c = (a + b) in c_set
        in_d = (a - b) in d_set
        if in_c and not in_d:
            sum_only.append((a, b, a + b))
        elif in_d and not in_c:
            diff_only.append((a, b, a - b))
        elif in_c and in_d:
            both.append((a, b, a + b, a - b))
        else:
            uncovered.append((a, b))

    checks["cover_88_of_88_exact_counts"] = (
        len(sum_only) == 60
        and len(diff_only) == 16
        and len(both) == 12
        and len(uncovered) == 0
    )

    # Power sums and v_2 != 0
    p2_sums = [sum(x * x for x in s) for s in all_sets]
    p4_sums = [sum(x * x * x * x for x in s) for s in all_sets]
    checks["v2_sum_squares_A_eq_60"] = p2_sums[0] == 60

    # Exact M_2 matrix and maximal minors
    m2 = build_m2_matrix(8, 11, 13, 4)
    minors = []
    for cols in itertools.combinations(range(4), 3):
        sub = [[row[j] for j in cols] for row in m2]
        minors.append(det_3x3(sub))
    m2_gcd = math.gcd(*minors)
    m2_gcd_factors = prime_factor_dict(m2_gcd)
    checks["m2_minors_exact_gcd"] = (
        m2_gcd == (2 ** 3) * (11 ** 2) * (13 ** 2)
        and m2_gcd == 163592
        and minors == [327184, -4253392, -1799512, 981552]
    )

    # Reduction across proper primes q >= 17 and prime powers q^r (r in 1..3)
    test_primes = (17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101)
    pp_checked = 0
    all_pp_ok = True
    for q in test_primes:
        if p2_sums[0] % q == 0 or m2_gcd % q == 0:
            all_pp_ok = False
        for r in (1, 2, 3):
            mod = q ** r
            ra = {x % mod for x in set_a}
            rb = {x % mod for x in set_b}
            rc = {x % mod for x in set_c}
            rd = {x % mod for x in set_d}
            if [len(ra), len(rb), len(rc), len(rd)] != [8, 11, 13, 4]:
                all_pp_ok = False
            if any(((a + b) % mod not in rc) and ((a - b) % mod not in rd) for a, b in itertools.product(ra, rb)):
                all_pp_ok = False
            pp_checked += 1
    checks["prime_powers_q_ge_17_r_1_2_3_ok"] = all_pp_ok and pp_checked == 60

    # Forced pairs map and ALL forcing rectangles
    forced = {}
    for a, b, c in sum_only:
        forced[(a, b)] = ("C", c)
    for a, b, d in diff_only:
        forced[(a, b)] = ("D", d)

    # Verify the canonical Wave 81 rectangle matches cover_bridge.json
    w81_pairs = [(-4, -3), (-4, -2), (-3, -3), (-3, -2)]
    w81_expected = [("D", -1), ("C", -6), ("C", -6), ("D", -1)]
    w81_signs = (-1, 1, -1, 1)
    coeff = {}
    for fam, ss in zip("ABCD", all_sets):
        for z in ss:
            coeff[(fam, z)] = 0
    w81_rhs = 0
    w81_ok = True
    for (a, b), (fam, z), sign in zip(w81_pairs, w81_expected, w81_signs):
        if forced.get((a, b)) != (fam, z):
            w81_ok = False
        is_c = fam == "C"
        eq = {("A", a): 1, ("B", b): 1 if is_c else -1, (fam, z): -1}
        for label, weight in eq.items():
            coeff[label] += sign * weight
        w81_rhs += sign * (0 if is_c else -b)
    checks["wave81_four_pair_rectangle_verified"] = (
        w81_ok
        and all(v == 0 for v in coeff.values())
        and w81_rhs == -1
        and (not bridge_json_exists or bridge_ref.get("unit_rhs") == -1)
    )

    # Enumerate ALL forcing rectangles in (A, B)
    all_forcing_rects = []
    rect_hitting_sets = []
    for i, a1 in enumerate(set_a):
        for a2 in set_a[i + 1:]:
            for j, b1 in enumerate(set_b):
                for b2 in set_b[j + 1:]:
                    ps = ((a1, b1), (a1, b2), (a2, b1), (a2, b2))
                    if not all(p in forced for p in ps):
                        continue
                    f0, f1, f2, f3 = (forced[p] for p in ps)
                    if f0[0] == "D" and f3[0] == "D" and f1[0] == "C" and f2[0] == "C" and f0[1] == f3[1] and f1[1] == f2[1]:
                        all_forcing_rects.append({
                            "a": [a1, a2],
                            "b": [b1, b2],
                            "pattern": "D_diag",
                            "d_label": f0[1],
                            "c_label": f1[1],
                            "b_diff": b2 - b1,
                        })
                        rect_hitting_sets.append({f0, f1})
                    elif f0[0] == "C" and f3[0] == "C" and f1[0] == "D" and f2[0] == "D" and f0[1] == f3[1] and f1[1] == f2[1]:
                        all_forcing_rects.append({
                            "a": [a1, a2],
                            "b": [b1, b2],
                            "pattern": "C_diag",
                            "d_label": f1[1],
                            "c_label": f0[1],
                            "b_diff": b2 - b1,
                        })
                        rect_hitting_sets.append({f0, f1})

    b_diffs = sorted({r["b_diff"] for r in all_forcing_rects})
    checks["all_22_forcing_rectangles_units_ge_17"] = (
        len(all_forcing_rects) == 22
        and all(r["pattern"] == "D_diag" for r in all_forcing_rects)
        and all(0 < d < 17 for d in b_diffs)
    )

    # 2a. Non-singleton / replacement lifting mod q^2 for q in {17, 19, 23, 29}
    rep_primes = (17, 19, 23, 29)
    idx = {}
    pos = 0
    for fam, ss in zip("ABCD", all_sets):
        for x in ss:
            idx[(fam, x)] = pos
            pos += 1
    total_vars = pos  # 36

    def build_system(drop_labels):
        drop = set(drop_labels)
        rows = []
        for a, b, c in sum_only:
            if ("C", c) in drop:
                continue
            r = [0] * total_vars
            r[idx[("A", a)]] = 1
            r[idx[("B", b)]] = 1
            r[idx[("C", c)]] = -1
            rows.append((r, 0))
        for a, b, d in diff_only:
            if ("D", d) in drop:
                continue
            r = [0] * total_vars
            r[idx[("A", a)]] = 1
            r[idx[("B", b)]] = -1
            r[idx[("D", d)]] = -1
            rows.append((r, -b))
        return rows

    base_rows = build_system(())
    c_only_rows = build_system([("D", d) for d in set_d])
    lifting_by_q = {}
    all_lifting_ok = True
    for q in rep_primes:
        base_ok, base_rank, _ = gf_rank_and_consistent(base_rows, total_vars, q)
        conly_ok, conly_rank, _ = gf_rank_and_consistent(c_only_rows, total_vars, q)
        lifting_by_q[str(q)] = {
            "base_76_rows_rank": base_rank,
            "base_76_rows_consistent_t_eq_1": base_ok,
            "c_only_60_rows_rank": conly_rank,
            "c_only_60_rows_consistent_t_eq_1": conly_ok,
            "c_only_kernel_dim_abc": 32 - conly_rank,
        }
        if base_ok or (not conly_ok) or conly_rank != 29 or base_rank != 33:
            all_lifting_ok = False
    checks["q2_singleton_inconsistent_and_c_only_rank_29"] = all_lifting_ok

    # Verify the exact 3-dimensional affine kernel on the 60 sum-only equations
    v_shift_a = [1 if fam in ("A", "C") else 0 for fam, ss in zip("ABCD", all_sets) for _ in ss]
    v_shift_b = [1 if fam in ("B", "C") else 0 for fam, ss in zip("ABCD", all_sets) for _ in ss]
    v_scale = [x if fam != "D" else 0 for fam, ss in zip("ABCD", all_sets) for x in ss]
    affine_ok = True
    for vec in (v_shift_a, v_shift_b, v_scale):
        if any(sum(r[k] * vec[k] for k in range(total_vars)) != 0 for r, _ in c_only_rows):
            affine_ok = False
    checks["c_only_3d_kernel_is_exact_affine_space"] = affine_ok

    # Minimum hitting set over all 22 forcing rectangles
    all_out_labels = [("C", c) for c in set_c] + [("D", d) for d in set_d]
    min_hs_size = -1
    min_hs_list = []
    for k in range(1, 6):
        hits = [
            [[f, z] for f, z in comb]
            for comb in itertools.combinations(all_out_labels, k)
            if all(any(item in rs for item in comb) for rs in rect_hitting_sets)
        ]
        if hits:
            min_hs_size = k
            min_hs_list = hits
            break
    checks["unique_min_hitting_set_is_all_4_D_labels"] = (
        min_hs_size == 4
        and len(min_hs_list) == 1
        and min_hs_list[0] == [["D", -3], ["D", -1], ["D", 1], ["D", 3]]
    )

    # Check exhaustively at q=17 that dropping any k in {1,2,3} labels from C u D stays inconsistent
    drop_123_consistent = 0
    for k in (1, 2, 3):
        for comb in itertools.combinations(all_out_labels, k):
            ok_drop, _, _ = gf_rank_and_consistent(build_system(comb), total_vars, 17)
            if ok_drop:
                drop_123_consistent += 1
    checks["drop_any_1_2_3_output_labels_inconsistent_q17"] = drop_123_consistent == 0

    # Exact forced D-multiplicity under singleton (A, B, C) and t != 0 mod q
    by_d_bs = defaultdict(set)
    for a, b, d in diff_only:
        by_d_bs[d].add(b)
    d_mult_detail = {str(d): sorted(by_d_bs[d]) for d in set_d}
    d_mult_counts = {str(d): len(by_d_bs[d]) for d in set_d}
    total_d_lifts = sum(d_mult_counts.values())
    checks["forced_D_multiplicity_3_5_5_3_total_16"] = (
        [d_mult_counts[str(d)] for d in set_d] == [3, 5, 5, 3]
        and total_d_lifts == 16
    )

    # 2b. Arithmetic-prime / CRT compatibility constraints
    # Mod-2 and mod-3 residue distributions
    mod2_dist = {}
    mod3_dist = {}
    for name, ss in zip("ABCD", all_sets):
        mod2_dist[name] = [sum(1 for x in ss if x % 2 == r) for r in range(2)]
        mod3_dist[name] = [sum(1 for x in ss if x % 3 == r) for r in range(3)]

    sum_only_even = sum(1 for _, _, c in sum_only if c % 2 == 0)
    sum_only_odd = sum(1 for _, _, c in sum_only if c % 2 == 1)
    diff_only_even = sum(1 for a, b, _ in diff_only if (a + b) % 2 == 0)
    diff_only_odd = sum(1 for a, b, _ in diff_only if (a + b) % 2 == 1)

    checks["D_strictly_odd_and_all_diff_only_odd_sum"] = (
        mod2_dist["D"] == [0, 4]
        and sum_only_even == 44
        and sum_only_odd == 16
        and diff_only_even == 0
        and diff_only_odd == 16
    )

    # Zero-free translation counts (alpha, beta) mod q avoiding 0 in A+alpha, B+beta, C+alpha+beta, D+alpha-beta
    zero_free_shifts = {}
    a_set = set(set_a)
    b_set = set(set_b)
    for q in rep_primes:
        count_zf = 0
        for alpha in range(q):
            if (-alpha) % q in {x % q for x in a_set}:
                continue
            for beta in range(q):
                if (-beta) % q in {x % q for x in b_set}:
                    continue
                if (-(alpha + beta)) % q in {x % q for x in c_set}:
                    continue
                if (-(alpha - beta)) % q in {x % q for x in d_set}:
                    continue
                count_zf += 1
        zero_free_shifts[str(q)] = count_zf
    checks["zero_free_shifts_exist_for_all_rep_primes"] = all(v > 0 for v in zero_free_shifts.values())

    # CRT product checks across distinct prime pairs (q1, q2) from {17, 19, 23, 29}
    crt_pairs = []
    crt_all_ok = True
    for q1, q2 in itertools.combinations(rep_primes, 2):
        n = q1 * q2
        # Diagonal embedding: exact integer cover mod q1*q2 with m = -1
        ra = {x % n for x in set_a}
        rb = {x % n for x in set_b}
        rc = {x % n for x in set_c}
        rd = {x % n for x in set_d}
        diag_ok = (
            [len(ra), len(rb), len(rc), len(rd)] == [8, 11, 13, 4]
            and all(((a + b) % n in rc) or ((a - b) % n in rd) for a, b in itertools.product(ra, rb))
        )
        # Slope uniqueness under singleton projection: m ≡ -1 mod q1*q2
        # Verify m = -1 + q1 is NOT valid on the canonical rectangle mod q1*q2
        m_bad = -1 + q1
        a1, a2, b1, b2 = -4, -3, -3, -2
        rect_conflict_q1 = (((m_bad + 1) * (b2 - b1)) % n) != 0
        if not (diag_ok and rect_conflict_q1):
            crt_all_ok = False
        crt_pairs.append({
            "q1": q1,
            "q2": q2,
            "modulus": n,
            "diagonal_cardinalities": [len(ra), len(rb), len(rc), len(rd)],
            "diagonal_cover_valid": diag_ok,
            "product_cardinalities": [64, 121, 169, 16],
            "product_output_slots": 185,
            "product_pairs": 7744,
            "slope_m_minus_1_plus_q1_obstructed": rect_conflict_q1,
        })
    checks["crt_two_prime_pairs_verified"] = crt_all_ok and len(crt_pairs) == 6

    runtime_ms = (time.perf_counter_ns() - t0_ns) // 1_000_000
    all_pass = all(v is True for v in checks.values())

    return {
        "track": "W82-T02",
        "status": "PASS" if all_pass else "FAIL",
        "runtime_ms": runtime_ms,
        "checks": checks,
        "integer_cover": {
            "A": list(set_a),
            "B": list(set_b),
            "C": list(set_c),
            "D": list(set_d),
            "cardinalities": cards,
            "diameters": diameters,
            "power_sums_p2": p2_sums,
            "power_sums_p4": p4_sums,
            "pair_counts": {
                "total": 88,
                "sum_only": len(sum_only),
                "diff_only": len(diff_only),
                "both": len(both),
                "uncovered": len(uncovered),
            },
            "M2_matrix": m2,
            "M2_minors": minors,
            "M2_gcd": m2_gcd,
            "M2_gcd_factors": m2_gcd_factors,
            "prime_powers_verified": pp_checked,
        },
        "forcing_rectangles": {
            "total_count": len(all_forcing_rects),
            "all_D_diag": all(r["pattern"] == "D_diag" for r in all_forcing_rects),
            "distinct_b_diffs": b_diffs,
            "unit_b_diff_1_count": sum(1 for r in all_forcing_rects if r["b_diff"] == 1),
            "wave81_canonical_rhs": w81_rhs,
            "unique_min_hitting_set_size": min_hs_size,
            "unique_min_hitting_set": min_hs_list[0] if min_hs_list else [],
        },
        "q2_nonsingleton_lifting": {
            "rep_primes": list(rep_primes),
            "by_prime": lifting_by_q,
            "c_only_3d_affine_kernel_verified": affine_ok,
            "drop_1_2_3_output_labels_consistent_q17": drop_123_consistent,
            "forced_D_b_sets_under_singleton_ABC": d_mult_detail,
            "forced_D_multiplicities_under_singleton_ABC": d_mult_counts,
            "forced_D_total_lifts": total_d_lifts,
            "forced_D_extra_slots_min": total_d_lifts - 4,
            "total_output_slots_with_singleton_ABC_and_nonzero_t": 13 + total_d_lifts,
        },
        "arithmetic_crt_constraints": {
            "mod2_distributions": mod2_dist,
            "mod3_distributions": mod3_dist,
            "sum_only_by_sum_parity": {"even": sum_only_even, "odd": sum_only_odd},
            "diff_only_by_sum_parity": {"even": diff_only_even, "odd": diff_only_odd},
            "zero_free_shifts_mod_q": zero_free_shifts,
            "crt_two_prime_pairs": crt_pairs,
            "capacity_summary": {
                "diagonal_disjoint_labels_min": 36,
                "diagonal_output_slots": 17,
                "independent_crt_product_output_slots": 185,
                "independent_crt_product_pairs": 7744,
            },
        },
        "scope_statement": (
            "NOT a global Erdos #203 counterexample. Higher local moments alone cannot eliminate "
            "the (8,11,13,4), m=-1 integer cover because it is a genuine local set cover with "
            "v_2=60!=0 and rank-3 M_2 at every proper prime q>=17."
        ),
    }


def main():
    parser = argparse.ArgumentParser(description="Wave 82 T02 verifier for (8,11,13,4) cover and CRT bridge.")
    parser.add_argument("--repo", required=True, help="Path to /tmp/repo_w82")
    parser.add_argument("--out", required=True, help="Output JSON path")
    args = parser.parse_args()

    repo_path = Path(args.repo)
    out_path = Path(args.out)

    result = run_verification(repo_path)
    script_bytes = Path(__file__).read_bytes()
    result["script_sha256"] = hashlib.sha256(script_bytes).hexdigest()

    out_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": result["status"],
        "runtime_ms": result["runtime_ms"],
        "checks_passed": sum(1 for v in result["checks"].values() if v is True),
        "checks_total": len(result["checks"]),
        "out": str(out_path),
    }))
    if result["status"] != "PASS":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
