#!/usr/bin/env python3
"""Wave 83 Track T03: Actual Prime-Label & Joint-Order Arithmetic/CRT Bridge.

Pure Python 3 stdlib, deterministic, strictly read-only on --repo.
"""

import argparse
import hashlib
import itertools
import json
import math
import time
from pathlib import Path

INT_A = (-4, -3, -2, -1, 1, 2, 3, 4)
INT_B = tuple(range(-5, 6))
INT_C = (-8, -6, -4, -3, -2, -1, 0, 1, 2, 3, 4, 6, 8)
INT_D = (-3, -1, 1, 3)

CRT_PRIMES = (17, 19, 23, 29)
ARITH_Q_LIST = (13, 17, 19, 23)
PRIME_BOUND = 200000


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify_cover(shape, q, m, A, B, C, D):
    sets = [list(A), list(B), list(C), list(D)]
    for vals in sets:
        if any(not isinstance(x, int) for x in vals):
            raise ValueError("Non-integer element in cover set")
    if [len(s) for s in sets] != list(shape):
        raise ValueError(f"Shape mismatch: expected {shape}, got {[len(s) for s in sets]}")
    if any(len(set(s)) != len(s) for s in sets):
        raise ValueError("Duplicate elements in cover set")
    if q is not None:
        if any(not (0 <= x < q) for s in sets for x in s):
            raise ValueError(f"Element out of range [0, {q})")
        c_set = set(C)
        d_set = set(D)
        uncovered = sum(
            1 for a in A for b in B if (a + b) % q not in c_set and (a + m * b) % q not in d_set
        )
    else:
        c_set = set(C)
        d_set = set(D)
        uncovered = sum(
            1 for a in A for b in B if (a + b) not in c_set and (a + m * b) not in d_set
        )
    return {
        "shape": list(shape),
        "q": q,
        "m": m,
        "pairs_total": len(A) * len(B),
        "uncovered_pairs": uncovered,
        "valid": uncovered == 0,
    }


def classify_integer_cover_mod_q(q):
    c_map = {x % q: x for x in INT_C}
    d_map = {x % q: x for x in INT_D}
    c_only = []
    d_only = []
    both = []
    wrap_pairs = []
    int_c_set = set(INT_C)
    for a in INT_A:
        for b in INT_B:
            in_c = (a + b) % q in c_map
            in_d = (a - b) % q in d_map
            require(in_c or in_d, f"Integer cover fails mod {q} at ({a}, {b})")
            if in_c and in_d:
                both.append((a, b))
                if (a + b) not in int_c_set:
                    wrap_pairs.append((a, b, c_map[(a + b) % q], d_map[(a - b) % q]))
            elif in_c:
                c_only.append((a, b))
            else:
                d_only.append((a, b))
    return {
        "q": q,
        "c_only": len(c_only),
        "d_only": len(d_only),
        "both": len(both),
        "mandatory_equations": len(c_only) + len(d_only),
        "wrap_pairs": [list(t) for t in wrap_pairs],
        "_c_only_set": set(c_only),
        "_d_only_set": set(d_only),
    }



SCALE_12 = 1000000000000


def _fmt_ratio(num, den, digits=10):
    if den == 0:
        return "0"
    mult = 10 ** digits
    scaled = (num * mult + den // 2) // den
    whole = scaled // mult
    frac = scaled % mult
    return f"{whole}.{frac:0{digits}d}"


def build_inventory(repo_path):
    roots_dir = repo_path.joinpath(
        "erdos-203", "astra63-frontier", "waves48-63-audit-notes", "wave82", "review", "roots"
    )
    t01 = json.loads(roots_dir.joinpath("t01_replay.json").read_text(encoding="utf-8"))
    rank2 = json.loads(roots_dir.joinpath("rank2_search.json").read_text(encoding="utf-8"))

    # Ledger 1: Integer cover (8, 11, 13, 4), m = -1
    int_over_z = verify_cover((8, 11, 13, 4), None, -1, INT_A, INT_B, INT_C, INT_D)
    int_mod_q = {}
    for q in CRT_PRIMES:
        a_q = [x % q for x in INT_A]
        b_q = [x % q for x in INT_B]
        c_q = [x % q for x in INT_C]
        d_q = [x % q for x in INT_D]
        int_mod_q[str(q)] = verify_cover((8, 11, 13, 4), q, (-1) % q, a_q, b_q, c_q, d_q)

    # Ledger 2: 78 specialization roots (2 rank-3 + 2 new rank-2)
    spec78_entries = []
    for row in t01["specialization_78_partition"]["genuine_local_cover"]:
        w = row["witness"]
        res = verify_cover(row["shape"], row["q"], row["m"], w["A"], w["B"], w["C"], w["D"])
        res["rank_class"] = f"rank-{row['M2_rank']}"
        res["source"] = "t01_replay.json:specialization_78_partition"
        spec78_entries.append(res)

    for row in rank2:
        res = verify_cover(row["shape"], row["q"], row["m"], row["A"], row["B"], row["C"], row["D"])
        res["rank_class"] = "rank-2"
        res["source"] = "rank2_search.json"
        spec78_entries.append(res)

    # Ledger 3: 8 W4/W6 exceptions (4 covers)
    exc8_entries = []
    for row in t01["exceptions_8_partition"]["genuine_local_cover"]:
        w = row["witness"]
        res = verify_cover(row["shape"], row["q"], row["m"], w["A"], w["B"], w["C"], w["D"])
        res["rank_class"] = f"rank-{row['M2_rank']}"
        res["source"] = "t01_replay.json:exceptions_8_partition"
        exc8_entries.append(res)

    # Deduplicate by (tuple(shape), q, m) across finite ledgers to avoid naive double-counting
    all_finite_keys = set()
    for entry in spec78_entries + exc8_entries:
        all_finite_keys.add((tuple(entry["shape"]), entry["q"], entry["m"]))

    q_class = {}
    q_class_internal = {}
    for q in CRT_PRIMES:
        info = classify_integer_cover_mod_q(q)
        q_class_internal[q] = info
        q_class[str(q)] = {k: v for k, v in info.items() if not k.startswith("_")}

    return {
        "integer_cover_family": {
            "shape": [8, 11, 13, 4],
            "m": -1,
            "valid_for": "all primes q >= 17 (and over Z)",
            "over_Z": int_over_z,
            "mod_q_checks": int_mod_q,
            "q_residue_classification": q_class,
        },
        "specialization_78_roots_ledger": {
            "ledger_total_candidates": t01["specialization_78_partition"]["total"],
            "witnessed_cover_count": len(spec78_entries),
            "covers": spec78_entries,
        },
        "w4_w6_exceptions_8_ledger": {
            "ledger_total_candidates": t01["exceptions_8_partition"]["total"],
            "witnessed_cover_count": len(exc8_entries),
            "covers": exc8_entries,
        },
        "deduplication_note": (
            "Ledgers are reported separately and NOT naively summed without key deduplication. "
            "Across the two finite ledgers, there are "
            f"{len(all_finite_keys)} distinct (shape, q, m) keys plus the separate integer cover family (8,11,13,4), m=-1."
        ),
        "distinct_finite_cover_keys": len(all_finite_keys),
    }, q_class_internal


def verify_crt_boundary(q_class_internal):
    pair_results = []
    for q1, q2 in itertools.combinations(CRT_PRIMES, 2):
        n = q1 * q2
        # 1. Diagonal embedding mod q1*q2
        a_diag = [x % n for x in INT_A]
        b_diag = [x % n for x in INT_B]
        c_diag = [x % n for x in INT_C]
        d_diag = [x % n for x in INT_D]
        diag_check = verify_cover((8, 11, 13, 4), n, (-1) % n, a_diag, b_diag, c_diag, d_diag)

        # 2. Naive independent Cartesian product over Z/q1 x Z/q2 ~= Z/(q1*q2)
        c1 = {x % q1 for x in INT_C}
        d1 = {x % q1 for x in INT_D}
        c2 = {x % q2 for x in INT_C}
        d2 = {x % q2 for x in INT_D}

        inv_q1_mod_q2 = pow(q1, -1, q2)

        def crt(r1, r2):
            k = ((r2 - r1) * inv_q1_mod_q2) % q2
            return r1 + q1 * k

        # Explicit counterexample: coord 1 is (-4, -4) [C-only], coord 2 is (-4, -3) [D-only]
        ce_a = crt((-4) % q1, (-4) % q2)
        ce_b = crt((-4) % q1, (-3) % q2)
        ce_sum_in_c1 = (ce_a + ce_b) % q1 in c1
        ce_sum_in_c2 = (ce_a + ce_b) % q2 in c2
        ce_diff_in_d1 = (ce_a - ce_b) % q1 in d1
        ce_diff_in_d2 = (ce_a - ce_b) % q2 in d2
        ce_fails_global_sum = not (ce_sum_in_c1 and ce_sum_in_c2)
        ce_fails_global_diff = not (ce_diff_in_d1 and ce_diff_in_d2)

        # Exact count over all 88 * 88 = 7,744 product pairs
        c_prod = {crt(x % q1, y % q2) for x in INT_C for y in INT_C}
        d_prod = {crt(x % q1, y % q2) for x in INT_D for y in INT_D}
        total_pairs = 0
        fail_count = 0
        for a1 in INT_A:
            for b1 in INT_B:
                for a2 in INT_A:
                    for b2 in INT_B:
                        a = crt(a1 % q1, a2 % q2)
                        b = crt(b1 % q1, b2 % q2)
                        total_pairs += 1
                        if ((a + b) % n not in c_prod) and ((a - b) % n not in d_prod):
                            fail_count += 1

        c_only_1 = len(q_class_internal[q1]["_c_only_set"])
        d_only_1 = len(q_class_internal[q1]["_d_only_set"])
        c_only_2 = len(q_class_internal[q2]["_c_only_set"])
        d_only_2 = len(q_class_internal[q2]["_d_only_set"])
        formula_fails = c_only_1 * d_only_2 + d_only_1 * c_only_2

        pair_results.append({
            "q1": q1,
            "q2": q2,
            "modulus": n,
            "diagonal_embedding": diag_check,
            "naive_product": {
                "total_pairs": total_pairs,
                "failed_pairs": fail_count,
                "formula_c1d2_plus_d1c2": formula_fails,
                "formula_matches": fail_count == formula_fails,
                "counterexample_coord1_C_only_coord2_D_only": {
                    "coord1_pair": [-4, -4],
                    "coord2_pair": [-4, -3],
                    "a_mod_n": ce_a,
                    "b_mod_n": ce_b,
                    "sum_mod_q1_in_C": ce_sum_in_c1,
                    "sum_mod_q2_in_C": ce_sum_in_c2,
                    "diff_mod_q1_in_D": ce_diff_in_d1,
                    "diff_mod_q2_in_D": ce_diff_in_d2,
                    "fails_global_sum": ce_fails_global_sum,
                    "fails_global_diff": ce_fails_global_diff,
                },
            },
        })
    return pair_results


def build_spf_sieve(limit):
    spf = list(range(limit + 1))
    spf[0] = 0
    if limit >= 1:
        spf[1] = 1
    r = math.isqrt(limit)
    for i in range(2, r + 1):
        if spf[i] == i:
            step = i
            for j in range(i * i, limit + 1, step):
                if spf[j] == j:
                    spf[j] = i
    return spf


def prime_factors_unique(n, spf):
    res = []
    while n > 1:
        p = spf[n]
        res.append(p)
        while n % p == 0:
            n //= p
    return res


def mult_order(base, mod, pfactors_phi):
    if base % mod == 0:
        return 0
    phi = mod - 1
    order = phi
    for f in pfactors_phi:
        while order % f == 0 and pow(base, order // f, mod) == 1:
            order //= f
    return order


def analyze_prime_slopes(bound, q_list):
    spf = build_spf_sieve(bound)
    primes = [p for p in range(5, bound + 1) if spf[p] == p]
    results = {}

    for q in q_list:
        primes_q_div_pm1 = 0
        primes_q_div_ep = 0
        primes_q_not_div_ep = 0
        slope_counts = {str(m): 0 for m in range(q)}
        slope_counts["inf"] = 0
        slope_density = {str(m): 0 for m in range(q)}
        slope_density["inf"] = 0
        total_density_ep = 0

        # Track whether 6^((p-1)/q) == 1 and 2^((p-1)/q) != 1 (strictly at (p-1)/q level)
        count_m_neg1_pm1_test = 0
        count_m_pos1_pm1_test = 0
        example_m_neg1 = []
        example_m_pos1 = []

        for p in primes:
            pm1 = p - 1
            if pm1 % q != 0:
                continue
            primes_q_div_pm1 += 1
            pf = prime_factors_unique(pm1, spf)
            ord2 = mult_order(2, p, pf)
            ord3 = mult_order(3, p, pf)
            ep = math.lcm(ord2, ord3)

            if ep % q != 0:
                primes_q_not_div_ep += 1
                continue

            primes_q_div_ep += 1
            inv_ep = SCALE_12 // ep
            total_density_ep += inv_ep

            # Exact slope m in H_p / H_p^q where line is a + m*b == 0 (mod q), i.e. 3^(ep/q) == (2^(ep/q))^m (mod p)
            exp = ep // q
            alpha = pow(2, exp, p)
            beta = pow(3, exp, p)

            if alpha == 1:
                slope_key = "inf"
            elif beta == 1:
                slope_key = "0"
            else:
                found = None
                cur = alpha
                for m in range(1, q):
                    if cur == beta:
                        found = m
                        break
                    cur = (cur * alpha) % p
                require(found is not None, f"Failed to find slope for p={p}, q={q}")
                slope_key = str(found)

            slope_counts[slope_key] += 1
            slope_density[slope_key] += inv_ep

            # Also check the (p-1)/q criterion explicitly noted in the task
            exp_pm1 = pm1 // q
            if pow(2, exp_pm1, p) != 1 and pow(6, exp_pm1, p) == 1:
                count_m_neg1_pm1_test += 1
            if pow(2, exp_pm1, p) != 1 and pow(2, exp_pm1, p) == pow(3, exp_pm1, p):
                count_m_pos1_pm1_test += 1

            if slope_key == str(q - 1) and len(example_m_neg1) < 5:
                example_m_neg1.append({
                    "p": p,
                    "ord2": ord2,
                    "ord3": ord3,
                    "e_p": ep,
                    "p_minus_1_div_ep": pm1 // ep,
                })
            if slope_key == "1" and len(example_m_pos1) < 5:
                example_m_pos1.append({
                    "p": p,
                    "ord2": ord2,
                    "ord3": ord3,
                    "e_p": ep,
                    "p_minus_1_div_ep": pm1 // ep,
                })

        all_slopes_realized = all(c > 0 for c in slope_counts.values())
        m_neg1_key = str(q - 1)
        m_pos1_key = "1"
        results[str(q)] = {
            "q": q,
            "prime_bound": bound,
            "primes_q_div_p_minus_1": primes_q_div_pm1,
            "primes_q_div_e_p": primes_q_div_ep,
            "primes_q_not_div_e_p": primes_q_not_div_ep,
            "all_q_plus_1_projective_slopes_realized": all_slopes_realized,
            "realized_slope_count": sum(1 for c in slope_counts.values() if c > 0),
            "slope_counts": slope_counts,
            "slope_density_sum_1_over_ep": {k: _fmt_ratio(v, SCALE_12, 10) for k, v in slope_density.items()},
            "total_density_sum_1_over_ep": _fmt_ratio(total_density_ep, SCALE_12, 10),
            "m_neg1_mod_q": {
                "slope_label": m_neg1_key,
                "prime_count": slope_counts[m_neg1_key],
                "pm1_criterion_count": count_m_neg1_pm1_test,
                "density_sum_1_over_ep": _fmt_ratio(slope_density[m_neg1_key], SCALE_12, 10),
                "fraction_of_q_div_ep_primes": _fmt_ratio(slope_counts[m_neg1_key], primes_q_div_ep, 6),
                "fraction_of_density": _fmt_ratio(slope_density[m_neg1_key], total_density_ep, 6),
                "sample_primes": example_m_neg1,
            },
            "m_pos1_mod_q": {
                "slope_label": m_pos1_key,
                "prime_count": slope_counts[m_pos1_key],
                "pm1_criterion_count": count_m_pos1_pm1_test,
                "density_sum_1_over_ep": _fmt_ratio(slope_density[m_pos1_key], SCALE_12, 10),
                "fraction_of_q_div_ep_primes": _fmt_ratio(slope_counts[m_pos1_key], primes_q_div_ep, 6),
                "fraction_of_density": _fmt_ratio(slope_density[m_pos1_key], total_density_ep, 6),
                "sample_primes": example_m_pos1,
            },
        }

    # Cross-check finite-cover slopes against actual prime slope counts
    finite_cover_slope_checks = [
        {"q": 13, "m": 2, "count": results["13"]["slope_counts"]["2"], "density": results["13"]["slope_density_sum_1_over_ep"]["2"]},
        {"q": 13, "m": 7, "count": results["13"]["slope_counts"]["7"], "density": results["13"]["slope_density_sum_1_over_ep"]["7"]},
        {"q": 13, "m": 12, "count": results["13"]["slope_counts"]["12"], "density": results["13"]["slope_density_sum_1_over_ep"]["12"]},
        {"q": 17, "m": 2, "count": results["17"]["slope_counts"]["2"], "density": results["17"]["slope_density_sum_1_over_ep"]["2"]},
        {"q": 17, "m": 9, "count": results["17"]["slope_counts"]["9"], "density": results["17"]["slope_density_sum_1_over_ep"]["9"]},
        {"q": 19, "m": 2, "count": results["19"]["slope_counts"]["2"], "density": results["19"]["slope_density_sum_1_over_ep"]["2"]},
        {"q": 23, "m": 2, "count": results["23"]["slope_counts"]["2"], "density": results["23"]["slope_density_sum_1_over_ep"]["2"]},
    ]

    return {
        "prime_bound": bound,
        "total_primes_5_to_bound": len(primes),
        "by_q": results,
        "finite_cover_slope_checks": finite_cover_slope_checks,
        "interpretation": (
            "Individual slope congruences m = +1, m = -1, and every witnessed finite-cover slope m mod q "
            "ARE arithmetically realized by many actual primes p <= 200,000 with q | e_p (all q+1 projective slopes "
            "in P^1(F_q) occur for q in {13,17,19,23}). Thus local slope congruence alone does NOT obstruct "
            "either (8,11,13,4) or the 8 finite covers. However, this does NOT establish a global prime-covering "
            "witness: each real prime p covers only a single residue class modulo e_p (contributing density 1/e_p, "
            "not 1/q), and simultaneous assignment of distinct actual primes to all required (a,b) lines with "
            "matching joint orders and offsets remains open."
        ),
    }


def main():
    t0 = time.monotonic_ns()
    parser = argparse.ArgumentParser(description="Wave 83 Track T03 Arithmetic/Prime/CRT Bridge")
    parser.add_argument("--repo", required=True, help="Path to repo checkout (/tmp/repo_w82)")
    parser.add_argument("--out", required=True, help="Path to output JSON file")
    args = parser.parse_args()

    repo_path = Path(args.repo)
    inventory, q_class_internal = build_inventory(repo_path)
    crt_results = verify_crt_boundary(q_class_internal)
    prime_bridge = analyze_prime_slopes(PRIME_BOUND, ARITH_Q_LIST)

    spec_valid = all(c["valid"] for c in inventory["specialization_78_roots_ledger"]["covers"])
    exc_valid = all(c["valid"] for c in inventory["w4_w6_exceptions_8_ledger"]["covers"])
    int_z_valid = inventory["integer_cover_family"]["over_Z"]["valid"]
    int_mod_valid = all(v["valid"] for v in inventory["integer_cover_family"]["mod_q_checks"].values())
    q17_corrected = (
        inventory["integer_cover_family"]["q_residue_classification"]["17"]["c_only"] == 60
        and inventory["integer_cover_family"]["q_residue_classification"]["17"]["d_only"] == 14
        and inventory["integer_cover_family"]["q_residue_classification"]["17"]["both"] == 14
        and inventory["integer_cover_family"]["q_residue_classification"]["17"]["mandatory_equations"] == 74
    )
    q19_plus_ok = all(
        inventory["integer_cover_family"]["q_residue_classification"][str(q)]["c_only"] == 60
        and inventory["integer_cover_family"]["q_residue_classification"][str(q)]["d_only"] == 16
        and inventory["integer_cover_family"]["q_residue_classification"][str(q)]["both"] == 12
        and inventory["integer_cover_family"]["q_residue_classification"][str(q)]["mandatory_equations"] == 76
        for q in (19, 23, 29)
    )
    diag_all_valid = all(r["diagonal_embedding"]["valid"] for r in crt_results) and len(crt_results) == 6
    product_all_fail = all(
        r["naive_product"]["total_pairs"] == 7744
        and r["naive_product"]["failed_pairs"] > 0
        and r["naive_product"]["formula_matches"]
        and r["naive_product"]["counterexample_coord1_C_only_coord2_D_only"]["fails_global_sum"]
        and r["naive_product"]["counterexample_coord1_C_only_coord2_D_only"]["fails_global_diff"]
        for r in crt_results
    )
    all_slopes_ok = all(
        prime_bridge["by_q"][str(q)]["all_q_plus_1_projective_slopes_realized"]
        for q in ARITH_Q_LIST
    )
    m_neg1_realized = all(
        prime_bridge["by_q"][str(q)]["m_neg1_mod_q"]["prime_count"] > 0
        for q in ARITH_Q_LIST
    )
    m_pos1_realized = all(
        prime_bridge["by_q"][str(q)]["m_pos1_mod_q"]["prime_count"] > 0
        for q in ARITH_Q_LIST
    )

    checks = {
        "integer_cover_valid_over_Z": int_z_valid,
        "integer_cover_valid_mod_17_19_23_29": int_mod_valid,
        "q17_modular_classification_60_14_14_74": q17_corrected,
        "q19_23_29_classification_60_16_12_76": q19_plus_ok,
        "spec78_4_covers_valid": spec_valid and len(inventory["specialization_78_roots_ledger"]["covers"]) == 4,
        "exceptions8_4_covers_valid": exc_valid and len(inventory["w4_w6_exceptions_8_ledger"]["covers"]) == 4,
        "finite_covers_8_distinct_keys": inventory["distinct_finite_cover_keys"] == 8,
        "crt_diagonal_6_pairs_valid": diag_all_valid,
        "crt_naive_product_fails_all_6_pairs": product_all_fail,
        "actual_primes_realize_all_projective_slopes": all_slopes_ok,
        "actual_primes_realize_m_neg1_all_q": m_neg1_realized,
        "actual_primes_realize_m_pos1_all_q": m_pos1_realized,
    }

    if not all(type(v) is bool and v for v in checks.values()):
        raise RuntimeError(f"Check failed: {checks}")

    elapsed_ms = (time.monotonic_ns() - t0) // 1000000
    payload = {
        "track": "W83-T03",
        "status": "PASS",
        "title": "Actual Prime-Label & Joint-Order Arithmetic/CRT Bridge",
        "repo": str(repo_path),
        "elapsed_ms": elapsed_ms,
        "checks": checks,
        "all_checks_passed": True,
        "inventory": inventory,
        "crt_boundary": crt_results,
        "prime_label_joint_order_bridge": prime_bridge,
    }

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_text = json.dumps(payload, indent=2) + "\n"
    out_path.write_text(out_text, encoding="utf-8", newline="\n")
    digest = hashlib.sha256(out_path.read_bytes()).hexdigest()
    print(f"W83-T03 PASS ({len(checks)}/{len(checks)} checks) in {elapsed_ms} ms | out={out_path} | sha256={digest}")


if __name__ == "__main__":
    main()
