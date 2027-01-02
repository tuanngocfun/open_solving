"""Wave 81 Track 2: 7 Generic W4-Consistent Strata & W5/W6 Attack + 409 q<=307 Cases."""
import ast
import json
import math
import os
import sys
from collections import Counter
from functools import lru_cache
from itertools import combinations
from pathlib import Path
from sympy import Poly, QQ, Symbol, sympify


def check_ast_0_0_0(script_path):
    source = Path(script_path).read_text(encoding="utf-8")
    tree = ast.parse(source, filename=str(script_path))
    floats = 0
    asserts = 0
    divs = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            floats += 1
        elif isinstance(node, ast.Assert):
            asserts += 1
        elif isinstance(node, ast.Div):
            divs += 1
    return {
        "floats": floats,
        "asserts": asserts,
        "divs": divs,
        "ok": floats == 0 and asserts == 0 and divs == 0,
    }


def require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def tuples_sum(w, allow_parts):
    res = []
    for k0 in allow_parts:
        for k1 in allow_parts:
            for k2 in allow_parts:
                k3 = w - k0 - k1 - k2
                if k3 in allow_parts:
                    res.append((k0, k1, k2, k3))
    return tuple(res)


T6_24 = tuples_sum(6, (0, 2, 4))
T5_23 = tuples_sum(5, (0, 2, 3))
T6_3 = tuples_sum(6, (0, 3))

M_SYM = Symbol("m")
ZERO_Q = Poly(0, M_SYM, domain=QQ)
ONE_Q = Poly(1, M_SYM, domain=QQ)


@lru_cache(None)
def k_poly(u, v, c, d):
    if min(u, v, c, d) < 0 or u + v != c + d:
        return ZERO_Q
    expr = 0
    for j in range(d + 1):
        if 0 <= v - j <= c:
            expr += math.comb(c, v - j) * math.comb(d, j) * (M_SYM ** j)
    return Poly(expr, M_SYM, domain=QQ)


def coeff_poly(sh, w, tw, ds):
    a, b, c, d = sh
    return k_poly(a - 1 - w + tw + ds[0], b - 1 - tw + ds[1], c - ds[2], d - ds[3])


def mat_poly(sh, w):
    return [
        [coeff_poly(sh, w, tw, (w if i == j else 0 for i in range(4))) for j in range(4)]
        for tw in range(w + 1)
    ]


def mat_poly_clean(sh, w):
    return [
        [coeff_poly(sh, w, tw, tuple(w if i == j else 0 for i in range(4))) for j in range(4)]
        for tw in range(w + 1)
    ]


def rref_poly_mod(A, f):
    R = [[x.rem(f) for x in row] for row in A]
    pivots = []
    r = 0
    nrows = len(R)
    ncols = len(R[0])
    for j in range(ncols):
        i = None
        for idx in range(r, nrows):
            if not R[idx][j].is_zero:
                i = idx
                break
        if i is None:
            continue
        R[r], R[i] = R[i], R[r]
        inv = R[r][j].invert(f)
        R[r] = [(x * inv).rem(f) for x in R[r]]
        for idx in range(nrows):
            if idx != r and not R[idx][j].is_zero:
                z = R[idx][j]
                R[idx] = [(x - z * y).rem(f) for x, y in zip(R[idx], R[r])]
        pivots.append(j)
        r += 1
        if r == nrows:
            break
    return R, pivots


def analyze_char0_strata(w4_strata):
    records = []
    eliminated = 0
    remaining = 0
    for entry in w4_strata:
        sh = tuple(entry["shape"])
        a, b, c, d = sh
        f_str = entry["f"]
        f = Poly(sympify(f_str), M_SYM, domain=QQ)
        h2 = [
            Poly(x, M_SYM, domain=QQ).rem(f)
            for x in [
                -M_SYM * a * (a + 1),
                b * (b + 1),
                (M_SYM - 1) * c * (c - 1),
                -M_SYM * (M_SYM - 1) * d * (d - 1),
            ]
        ]
        M2 = mat_poly_clean(sh, 2)
        M3 = mat_poly_clean(sh, 3)
        M4 = mat_poly_clean(sh, 4)
        M5 = mat_poly_clean(sh, 5)
        M6 = mat_poly_clean(sh, 6)

        _, piv2 = rref_poly_mod(M2, f)
        require(len(piv2) == 3, f"Expected r2=3 for {sh}, got {len(piv2)}")
        for row in M2:
            val = sum((x * y for x, y in zip(row, h2)), ZERO_Q).rem(f)
            require(val.is_zero, f"Kernel h2 failed M2*h2=0 for {sh}")

        act4 = [j for j, n in enumerate(sh) if n >= 4]
        act5 = [j for j, n in enumerate(sh) if n >= 5]
        act6 = [j for j, n in enumerate(sh) if n >= 6]

        A4 = [[row[j] for j in act4] for row in M4]
        rhs4 = []
        for tw in range(5):
            z = ZERO_Q
            for j, l in combinations(range(4), 2):
                ds = tuple(2 if (i == j or i == l) else 0 for i in range(4))
                z = (z + h2[j] * h2[l] * coeff_poly(sh, 4, tw, ds)).rem(f)
            if a < 4:
                z = (z + h2[0] * h2[0] * M4[tw][0]).rem(f)
            rhs4.append((-z).rem(f))
        R4, piv4 = rref_poly_mod([row + [y] for row, y in zip(A4, rhs4)], f)
        require(len(act4) not in piv4, f"Expected W4 consistent for {sh}")
        require(len(piv4) == len(act4), f"Expected unique W4 solution for {sh}")
        w4 = [ZERO_Q, ZERO_Q, ZERO_Q, ZERO_Q]
        for idx, j in enumerate(act4):
            w4[j] = R4[idx][len(act4)].rem(f)
        if a < 4:
            w4[0] = (h2[0] * h2[0]).rem(f)

        R3, piv3 = rref_poly_mod(M3, f)
        r3 = len(piv3)
        A5 = [[row[j] for j in act5] for row in M5]
        A6 = [[row[j] for j in act6] for row in M6]
        _, piv5 = rref_poly_mod(A5, f)
        r5 = len(piv5)
        _, piv6 = rref_poly_mod(A6, f)
        r6 = len(piv6)

        rhs6_t3 = []
        for tw in range(7):
            z = ZERO_Q
            for ks in T6_24:
                p = ONE_Q
                for j, kj in enumerate(ks):
                    if kj == 2:
                        p = (p * h2[j]).rem(f)
                    elif kj == 4:
                        p = (p * w4[j]).rem(f)
                z = (z + p * coeff_poly(sh, 6, tw, ks)).rem(f)
            if a <= 5:
                extra = (2 * h2[0] * w4[0] - h2[0] * h2[0] * h2[0]).rem(f)
                z = (z + extra * M6[tw][0]).rem(f)
            rhs6_t3.append((-z).rem(f))

        _, piv6_t3 = rref_poly_mod([row + [y] for row, y in zip(A6, rhs6_t3)], f)
        s6_t3 = len(piv6_t3)

        rec = {
            "shape": list(sh),
            "f": f_str,
            "f_degree": int(f.degree()),
            "w4_rank": len(piv4),
            "w4_active": len(act4),
            "m3_rank": r3,
            "w5_rank": r5,
            "w5_active": len(act5),
            "w6_rank": r6,
            "w6_active": len(act6),
            "w6_t3_aug_rank": s6_t3,
        }

        if r3 == 4:
            rec["v3_status"] = "forced_zero"
            if s6_t3 > r6:
                rec["outcome"] = "eliminated_at_w6"
                eliminated += 1
            else:
                rec["outcome"] = "remaining_after_w6"
                rec["remaining_structure"] = "1d_t_family_v3_0_v5_0"
                remaining += 1
        elif r3 == 3:
            free_cols = [j for j in range(4) if j not in piv3]
            require(len(free_cols) == 1, f"Expected 1 free col in M3 for {sh}")
            fj = free_cols[0]
            h3 = [ZERO_Q, ZERO_Q, ZERO_Q, ZERO_Q]
            h3[fj] = ONE_Q
            for ri, pj in enumerate(piv3):
                h3[pj] = (-R3[ri][fj]).rem(f)

            rhs5 = []
            for tw in range(6):
                z = ZERO_Q
                for ks in T5_23:
                    p = ONE_Q
                    for j, kj in enumerate(ks):
                        if kj == 2:
                            p = (p * h2[j]).rem(f)
                        elif kj == 3:
                            p = (p * h3[j]).rem(f)
                    z = (z + p * coeff_poly(sh, 5, tw, ks)).rem(f)
                if a <= 4:
                    extra = (2 * h2[0] * h3[0]).rem(f)
                    z = (z + extra * M5[tw][0]).rem(f)
                rhs5.append((-z).rem(f))
            _, piv5_aug = rref_poly_mod([row + [y] for row, y in zip(A5, rhs5)], f)
            s5 = len(piv5_aug)
            rec["w5_s_nonzero_aug_rank"] = s5

            if s5 > r5:
                rec["v3_status"] = "w5_forces_s_zero"
                if s6_t3 > r6:
                    rec["outcome"] = "eliminated_at_w5_w6"
                    eliminated += 1
                else:
                    rec["outcome"] = "remaining_after_w6"
                    rec["remaining_structure"] = "1d_t_family_s_forced_zero"
                    remaining += 1
            else:
                rec["v3_status"] = "s_nonzero_w5_consistent"
                rhs6_s2 = []
                for tw in range(7):
                    z = ZERO_Q
                    for ks in T6_3:
                        p = ONE_Q
                        for j, kj in enumerate(ks):
                            if kj == 3:
                                p = (p * h3[j]).rem(f)
                        z = (z + p * coeff_poly(sh, 6, tw, ks)).rem(f)
                    if a <= 5:
                        z = (z + h3[0] * h3[0] * M6[tw][0]).rem(f)
                    rhs6_s2.append((-z).rem(f))
                _, piv6_s2 = rref_poly_mod([row + [y] for row, y in zip(A6, rhs6_s2)], f)
                s6_s2 = len(piv6_s2)
                R6_both, piv6_both = rref_poly_mod(
                    [row + [y1, y2] for row, y1, y2 in zip(A6, rhs6_t3, rhs6_s2)], f
                )
                s6_both = len(piv6_both)
                rec["w6_s2_aug_rank"] = s6_s2
                rec["w6_both_aug_rank"] = s6_both
                if s6_t3 == r6:
                    rec["outcome"] = "remaining_after_w6"
                    rec["remaining_structure"] = "2d_t_s_space"
                    remaining += 1
                elif s6_both == r6 + 1 and s6_s2 > r6:
                    rec["outcome"] = "remaining_after_w6"
                    rec["remaining_structure"] = "1d_curve_s2_proportional_to_t3"
                    rec["s_zero_killed_at_w6"] = True
                    rec["curve_coeff_relation"] = str(R6_both[r6][len(act6) + 1].as_expr())
                    remaining += 1
                else:
                    rec["outcome"] = "eliminated_at_w6"
                    eliminated += 1
        else:
            raise RuntimeError(f"Unexpected m3_rank={r3} for {sh}")
        records.append(rec)
    return records, eliminated, remaining


@lru_cache(100000)
def k_mod(u, v, c, d, m, q):
    if min(u, v, c, d) < 0 or u + v != c + d:
        return 0
    total = 0
    for j in range(d + 1):
        if 0 <= v - j <= c:
            total += math.comb(c, v - j) * math.comb(d, j) * pow(m, j, q)
    return total % q


def coeff_mod(sh, w, tw, m, q, ds):
    a, b, c, d = sh
    return k_mod(a - 1 - w + tw + ds[0], b - 1 - tw + ds[1], c - ds[2], d - ds[3], m, q)


def mat_mod(sh, w, m, q):
    return [
        [coeff_mod(sh, w, tw, m, q, tuple(w if i == j else 0 for i in range(4))) for j in range(4)]
        for tw in range(w + 1)
    ]


def rref_q(A, q):
    R = [[x % q for x in row] for row in A]
    piv = []
    r = 0
    nrows = len(R)
    ncols = len(R[0])
    for j in range(ncols):
        i = None
        for idx in range(r, nrows):
            if R[idx][j] != 0:
                i = idx
                break
        if i is None:
            continue
        R[r], R[i] = R[i], R[r]
        inv = pow(R[r][j], -1, q)
        R[r] = [(x * inv) % q for x in R[r]]
        for idx in range(nrows):
            if idx != r and R[idx][j] != 0:
                z = R[idx][j]
                R[idx] = [(x - z * y) % q for x, y in zip(R[idx], R[r])]
        piv.append(j)
        r += 1
        if r == nrows:
            break
    return R, piv


def rank_q(A, q):
    return len(rref_q(A, q)[1])


def is_prime(n):
    if n < 2:
        return False
    for i in range(2, math.isqrt(n) + 1):
        if n % i == 0:
            return False
    return True


def run_q_le_307_attack():
    counts = Counter()
    elim_by_shape = Counter()
    rem_by_shape = Counter()
    total_w4 = 0
    for a in range(3, 12):
        for d in range(2, (a + 9) // 2 + 1):
            sh = (a, 11, a + 9 - d, d)
            a, b, c, d = sh
            act4 = [j for j, n in enumerate(sh) if n >= 4]
            act5 = [j for j, n in enumerate(sh) if n >= 5]
            act6 = [j for j, n in enumerate(sh) if n >= 6]
            for q in range(max(sh) + 1, 308):
                if not is_prime(q):
                    continue
                for m in range(2, q):
                    if k_mod(a - 1, b - 1, c, d, m, q) != 0:
                        continue
                    M2 = mat_mod(sh, 2, m, q)
                    if rank_q(M2, q) != 3:
                        continue
                    h2 = [
                        (-m * a * (a + 1)) % q,
                        (b * (b + 1)) % q,
                        ((m - 1) * c * (c - 1)) % q,
                        (-m * (m - 1) * d * (d - 1)) % q,
                    ]
                    M4 = mat_mod(sh, 4, m, q)
                    A4 = [[row[j] for j in act4] for row in M4]
                    rhs4 = []
                    for tw in range(5):
                        z = 0
                        for j, l in combinations(range(4), 2):
                            ds = tuple(2 if (i == j or i == l) else 0 for i in range(4))
                            z += h2[j] * h2[l] * coeff_mod(sh, 4, tw, m, q, ds)
                        if a < 4:
                            z += h2[0] * h2[0] * M4[tw][0]
                        rhs4.append((-z) % q)
                    R4, piv4 = rref_q([row + [y] for row, y in zip(A4, rhs4)], q)
                    if len(act4) in piv4:
                        continue
                    total_w4 += 1
                    require(len(piv4) == len(act4), f"Unexpected underdetermined W4 at {sh}, q={q}, m={m}")

                    w4 = [0, 0, 0, 0]
                    for idx, j in enumerate(act4):
                        w4[j] = R4[idx][len(act4)]
                    if a < 4:
                        w4[0] = (h2[0] * h2[0]) % q

                    M3 = mat_mod(sh, 3, m, q)
                    R3, piv3 = rref_q(M3, q)
                    r3 = len(piv3)
                    M5 = mat_mod(sh, 5, m, q)
                    M6 = mat_mod(sh, 6, m, q)
                    A5 = [[row[j] for j in act5] for row in M5]
                    A6 = [[row[j] for j in act6] for row in M6]

                    rhs6_t3 = []
                    for tw in range(7):
                        z = 0
                        for ks in T6_24:
                            p = 1
                            for j, kj in enumerate(ks):
                                if kj == 2:
                                    p = (p * h2[j]) % q
                                elif kj == 4:
                                    p = (p * w4[j]) % q
                            z = (z + p * coeff_mod(sh, 6, tw, m, q, ks)) % q
                        if a <= 5:
                            extra = (2 * h2[0] * w4[0] - h2[0] * h2[0] * h2[0]) % q
                            z = (z + extra * M6[tw][0]) % q
                        rhs6_t3.append((-z) % q)

                    if r3 == 4:
                        r6 = rank_q(A6, q)
                        s6 = rank_q([row + [y] for row, y in zip(A6, rhs6_t3)], q)
                        if s6 > r6:
                            counts["elim_v3zero_w6"] += 1
                            elim_by_shape[str(list(sh))] += 1
                        else:
                            counts["rem_v3zero_w6"] += 1
                            rem_by_shape[str(list(sh))] += 1
                    elif r3 == 3:
                        fj = [j for j in range(4) if j not in piv3][0]
                        h3 = [0, 0, 0, 0]
                        h3[fj] = 1
                        for ri, pj in enumerate(piv3):
                            h3[pj] = (-R3[ri][fj]) % q
                        rhs5 = []
                        for tw in range(6):
                            z = 0
                            for ks in T5_23:
                                p = 1
                                for j, kj in enumerate(ks):
                                    if kj == 2:
                                        p = (p * h2[j]) % q
                                    elif kj == 3:
                                        p = (p * h3[j]) % q
                                z = (z + p * coeff_mod(sh, 5, tw, m, q, ks)) % q
                            if a <= 4:
                                extra = (2 * h2[0] * h3[0]) % q
                                z = (z + extra * M5[tw][0]) % q
                            rhs5.append((-z) % q)
                        r5 = rank_q(A5, q)
                        s5 = rank_q([row + [y] for row, y in zip(A5, rhs5)], q)
                        if s5 > r5:
                            r6 = rank_q(A6, q)
                            s6 = rank_q([row + [y] for row, y in zip(A6, rhs6_t3)], q)
                            if s6 > r6:
                                counts["elim_w5_forces_s0_w6"] += 1
                                elim_by_shape[str(list(sh))] += 1
                            else:
                                counts["rem_w5_forces_s0_w6"] += 1
                                rem_by_shape[str(list(sh))] += 1
                        else:
                            rhs6_s2 = []
                            for tw in range(7):
                                z = 0
                                for ks in T6_3:
                                    p = 1
                                    for j, kj in enumerate(ks):
                                        if kj == 3:
                                            p = (p * h3[j]) % q
                                    z = (z + p * coeff_mod(sh, 6, tw, m, q, ks)) % q
                                if a <= 5:
                                    z = (z + h3[0] * h3[0] * M6[tw][0]) % q
                                rhs6_s2.append((-z) % q)
                            r6 = rank_q(A6, q)
                            s6_t3 = rank_q([row + [y] for row, y in zip(A6, rhs6_t3)], q)
                            s6_both = rank_q(
                                [row + [y1, y2] for row, y1, y2 in zip(A6, rhs6_t3, rhs6_s2)], q
                            )
                            if s6_t3 == r6:
                                counts["rem_r3_3_s0_ok"] += 1
                                rem_by_shape[str(list(sh))] += 1
                            elif s6_both == r6 + 1:
                                s6_s2 = rank_q([row + [y] for row, y in zip(A6, rhs6_s2)], q)
                                if s6_s2 == r6:
                                    counts["elim_r3_3_rhs6s2_in_col"] += 1
                                    elim_by_shape[str(list(sh))] += 1
                                else:
                                    counts["rem_r3_3_curve_s2_t3"] += 1
                                    rem_by_shape[str(list(sh))] += 1
                            else:
                                counts["elim_r3_3_w6_incons"] += 1
                                elim_by_shape[str(list(sh))] += 1
                    else:
                        raise RuntimeError(f"Unexpected r3={r3} at {sh}, q={q}, m={m}")

    eliminated = sum(v for k, v in counts.items() if k.startswith("elim_"))
    remaining = total_w4 - eliminated
    return {
        "total_w4": total_w4,
        "eliminated": eliminated,
        "remaining": remaining,
        "counts": dict(counts),
        "elim_by_shape": dict(sorted(elim_by_shape.items())),
        "rem_by_shape": dict(sorted(rem_by_shape.items())),
    }


def main():
    ast_info = check_ast_0_0_0(__file__)
    require(ast_info["ok"], f"AST check failed: {ast_info}")

    repo_dir = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w80"))
    council_dir = repo_dir.joinpath(
        "erdos-203", "astra63-frontier", "waves48-63-audit-notes", "wave80", "review", "council"
    )
    rn_path = council_dir.joinpath("resultant_next.json")
    re_path = council_dir.joinpath("rank_extended.json")
    require(rn_path.is_file(), f"Missing {rn_path}")
    require(re_path.is_file(), f"Missing {re_path}")

    rn_data = json.loads(rn_path.read_text(encoding="utf-8"))
    re_data = json.loads(re_path.read_text(encoding="utf-8"))

    w4_strata = [x for x in rn_data if x.get("r2") == 3 and x.get("r") == x.get("s")]
    require(len(w4_strata) == 7, f"Expected 7 W4-consistent strata, got {len(w4_strata)}")

    expected_w4_409 = re_data["counts"]["w4_consistent"]
    require(expected_w4_409 == 409, f"Expected 409 in rank_extended.json, got {expected_w4_409}")

    char0_records, strata_elim, strata_rem = analyze_char0_strata(w4_strata)
    require(strata_elim + strata_rem == 7, "Strata counts do not sum to 7")

    fin = run_q_le_307_attack()
    require(fin["total_w4"] == expected_w4_409, f"Finite W4 total mismatch: {fin['total_w4']} vs {expected_w4_409}")
    require(fin["eliminated"] + fin["remaining"] == fin["total_w4"], "Finite counts do not sum to 409")

    out = {
        "track": "T02",
        "status": "PASS",
        "skipped": [],
        "errors": [],
        "w4_consistent_strata_total": 7,
        "strata_eliminated_at_w5_w6": strata_elim,
        "strata_remaining_after_w6": strata_rem,
        "q_le_307_w4_consistent_total": fin["total_w4"],
        "q_le_307_eliminated_at_w5_w6": fin["eliminated"],
        "q_le_307_remaining_after_w6": fin["remaining"],
        "char0_strata": char0_records,
        "q_le_307_breakdown": fin["counts"],
        "q_le_307_elim_by_shape": fin["elim_by_shape"],
        "q_le_307_rem_by_shape": fin["rem_by_shape"],
        "repo_dir_used": str(repo_dir),
        "ast_counts": ast_info,
        "checks": {
            "ast_0_0_0": ast_info["ok"],
            "all_7_strata_analyzed": len(char0_records) == 7,
            "all_409_cases_tested": fin["total_w4"] == 409,
        },
    }
    sys.stdout.write(json.dumps(out, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
