"""Wave 80 Track 4: All-Proper-Prime AP Rigidity Audit & Relaxed Bridge Boundary (B1-B5)."""

import ast
from itertools import combinations, product
import json
from math import gcd
import os
import pathlib
import sys


B1_B5_LEDGER = [
    {
        "id": "B1",
        "title": "Normal-Form & Finite-Period Equivalence",
        "status": "OPEN",
        "note": "Unchanged: finite-period normalization from the global arithmetic problem remains unproven.",
    },
    {
        "id": "B2",
        "title": "Necessary Local Support, Retention vs Replacement & Lift Necessity",
        "status": "OPEN",
        "note": "Wave 80 pinpoints the AP slope-rigidity boundary: duplicate-slot relaxation of <=2 slots in C union D still fails for all 8 proper (q,k) with q in {13,17,19}; canonical replacement C'=[-10,10], D'=[] breaks rigidity at total size 21 = |C|+|D|+1 for every slope m'.",
    },
    {
        "id": "B3",
        "title": "Joint-Order Realizability & Intercept Compatibility",
        "status": "OPEN",
        "note": "Pure-C replacement lifts concentrate all output mass in the single slope-1 family.",
    },
    {
        "id": "B4",
        "title": "Unrestricted CRT/Fiber Obstruction & Local Irredundancy",
        "status": "OPEN",
        "note": "A finite set of prime-level fixed-singleton constraints only forces m = -1 mod prod(q_i), not globally; global replacement C'=[-10,10], D'=[] realizes non-(-1) CRT slopes across multiple primes simultaneously.",
    },
    {
        "id": "B5",
        "title": "Cutoff-Free Finite Obstruction (No-Double-Counting Tail)",
        "status": "OPEN",
        "note": "Cutoff-free uniform finite obstruction across arbitrary q remains unproven.",
    },
]


def need(cond, msg):
    if not cond:
        raise ValueError(msg)


def ast_audit(path_obj):
    src = path_obj.read_text(encoding="utf-8")
    tree = ast.parse(src, filename=str(path_obj))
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
    return {"floats": floats, "asserts": asserts, "divs": divs}


def verify_four_row_certificate(q, k, terms):
    """Verify exact Z/(q^r) rectangle certificate for fixed-singleton AP rigidity."""
    A = list(range(-5, 6))
    B = list(range(-5, 6))
    C = list(range(k - 9, 10 - k))
    D = list(range(-k, k + 1))
    A_set = set(A)
    B_set = set(B)
    C_mod = {x % q: x for x in C}
    D_mod = {x % q: x for x in D}

    a_coeff = {}
    b_coeff = {}
    c_coeff = {}
    d_coeff = {}
    b_d_coeff = {}

    for row in terms:
        a, b, fam, slot, coeff = row
        need(a in A_set and b in B_set, f"out of range pair {(a, b)} for q={q}, k={k}")
        c_hit = C_mod.get((a + b) % q)
        d_hit = D_mod.get((a - b) % q)
        if fam == "C":
            need(c_hit == slot and d_hit is None, f"row {(a, b, fam, slot)} not strictly C for q={q}, k={k}")
            a_coeff[a] = a_coeff.get(a, 0) + coeff
            b_coeff[b] = b_coeff.get(b, 0) + coeff
            c_coeff[slot] = c_coeff.get(slot, 0) - coeff
        elif fam == "D":
            need(d_hit == slot and c_hit is None, f"row {(a, b, fam, slot)} not strictly D for q={q}, k={k}")
            a_coeff[a] = a_coeff.get(a, 0) + coeff
            b_coeff[b] = b_coeff.get(b, 0) - coeff
            b_d_coeff[b] = b_d_coeff.get(b, 0) + coeff
            d_coeff[slot] = d_coeff.get(slot, 0) - coeff
        else:
            raise ValueError(f"unknown family {fam}")

    need(all(v == 0 for v in a_coeff.values()), f"A coeffs did not cancel: {a_coeff}")
    need(all(v == 0 for v in b_coeff.values()), f"B coeffs did not cancel: {b_coeff}")
    need(all(v == 0 for v in c_coeff.values()), f"C coeffs did not cancel: {c_coeff}")
    need(all(v == 0 for v in d_coeff.values()), f"D coeffs did not cancel: {d_coeff}")

    # Literal identity in Z/(q^r): sum_{b} b_d_coeff[b] * (m + 1) * B_b = 0.
    unit_residue = sum(b * c for b, c in b_d_coeff.items())
    need(gcd(abs(unit_residue), q) == 1, f"residual {unit_residue} not a unit mod q={q}")
    return unit_residue


def rref_consistent_mod_q(rows, rhs, q, nvars):
    mat = [r[:] + [b % q] for r, b in zip(rows, rhs)]
    nr = len(mat)
    rank = 0
    for col in range(nvars):
        piv = None
        for j in range(rank, nr):
            if mat[j][col] % q != 0:
                piv = j
                break
        if piv is None:
            continue
        mat[rank], mat[piv] = mat[piv], mat[rank]
        inv = pow(mat[rank][col] % q, q - 2, q)
        mat[rank] = [(v * inv) % q for v in mat[rank]]
        for j in range(nr):
            if j != rank and mat[j][col] % q != 0:
                f = mat[j][col] % q
                mat[j] = [(mat[j][c] - f * mat[rank][c]) % q for c in range(nvars + 1)]
        rank += 1
    for j in range(rank, nr):
        if mat[j][nvars] % q != 0:
            return False, rank
    return True, rank


def build_strict_system(q, k, t=1):
    A = list(range(-5, 6))
    B = list(range(-5, 6))
    C = list(range(k - 9, 10 - k))
    D = list(range(-k, k + 1))
    sets = [A, B, C, D]
    idx = {}
    cur = 0
    for j, S in enumerate(sets):
        for x in S:
            idx[(j, x)] = cur
            cur += 1
    lookup_c = {x % q: x for x in C}
    lookup_d = {x % q: x for x in D}
    rows = []
    rhs = []
    meta = []
    for a, b in product(A, B):
        c = lookup_c.get((a + b) % q)
        d = lookup_d.get((a - b) % q)
        if (c is None) == (d is None):
            continue
        r = [0] * cur
        r[idx[(0, a)]] = 1
        if c is not None:
            carry_c = ((a + b) - c) // q
            r[idx[(1, b)]] = 1
            r[idx[(2, c)]] = -1
            rhs.append((-carry_c) % q)
            meta.append((a, b, "C", c))
        else:
            carry_d = ((a - b) - d) // q
            r[idx[(1, b)]] = -1
            r[idx[(3, d)]] = -1
            rhs.append((-carry_d - t * b) % q)
            meta.append((a, b, "D", d))
        rows.append(r)
    return cur, C, D, rows, rhs, meta


def main():
    repo_dir = pathlib.Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w80"))
    ref_json = repo_dir.joinpath("erdos-203/astra63-frontier/waves48-63-audit-notes/wave79/review/m2/ap_small_primes.json")
    need(ref_json.is_file(), f"missing reference json: {ref_json}")
    ref_data = json.loads(ref_json.read_text(encoding="utf-8"))

    # 1. Verify all 28 finite base cases (q <= 41) with unspecified projected slope.
    small_primes = (13, 17, 19, 23, 29, 31, 37, 41)
    base_cases = []
    for q in small_primes:
        for k in range(1, 5):
            if max(11, 19 - 2 * k, 2 * k + 1) >= q:
                continue
            A = list(range(-5, 6))
            B = list(range(-5, 6))
            C = {x % q for x in range(k - 9, 10 - k)}
            D = {x % q for x in range(-k, k + 1)}
            legal = [
                m for m in range(q)
                if all((a + b) % q in C or (a + m * b) % q in D for a, b in product(A, B))
            ]
            need(legal == [q - 1], f"unexpected projected slopes for q={q}, k={k}: {legal}")
            base_cases.append({"q": q, "k": k, "cover_slopes": legal})
    need(len(base_cases) == 28, f"expected 28 base cases, got {len(base_cases)}")
    need(base_cases == ref_data["finite_base_slope_cases"], "base cases mismatch against ap_small_primes.json")

    # Verify large-q threshold bound for projected slope forced to -1.
    max_abs_5v_minus_4u = max(5 * (k + 1) + 4 * k for k in range(1, 5))
    need(max_abs_5v_minus_4u == 41, f"unexpected large-q threshold {max_abs_5v_minus_4u}")

    # 2. Verify canonical integer cover identity |x+y|+|x-y| = 2*max(|x|,|y|) <= 10.
    for x, y in product(range(-5, 6), range(-5, 6)):
        need(abs(x + y) + abs(x - y) == 2 * max(abs(x), abs(y)), "norm identity failed")
        need(abs(x + y) + abs(x - y) <= 10, "norm bound failed")

    # 3. Independently verify exact 4-row certificates for all proper primes.
    cert_13_4 = [[-3, -4, "D", 1, -1], [-3, 3, "C", 0, 1], [4, -4, "C", 0, -1], [4, 3, "D", 1, 1]]
    cert_17_plus = [[-4, -5, "D", 1, -1], [-4, 4, "C", 0, 1], [5, -5, "C", 0, -1], [5, 4, "D", 1, 1]]

    verified_certs = []
    res_13 = verify_four_row_certificate(13, 4, cert_13_4)
    need(res_13 == 7, f"unexpected unit residue {res_13} for q=13, k=4")
    verified_certs.append({"q": 13, "k": 4, "unit_residue": res_13})

    for k in (2, 3, 4):
        res_17 = verify_four_row_certificate(17, k, cert_17_plus)
        need(res_17 == 9, f"unexpected unit residue {res_17} for q=17, k={k}")
        verified_certs.append({"q": 17, "k": k, "unit_residue": res_17})

    # Verify q >= 19 across all k in {1..4} on primes 19, 23, 29, 31, 37, 41, 43, 47.
    # For q >= 19, gcd(9, q) == 1 and all 4 rows are strictly C or D without wrap-around.
    for q in (19, 23, 29, 31, 37, 41, 43, 47):
        for k in range(1, 5):
            res_q = verify_four_row_certificate(q, k, cert_17_plus)
            need(res_q == 9, f"unexpected unit residue {res_q} for q={q}, k={k}")

    # Cross-check against reference small_prime_extra_certificates.
    ref_certs = ref_data["small_prime_extra_certificates"]
    need(len(ref_certs) == 4, f"expected 4 ref certs, got {len(ref_certs)}")
    for entry in ref_certs:
        got_res = verify_four_row_certificate(entry["q"], entry["k"], entry["certificate"])
        need(got_res == entry["unit_residue"], f"ref cert unit residue mismatch for {entry['q']}, {entry['k']}")

    # 4. Wave 80 Bridge Boundary Investigation: relax fixed-singleton premise.
    relaxation_results = []
    for q in (13, 17, 19):
        q2 = q * q
        m_lifted = (-1 + q) % q2
        A = list(range(-5, 6))
        B = list(range(-5, 6))
        d_all_size = len({(a + m_lifted * b) % q2 for a, b in product(A, B)})
        need(d_all_size == 121, f"expected |A+m'B|=121 for q={q}, got {d_all_size}")

        for k in range(1, 5):
            if max(11, 19 - 2 * k, 2 * k + 1) >= q:
                continue
            nvars, C, D, rows, rhs, meta = build_strict_system(q, k, t=1)
            ok0, rk0 = rref_consistent_mod_q(rows, rhs, q, nvars)
            need(not ok0, f"base strict system unexpectedly SAT for q={q}, k={k}")

            # Dropping any 1 slot from C union D.
            slots = [("C", z) for z in C] + [("D", w) for w in D]
            drop1_sat = []
            for s in slots:
                ok1, _ = rref_consistent_mod_q(
                    [r for r, m in zip(rows, meta) if (m[2], m[3]) != s],
                    [b for b, m in zip(rhs, meta) if (m[2], m[3]) != s],
                    q,
                    nvars,
                )
                if ok1:
                    drop1_sat.append(list(s))
            need(drop1_sat == [], f"unexpected drop-1 SAT for q={q}, k={k}: {drop1_sat}")

            # Dropping any 2 slots from C union D.
            drop2_sat = []
            for s1, s2 in combinations(slots, 2):
                drop = {s1, s2}
                ok2, _ = rref_consistent_mod_q(
                    [r for r, m in zip(rows, meta) if (m[2], m[3]) not in drop],
                    [b for b, m in zip(rhs, meta) if (m[2], m[3]) not in drop],
                    q,
                    nvars,
                )
                if ok2:
                    drop2_sat.append([list(s1), list(s2)])
                    break
            need(drop2_sat == [], f"unexpected drop-2 SAT for q={q}, k={k}: {drop2_sat}")

            # Single new residue added to C across all t in 1..q-1 (exact carries).
            C_mod_set = {x % q for x in C}
            lookup_c = {x % q: x for x in C}
            lookup_d = {x % q: x for x in D}
            idx_new = {}
            cur_new = 0
            for j, S in enumerate((A, B, C, D)):
                for x in S:
                    idx_new[(j, x)] = cur_new
                    cur_new += 1
            idx_new[(2, "NEW")] = cur_new
            nvars_new = cur_new + 1

            new_1_c_hits = []
            for z_new in range(q):
                if z_new in C_mod_set:
                    continue
                sat_t = []
                for t in range(1, q):
                    r_n = []
                    rhs_n = []
                    for a, b in product(A, B):
                        c = lookup_c.get((a + b) % q)
                        d = lookup_d.get((a - b) % q)
                        if c is not None and d is None:
                            carry_c = ((a + b) - c) // q
                            row = [0] * nvars_new
                            row[idx_new[(0, a)]] = 1
                            row[idx_new[(1, b)]] = 1
                            row[idx_new[(2, c)]] = -1
                            r_n.append(row)
                            rhs_n.append((-carry_c) % q)
                        elif d is not None and c is None:
                            if (a + b) % q == z_new:
                                carry_new = ((a + b) - z_new) // q
                                row = [0] * nvars_new
                                row[idx_new[(0, a)]] = 1
                                row[idx_new[(1, b)]] = 1
                                row[idx_new[(2, "NEW")]] = -1
                                r_n.append(row)
                                rhs_n.append((-carry_new) % q)
                            else:
                                carry_d = ((a - b) - d) // q
                                row = [0] * nvars_new
                                row[idx_new[(0, a)]] = 1
                                row[idx_new[(1, b)]] = -1
                                row[idx_new[(3, d)]] = -1
                                r_n.append(row)
                                rhs_n.append((-carry_d - t * b) % q)
                    ok_n, _ = rref_consistent_mod_q(r_n, rhs_n, q, nvars_new)
                    if ok_n:
                        sat_t.append(t)
                if sat_t:
                    new_1_c_hits.append({"z_new": z_new, "sat_t_count": len(sat_t)})

            # Canonical A=B=[-5,5] extra-element counts for m' = -1 + q.
            C_q2 = {x % q2 for x in C}
            D_q2 = {x % q2 for x in D}
            fixed_d_extra_c = len({(a + b) % q2 for a, b in product(A, B) if (a + m_lifted * b) % q2 not in D_q2} - C_q2)
            fixed_c_extra_d = len({(a + m_lifted * b) % q2 for a, b in product(A, B) if (a + b) % q2 not in C_q2} - D_q2)
            need(fixed_d_extra_c == 2 * k + 2, f"unexpected fixedD_extraC {fixed_d_extra_c}")
            need(fixed_c_extra_d == (k + 1) * (k + 2), f"unexpected fixedC_extraD {fixed_c_extra_d}")

            # Pure-C replacement witness of total size 21 = |C| + |D| + 1.
            C_pure = {x % q2 for x in range(-10, 11)}
            need(len(C_pure) == 21, "pure-C replacement size must be 21")
            cov_pure = sum(1 for a, b in product(A, B) if (a + b) % q2 in C_pure)
            need(cov_pure == 121, f"pure-C replacement failed coverage for q={q}, k={k}")

            relaxation_results.append({
                "q": q,
                "k": k,
                "strict_rows": len(rows),
                "base_rank": rk0,
                "drop1_sat_count": 0,
                "drop2_sat_count": 0,
                "new_1_c_strict_sat": new_1_c_hits,
                "canonical_fixed_d_extra_c": fixed_d_extra_c,
                "canonical_fixed_c_extra_d": fixed_c_extra_d,
                "canonical_a_plus_mprime_b_size": d_all_size,
                "pure_c_replacement_total_size": 21,
                "pure_c_extra_over_c_plus_d": 1,
            })

    # 5. Multi-prime CRT slope witness under pure-C replacement (mod 13^2 * 17^2).
    crt_mod = 13 * 13 * 17 * 17
    m_crt = -1 + 13 * 17  # m_crt == -1 mod 13 and mod 17, but != -1 mod 13^2 and mod 17^2
    need(m_crt % 13 == 12 and m_crt % 17 == 16, "CRT mod q check failed")
    need(m_crt % (13 * 13) != (13 * 13 - 1) and m_crt % (17 * 17) != (17 * 17 - 1), "CRT lift check failed")
    A = list(range(-5, 6))
    B = list(range(-5, 6))
    C_crt = {x % crt_mod for x in range(-10, 11)}
    crt_cov = sum(1 for a, b in product(A, B) if (a + b) % crt_mod in C_crt)
    need(crt_cov == 121, "CRT pure-C witness failed")

    # 6. Check B1-B5 all remain OPEN.
    all_b_open = len(B1_B5_LEDGER) == 5 and all(item["status"] == "OPEN" for item in B1_B5_LEDGER)
    need(all_b_open, "B1-B5 must all remain OPEN")

    # 7. Self AST 0/0/0 check.
    ast_stats = ast_audit(pathlib.Path(__file__))
    ast_ok = ast_stats["floats"] == 0 and ast_stats["asserts"] == 0 and ast_stats["divs"] == 0
    need(ast_ok, f"AST 0/0/0 check failed: {ast_stats}")

    out = {
        "track": "T04",
        "status": "PASS",
        "skipped": [],
        "errors": [],
        "ap_base_cases_verified": len(base_cases),
        "b1_b5_all_open": all_b_open,
        "checks": {
            "ast_0_0_0": ast_ok,
            "all_proper_prime_ap_rigidity_verified": True,
            "non_singleton_relaxation_audited": True,
            "b1_b5_status_open": all_b_open,
            "large_q_threshold_41_verified": True,
            "small_prime_certificates_verified": True,
            "crt_pure_c_witness_verified": True,
        },
        "repo_dir": str(repo_dir),
        "ast": ast_stats,
        "large_q_threshold": max_abs_5v_minus_4u,
        "small_prime_certificates": verified_certs,
        "relaxation_boundary": relaxation_results,
        "crt_witness": {
            "modulus": crt_mod,
            "slope": m_crt,
            "c_size": 21,
            "d_size": 0,
            "covered_pairs": crt_cov,
        },
        "b1_b5_ledger": B1_B5_LEDGER,
    }
    sys.stdout.write(json.dumps(out, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
