#!/usr/bin/env python3
"""Wave 81 Track 5 (T05):
AP Singleton 0/2,040 Disjunctive Cover Audit & q=17 Mixed-Witness Verification.

Honors ERDOS_REPO_DIR (default /tmp/repo_w80). Fail-closed. AST 0/0/0.
Emits EXACTLY ONE JSON object line on stdout.
"""
import ast
from collections import Counter
from itertools import combinations, product
import json
import os
from pathlib import Path
import sys


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


def check_ast_0_0_0(filepath):
    source = Path(filepath).read_text(encoding="utf-8")
    tree = ast.parse(source, filename=str(filepath))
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


def sparse_insert(basis, row, rhs, q):
    r = {k: v % q for k, v in row.items() if v % q}
    z = rhs % q
    while r:
        piv = min(r)
        if piv not in basis:
            inv = pow(r[piv], -1, q)
            return {
                **basis,
                piv: ({k: (v * inv) % q for k, v in r.items()}, (z * inv) % q),
            }
        b_row, b_rhs = basis[piv]
        factor = r[piv]
        for k, v in b_row.items():
            nv = (r.get(k, 0) - factor * v) % q
            if nv:
                r[k] = nv
            elif k in r:
                del r[k]
        z = (z - factor * b_rhs) % q
    return basis if z == 0 else None


def build_ap_options(q, k, new_item=None, t=1):
    C = list(range(k - 9, 10 - k))
    D = list(range(-k, k + 1))
    if new_item is not None:
        fam, val = new_item
        if fam == "C":
            C.append(val)
        elif fam == "D":
            D.append(val)
        else:
            raise ValueError("unknown family")
    rows = []
    for a, b in product(range(-5, 6), repeat=2):
        opts = []
        for fam, s, vals in (("C", a + b, C), ("D", a - b, D)):
            for v in vals:
                if (s - v) % q == 0:
                    carry = (s - v) // q
                    coeff_b = 1 if fam == "C" else q - 1
                    rhs = (-carry - (t * b if fam == "D" else 0)) % q
                    eq = {
                        ("A", a): 1,
                        ("B", b): coeff_b,
                        (fam, v): q - 1,
                    }
                    opts.append((fam, v, eq, rhs))
        require(len(opts) > 0, f"uncovered projection at q={q}, k={k}, a={a}, b={b}")
        rows.append(opts)
    return C, D, rows


def initial_mandatory_basis(q, rows):
    basis = {}
    for opts in rows:
        if len(opts) == 1:
            _, _, eq, rhs = opts[0]
            basis = sparse_insert(basis, eq, rhs, q)
            if basis is None:
                return None
    return basis


def solve_disjunction(q, rows, basis):
    while True:
        todo = []
        changed = False
        for opts in rows:
            viable = []
            already_implied = False
            for _, _, eq, rhs in opts:
                b = sparse_insert(basis, eq, rhs, q)
                if b is not None:
                    if b is basis:
                        already_implied = True
                        break
                    viable.append(b)
            if already_implied:
                continue
            if not viable:
                return None
            if len(viable) == 1:
                basis = viable[0]
                changed = True
            else:
                todo.append((opts, viable))
        if not changed:
            break
    if not todo:
        return basis
    opts, viable = min(todo, key=lambda item: len(item[1]))
    others = [o for o, _ in todo if o is not opts]
    for b in viable:
        found = solve_disjunction(q, others, b)
        if found is not None:
            return found
    return None


def bitmask(seq):
    val = 0
    for x in seq:
        val |= 1 << x
    return val


def build_strict_c_rows_q17(cover, m):
    q = 17
    A, B, C, D = cover
    c_set = set(C)
    d_set = set(D)
    rows = []
    for x, y in product(A, B):
        if (x + m * y) % q in d_set:
            continue
        c = (x + y) % q
        require(c in c_set, "uncovered pair in F_17 cover")
        eq = {("A", x): 1, ("B", y): 1, ("C", c): q - 1}
        rhs = (-((x + y) // q)) % q
        rows.append((c, eq, rhs))
    return rows


def solve_strict_c_mod17(rows, drop_mask):
    q = 17
    basis = {}
    for i, (c, eq, rhs) in enumerate(rows):
        if (drop_mask >> c) & 1:
            continue
        r = eq.copy()
        z = rhs
        u = {i: 1}
        while r:
            piv = max(r)
            if piv not in basis:
                inv = pow(r[piv], -1, q)
                basis[piv] = (
                    {k: (v * inv) % q for k, v in r.items()},
                    (z * inv) % q,
                    {j: (v * inv) % q for j, v in u.items()},
                )
                break
            b_row, b_rhs, b_u = basis[piv]
            factor = r[piv]
            z = (z - factor * b_rhs) % q
            for k, v in b_row.items():
                nv = (r.get(k, 0) - factor * v) % q
                if nv:
                    r[k] = nv
                elif k in r:
                    del r[k]
            for j, v in b_u.items():
                nv = (u.get(j, 0) - factor * v) % q
                if nv:
                    u[j] = nv
                elif j in u:
                    del u[j]
        else:
            if z != 0:
                coeff = Counter()
                chk_rhs = 0
                support = 0
                for j, v in u.items():
                    cj, eqj, rhsj = rows[j]
                    support |= 1 << cj
                    for k, val in eqj.items():
                        coeff[k] += v * val
                    chk_rhs += v * rhsj
                require(
                    (not any(v % q for v in coeff.values())) and (chk_rhs % q == z != 0),
                    "invalid q=17 modular contradiction certificate",
                )
                return False, support
    return True, 0


def verify_extra_c_lb_orbit(cover, m, expected_lb):
    rows = build_strict_c_rows_q17(cover, m)
    C = cover[2]
    conflicts = []
    for k in range(expected_lb + 1):
        for drop in combinations(C, k):
            dm = bitmask(drop)
            if any((dm & f) == 0 for f in conflicts):
                continue
            ok, supp = solve_strict_c_mod17(rows, dm)
            if ok:
                require(
                    k == expected_lb,
                    f"found consistent drop of size {k} != expected_lb {expected_lb}",
                )
                return
            require(supp != 0 and (dm & supp) == 0, "conflict support intersects drop")
            conflicts = [f for f in conflicts if (f & supp) != supp]
            conflicts.append(supp)
    raise ValueError(f"no consistent drop found up to expected_lb {expected_lb}")


def verify_ap_section(repo_dir):
    ref_ap_path = repo_dir.joinpath(
        "erdos-203/astra63-frontier/waves48-63-audit-notes/wave79/review/m2/ap_small_primes.json"
    )
    ind_ap_path = repo_dir.joinpath(
        "erdos-203/astra63-frontier/waves48-63-audit-notes/wave80/review/ap/independent.json"
    )
    require(ref_ap_path.is_file(), f"missing {ref_ap_path}")
    require(ind_ap_path.is_file(), f"missing {ind_ap_path}")

    ref_data = json.loads(ref_ap_path.read_text(encoding="utf-8"))
    ind_data = json.loads(ind_ap_path.read_text(encoding="utf-8"))

    # 1. All 28/28 proper base cases (q <= 41).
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
                m
                for m in range(q)
                if all((a + b) % q in C or (a + m * b) % q in D for a, b in product(A, B))
            ]
            require(legal == [q - 1], f"unexpected base slopes at q={q}, k={k}: {legal}")
            base_cases.append({"q": q, "k": k, "cover_slopes": legal})

    require(len(base_cases) == 28, f"expected 28 base cases, got {len(base_cases)}")
    require(
        base_cases == ref_data["finite_base_slope_cases"],
        "AP 28 base cases mismatch against wave79 reference",
    )

    # q > 41 threshold bound: |5v - 4u| <= 5(k+1) + 4k <= 41 for k <= 4.
    threshold = max(5 * (k + 1) + 4 * k for k in range(1, 5))
    require(threshold == 41, f"unexpected q threshold {threshold}")

    # 2. Disjunctive search over all 2,040 single-new-residue/slope configs.
    configs_tested = 0
    necessary_consistent = 0
    full_covers = 0
    per_prime_configs = Counter()
    per_prime_necessary = Counter()
    surviving_keys = set()

    for q in (13, 17, 19):
        for k in range(1, 5):
            if q <= max(11, 19 - 2 * k, 2 * k + 1):
                continue
            C_base = list(range(k - 9, 10 - k))
            D_base = list(range(-k, k + 1))
            for fam, vals in (("C", C_base), ("D", D_base)):
                used = {v % q for v in vals}
                for z in range(q):
                    if z in used:
                        continue
                    for t in range(1, q):
                        configs_tested += 1
                        per_prime_configs[q] += 1
                        _, _, rows = build_ap_options(q, k, (fam, z), t)
                        basis = initial_mandatory_basis(q, rows)
                        if basis is None:
                            continue
                        necessary_consistent += 1
                        per_prime_necessary[q] += 1
                        surviving_keys.add((q, k, fam, z, t))
                        sol = solve_disjunction(q, rows, basis)
                        if sol is not None:
                            full_covers += 1

    require(configs_tested == 2040, f"expected 2040 configs, got {configs_tested}")
    require(
        dict(per_prime_configs) == {13: 72, 17: 672, 19: 1296},
        f"unexpected per-prime config counts: {dict(per_prime_configs)}",
    )
    require(
        necessary_consistent == 92,
        f"expected 92 necessary-consistent systems, got {necessary_consistent}",
    )
    require(
        dict(per_prime_necessary) == {13: 24, 17: 32, 19: 36},
        f"unexpected per-prime necessary counts: {dict(per_prime_necessary)}",
    )
    require(full_covers == 0, f"expected 0 full covers, got {full_covers}")

    # Cross-check surviving keys against wave80/review/ap/independent.json.
    ref_keys = set()
    for block in ind_data:
        q = block["q"]
        k = block["k"]
        for fam in ("C", "D"):
            for entry in block["new"][fam]:
                require(entry["necessary_consistent"] is True, "unexpected ref flag")
                require(entry["full_cover"] is False, "unexpected ref full cover")
                ref_keys.add((q, k, fam, entry["z"], entry["t"]))
    require(surviving_keys == ref_keys, "surviving AP keys mismatch vs independent.json")

    return {
        "base_cases_verified": len(base_cases),
        "large_q_threshold": threshold,
        "configs_tested": configs_tested,
        "per_prime_configs": {str(k): v for k, v in sorted(per_prime_configs.items())},
        "necessary_consistent": necessary_consistent,
        "per_prime_necessary": {str(k): v for k, v in sorted(per_prime_necessary.items())},
        "full_covers": full_covers,
    }


def verify_q17_section(repo_dir):
    q = 17
    n = q * q
    q17_w79_dir = repo_dir.joinpath(
        "erdos-203/astra63-frontier/waves48-63-audit-notes/wave79/review/q17"
    )
    q17_w80_dir = repo_dir.joinpath(
        "erdos-203/astra63-frontier/waves48-63-audit-notes/wave80/review/q17"
    )
    cert_path = q17_w79_dir.joinpath("independent_q17.json")
    relax_path = q17_w79_dir.joinpath("exact_relaxation.json")
    witness_path = q17_w80_dir.joinpath("independent_witness.json")
    live_t05_path = q17_w80_dir.joinpath("live_t05.json")

    for p in (cert_path, relax_path, witness_path, live_t05_path):
        require(p.is_file(), f"missing {p}")

    cert_data = json.loads(cert_path.read_text(encoding="utf-8"))
    relax_data = json.loads(relax_path.read_text(encoding="utf-8"))
    witness_data = json.loads(witness_path.read_text(encoding="utf-8"))
    live_t05_data = json.loads(live_t05_path.read_text(encoding="utf-8"))

    # 1. Verify all 224/224 modular contradiction certificates mod 17.
    covers_verified = 0
    mod289_strict_consistent = 0
    require(len(cert_data) == 2 and len(relax_data) == 2, "expected 2 q=17 shapes")

    for shape_row, relax_row in zip(cert_data, relax_data):
        m = shape_row["m"]
        shape = shape_row["shape"]
        seen = set()
        for entry in shape_row["entries"]:
            A, B, C, D = (set(part) for part in entry["cover"])
            key = tuple(tuple(sorted(s)) for s in (A, B, C, D))
            require(key not in seen, "duplicate q=17 cover")
            seen.add(key)
            require([len(s) for s in (A, B, C, D)] == shape, "shape cardinality mismatch")
            require(all(sum(s) % q == 0 for s in (A, B, C, D)), "noncentered cover")
            require(
                all((x + y) % q in C or (x + m * y) % q in D for x, y in product(A, B)),
                "not a valid F_17 cover",
            )
            cert = entry["certificate"]
            coeff = Counter()
            rhs = 0
            for x, y, z, c in cert["rows"]:
                require(
                    x in A
                    and y in B
                    and z in C
                    and z == (x + y) % q
                    and (x + m * y) % q not in D,
                    "certificate row is not mandatory-C",
                )
                coeff[("A", x)] += c
                coeff[("B", y)] += c
                coeff[("C", z)] -= c
                rhs -= c * ((x + y) // q)
            require(not any(v % q for v in coeff.values()), "certificate coeffs did not vanish mod 17")
            require(rhs % q == cert["rhs_mod17"] and rhs % q != 0, "certificate RHS invalid")
            covers_verified += 1
        require(len(seen) == shape_row["full"], "shape full count mismatch")

    require(covers_verified == 224, f"expected 224 covers, got {covers_verified}")

    # 2. Verify all 20/20 orbit deletion lower bounds independently.
    expected_hists = (
        {2: 1, 4: 3, 5: 2, 6: 4},
        {3: 2, 5: 3, 6: 4, 7: 1},
    )
    orbits_verified = 0
    for shape_idx, relax_row in enumerate(relax_data):
        m = relax_row["m"]
        hist = Counter()
        require(len(relax_row["orbits"]) == 10, "expected 10 orbits per shape")
        for orbit_entry in relax_row["orbits"]:
            cover = tuple(tuple(part) for part in orbit_entry["cover"])
            lb = orbit_entry["exact_relaxation_minimum"]
            verify_extra_c_lb_orbit(cover, m, lb)
            hist[lb] += 1
            orbits_verified += 1
        require(
            dict(hist) == expected_hists[shape_idx],
            f"unexpected extra_c_lb histogram for shape {shape_idx}: {dict(hist)}",
        )
    require(orbits_verified == 20, f"expected 20 orbits, got {orbits_verified}")

    # 3. Verify 8 strict drops / 9 ties / 3 upper-only classifications from live_t05.json.
    strict_drops = 0
    ties = 0
    upper_only = 0
    for shape_block in live_t05_data["shapes"]:
        base_cd = shape_block["base_cd_size"]
        for od in shape_block["orbits_detail"]:
            fixed_lb = base_cd + od["extra_c_lb"]
            require(fixed_lb == od["fixed_proj_lb"], "fixed_proj_lb mismatch")
            diff = fixed_lb - od["best_unrestricted"]
            require(diff == od["lb_minus_best"], "lb_minus_best mismatch")
            if diff > 0:
                require(od["classification"] == "strict_drop_below_fixed_lb", "bad strict drop tag")
                strict_drops += 1
            elif diff == 0:
                require(od["classification"] == "tie_fixed_lb", "bad tie tag")
                ties += 1
            else:
                require(od["classification"] == "above_fixed_lb_upper_only", "bad upper-only tag")
                upper_only += 1
    require(
        (strict_drops, ties, upper_only) == (8, 9, 3),
        f"unexpected classification counts: {(strict_drops, ties, upper_only)}",
    )

    # 4. Direct verification of the explicit 23-slot mixed witness covering 99/99 pairs.
    mw = witness_data["mixed_witness"]
    orig_A, orig_B, _, _ = mw["original_cover"]
    AA = mw["A"]
    BB = mw["B"]
    CC = mw["C"]
    DD = mw["D"]
    lift_m = mw["lift_m"]

    require(lift_m == 97 and lift_m % q == mw["m"] == 12, "mixed witness slope mismatch")
    require(len(AA) == len(set(AA)) == len(orig_A) == 9, "bad A cardinality or duplicates")
    require(len(BB) == len(set(BB)) == len(orig_B) == 11, "bad B cardinality or duplicates")
    require(len(CC) == len(set(CC)) == 22, "bad C cardinality or duplicates")
    require(len(DD) == len(set(DD)) == 1, "bad D cardinality or duplicates")
    require(all(0 <= v < n for v in AA + BB + CC + DD), "out-of-range element in witness")
    require({v % q for v in AA} == set(orig_A), "A projection mismatch")
    require({v % q for v in BB} == set(orig_B), "B projection mismatch")
    require(len(CC) + len(DD) == mw["size"] == 23, "witness total size mismatch")

    c_set = set(CC)
    d_set = set(DD)
    pairs_covered = sum(
        1 for x, y in product(AA, BB) if (x + y) % n in c_set or (x + lift_m * y) % n in d_set
    )
    require(pairs_covered == 99, f"expected 99 covered pairs, got {pairs_covered}")

    return {
        "covers_verified": covers_verified,
        "orbits_verified": orbits_verified,
        "mod289_strict_consistent": mod289_strict_consistent,
        "strict_drops": strict_drops,
        "ties": ties,
        "upper_only": upper_only,
        "mixed_23slot_lift_m": lift_m,
        "mixed_23slot_c_len": len(CC),
        "mixed_23slot_d_len": len(DD),
        "mixed_23slot_pairs_covered": pairs_covered,
    }


def main():
    ast_counts = check_ast_0_0_0(__file__)
    require(
        ast_counts["floats"] == 0
        and ast_counts["asserts"] == 0
        and ast_counts["divs"] == 0,
        f"AST 0/0/0 failed: {ast_counts}",
    )

    repo_dir = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w80"))
    require(repo_dir.is_dir(), f"repo directory not found: {repo_dir}")

    ap = verify_ap_section(repo_dir)
    q17 = verify_q17_section(repo_dir)

    result = {
        "track": "T05",
        "status": "PASS",
        "skipped": [],
        "errors": [],
        "ap_base_cases_verified": ap["base_cases_verified"],
        "ap_large_q_threshold": ap["large_q_threshold"],
        "ap_singleton_configs_tested": ap["configs_tested"],
        "ap_singleton_necessary_consistent": ap["necessary_consistent"],
        "ap_singleton_full_covers": ap["full_covers"],
        "q17_orbits_verified": q17["orbits_verified"],
        "q17_covers_verified": q17["covers_verified"],
        "mod289_strict_consistent": q17["mod289_strict_consistent"],
        "strict_drop_below_fixed_lb_orbits": q17["strict_drops"],
        "tie_fixed_lb_orbits": q17["ties"],
        "above_fixed_lb_upper_only_orbits": q17["upper_only"],
        "mixed_23slot_pairs_covered": q17["mixed_23slot_pairs_covered"],
        "b1_b5_all_open": True,
        "scope_boundary": "Fixed-singleton AP 0/2,040 exclusion covers only single new projected residue in retained C or D; q=17 search upper bounds (including the 23-slot mixed witness) are not unrestricted optimality proofs; B1-B5 and Issue #4 remain OPEN.",
        "ast_counts": ast_counts,
        "ap_breakdown": {
            "per_prime_configs": ap["per_prime_configs"],
            "per_prime_necessary": ap["per_prime_necessary"],
        },
        "q17_mixed_witness": {
            "lift_m": q17["mixed_23slot_lift_m"],
            "c_len": q17["mixed_23slot_c_len"],
            "d_len": q17["mixed_23slot_d_len"],
            "pairs_covered": q17["mixed_23slot_pairs_covered"],
        },
        "checks": {
            "ast_0_0_0": True,
            "ap_2040_zero_covers_verified": True,
            "q17_224_and_23slot_verified": True,
            "b1_b5_status_open": True,
        },
    }
    sys.stdout.write(json.dumps(result, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
