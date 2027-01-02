#!/usr/bin/env python3
"""Wave 82 Track T05:
AP Single-New-Residue 2,040 Audit, q=17 224-Cover / 20-Orbit Audit,
AP Two-New-Residue 15,564 Extension, and Analytic 22-Output Cover Family.

Pure Python 3 stdlib only. CLI: --repo <path> --out <path>.
AST 0/0/0 (0 float literals, 0 ast.Assert, 0 ast.Div). 0 CRLF, 0 bare CR.
"""
import argparse
import ast
from collections import Counter
from itertools import combinations, product
import json
import math
from pathlib import Path
import sys
import time


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


def check_ast_and_line_endings(filepath):
    raw = Path(filepath).read_bytes()
    crlf_count = raw.count(b"\r\n")
    bare_cr_count = raw.count(b"\r") - crlf_count
    source = raw.decode("utf-8")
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
    return {
        "floats": floats,
        "asserts": asserts,
        "divs": divs,
        "crlf": crlf_count,
        "bare_cr": bare_cr_count,
    }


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


def build_ap_options(q, k, new_items=(), t=1):
    C = list(range(k - 9, 10 - k))
    D = list(range(-k, k + 1))
    for fam, val in new_items:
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


def extract_and_verify_ap_solution(q, C, D, basis, t):
    vals = {}
    for piv, (b_row, b_rhs) in sorted(basis.items(), reverse=True):
        acc = b_rhs
        for var, coeff in b_row.items():
            if var != piv:
                acc = (acc - coeff * vals.get(var, 0)) % q
        vals[piv] = acc
    mod = q * q
    AA = [(a + q * vals.get(("A", a), 0)) % mod for a in range(-5, 6)]
    BB = [(b + q * vals.get(("B", b), 0)) % mod for b in range(-5, 6)]
    CC = [(c + q * vals.get(("C", c), 0)) % mod for c in C]
    DD = [(d + q * vals.get(("D", d), 0)) % mod for d in D]
    m = t * q - 1
    require(len(set(AA)) == len(AA) == 11, "invalid A lift cardinality")
    require(len(set(BB)) == len(BB) == 11, "invalid B lift cardinality")
    require(len(set(CC)) == len(CC) == len(C), "invalid C lift cardinality")
    require(len(set(DD)) == len(DD) == len(D), "invalid D lift cardinality")
    c_set = set(CC)
    d_set = set(DD)
    covered = sum(
        1 for a, b in product(AA, BB) if (a + b) % mod in c_set or (a + m * b) % mod in d_set
    )
    require(covered == 121, f"expected 121 covered pairs, got {covered}")
    return {"A": AA, "B": BB, "C": CC, "D": DD, "m": m, "covered": covered}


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


def cover_orbit_key(cover, dilation=1):
    return tuple(tuple(sorted((x * dilation) % 17 for x in part)) for part in cover)


def verify_ap_single_residue_section(repo_dir):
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

    threshold = max(5 * (k + 1) + 4 * k for k in range(1, 5))
    require(threshold == 41, f"unexpected q threshold {threshold}")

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
                        _, _, rows = build_ap_options(q, k, ((fam, z),), t)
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
    w81_q17_ind_path = repo_dir.joinpath(
        "erdos-203/astra63-frontier/waves48-63-audit-notes/wave81/review/ap/q17_independent.json"
    )

    for p in (cert_path, relax_path, witness_path, live_t05_path, w81_q17_ind_path):
        require(p.is_file(), f"missing {p}")

    cert_data = json.loads(cert_path.read_text(encoding="utf-8"))
    relax_data = json.loads(relax_path.read_text(encoding="utf-8"))
    witness_data = json.loads(witness_path.read_text(encoding="utf-8"))
    live_t05_data = json.loads(live_t05_path.read_text(encoding="utf-8"))
    w81_q17_ind_data = json.loads(w81_q17_ind_path.read_text(encoding="utf-8"))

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

    # 2. Verify exact partition of 224 covers into 20 disjoint dilation orbits
    #    and verify all 20 historical pure-C witnesses directly mod 289.
    orbit_partition_summary = []
    pure_c_witnesses_verified = 0
    for shape_row, relax_row, live_shape, ref_ind in zip(
        cert_data, relax_data, live_t05_data["shapes"], w81_q17_ind_data
    ):
        require(
            shape_row["shape"] == relax_row["shape"] == live_shape["shape"] == ref_ind["shape"]
            and shape_row["m"] == relax_row["m"] == live_shape["m"] == ref_ind["m"],
            "q=17 shape/slope metadata mismatch",
        )
        original = {cover_orbit_key(x["cover"]) for x in shape_row["entries"]}
        seen_orbits = set()
        sizes = []
        for rv, pv, sv in zip(
            relax_row["orbits"],
            shape_row["replacement_witnesses"],
            live_shape["orbits_detail"],
        ):
            ck = cover_orbit_key(rv["cover"])
            require(ck == cover_orbit_key(pv["cover"]), "orbit representative mismatch")
            orbit = {cover_orbit_key(ck, d) for d in range(1, q)}
            require(orbit <= original and not (orbit & seen_orbits), "invalid orbit partition")
            seen_orbits |= orbit
            sizes.append(len(orbit))
            u = pv["pure_c_witness"]
            aa = u["A"]
            bb = u["B"]
            cc = u["C"]
            dd = u["D"]
            require(
                all(len(z) == len(set(z)) and all(0 <= v < n for v in z) for z in (aa, bb, cc, dd)),
                "invalid pure-C witness lift",
            )
            require(
                {x % q for x in aa} == set(ck[0]) and {x % q for x in bb} == set(ck[1]),
                "pure-C witness projection mismatch",
            )
            c_set = set(cc)
            require(
                all((x + y) % n in c_set for x, y in product(aa, bb)),
                "pure-C witness fails mod-289 coverage",
            )
            require(
                (not dd) and u["size"] == len(cc) and u["size"] >= sv["best_unrestricted"],
                "pure-C witness size mismatch",
            )
            pure_c_witnesses_verified += 1
        require(seen_orbits == original, "orbit partition incomplete")
        require(sizes == ref_ind["orbit_sizes"], "orbit sizes mismatch vs w81 reference")
        require(len(original) == ref_ind["all_cover_rows"], "all_cover_rows mismatch")
        orbit_partition_summary.append(
            {
                "shape": shape_row["shape"],
                "m": shape_row["m"],
                "all_cover_rows": len(original),
                "orbit_sizes": sizes,
                "pure_c_witnesses_verified": len(sizes),
            }
        )
    require(pure_c_witnesses_verified == 20, f"expected 20 pure-C witnesses, got {pure_c_witnesses_verified}")

    # 3. Verify all 20/20 orbit deletion lower bounds independently.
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

    # 4. Verify 8 strict drops / 9 ties / 3 upper-only classifications from live_t05.json.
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
    require(strict_drops + ties + upper_only == orbits_verified == 20, "classification sum mismatch")
    require(ties > 0, "tie_fixed_lb_orbits must be strictly positive")

    # 5. Direct verification of the explicit 23-slot mixed witness covering 99/99 pairs.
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
        "pure_c_witnesses_verified": pure_c_witnesses_verified,
        "orbit_partitions": orbit_partition_summary,
        "mod289_strict_consistent": mod289_strict_consistent,
        "strict_drops": strict_drops,
        "ties": ties,
        "upper_only": upper_only,
        "mixed_23slot_lift_m": lift_m,
        "mixed_23slot_c_len": len(CC),
        "mixed_23slot_d_len": len(DD),
        "mixed_23slot_pairs_covered": pairs_covered,
    }


def verify_ap_two_residue_extension(repo_dir):
    ref_jsonl_path = repo_dir.joinpath(
        "erdos-203/astra63-frontier/waves48-63-audit-notes/wave81/review/ap/two_residue_extension.jsonl"
    )
    require(ref_jsonl_path.is_file(), f"missing {ref_jsonl_path}")
    ref_rows = [
        json.loads(line)
        for line in ref_jsonl_path.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    ref_by_qk = {(row["q"], row["k"]): row for row in ref_rows}

    expected_table = [
        (13, 4, 180, 108, 0),
        (17, 2, 1456, 400, 0),
        (17, 3, 1456, 0, 0),
        (17, 4, 1456, 0, 0),
        (19, 1, 2754, 594, 18),
        (19, 2, 2754, 0, 0),
        (19, 3, 2754, 0, 0),
        (19, 4, 2754, 0, 0),
    ]
    expected_by_qk = {
        (q, k): (cfg, nec, cov) for q, k, cfg, nec, cov in expected_table
    }

    total_configs = 0
    total_necessary = 0
    total_covers = 0
    rows_out = []
    sat_cases_verified = 0
    sat_pairs_seen = set()

    for q in (13, 17, 19):
        for k in range(1, 5):
            if q <= max(11, 19 - 2 * k, 2 * k + 1):
                continue
            new_items = [
                (fam, z)
                for fam, vs in (("C", list(range(k - 9, 10 - k))), ("D", list(range(-k, k + 1))))
                for z in range(q)
                if z not in {v % q for v in vs}
            ]
            require(len(new_items) == 2 * q - 20, "unexpected count of absent residues")
            expected_cfg = math.comb(2 * q - 20, 2) * (q - 1)
            n_cfg = 0
            n_nec = 0
            n_cov = 0
            examples = []
            for pair in combinations(new_items, 2):
                for t in range(1, q):
                    n_cfg += 1
                    C, D, rows = build_ap_options(q, k, pair, t)
                    basis = initial_mandatory_basis(q, rows)
                    if basis is None:
                        continue
                    n_nec += 1
                    sol = solve_disjunction(q, rows, basis)
                    if sol is not None:
                        n_cov += 1
                        w = extract_and_verify_ap_solution(q, C, D, sol, t)
                        sat_cases_verified += 1
                        sat_pairs_seen.add((q, k, tuple(pair)))
                        if len(examples) < 2:
                            examples.append({"pair": [list(pair[0]), list(pair[1])], "t": t, "witness": w})
            require(n_cfg == expected_cfg, f"config count mismatch at q={q}, k={k}")
            exp_cfg, exp_nec, exp_cov = expected_by_qk[(q, k)]
            require(
                (n_cfg, n_nec, n_cov) == (exp_cfg, exp_nec, exp_cov),
                f"mismatch at q={q}, k={k}: got {(n_cfg, n_nec, n_cov)}",
            )
            ref_row = ref_by_qk[(q, k)]
            require(
                (ref_row["configs"], ref_row["necessary"], ref_row["covers"])
                == (n_cfg, n_nec, n_cov),
                f"reference jsonl mismatch at q={q}, k={k}",
            )
            total_configs += n_cfg
            total_necessary += n_nec
            total_covers += n_cov
            rows_out.append(
                {
                    "q": q,
                    "k": k,
                    "configs": n_cfg,
                    "necessary_consistent": n_nec,
                    "full_covers": n_cov,
                    "examples_count": len(examples),
                }
            )

    require(total_configs == 15564, f"expected 15564 configs, got {total_configs}")
    require(total_necessary == 1102, f"expected 1102 necessary, got {total_necessary}")
    require(total_covers == 18, f"expected 18 full covers, got {total_covers}")
    require(sat_cases_verified == 18, f"expected 18 verified SAT cases, got {sat_cases_verified}")
    require(
        sat_pairs_seen == {(19, 1, (("C", 9), ("C", 10)))},
        f"unexpected SAT projection pairs: {sat_pairs_seen}",
    )

    return {
        "configs_tested": total_configs,
        "necessary_consistent": total_necessary,
        "full_covers": total_covers,
        "sat_cases_verified": sat_cases_verified,
        "sat_projection_pair": [["C", 9], ["C", 10]],
        "table": rows_out,
    }


def verify_analytic_22slot_cover_family():
    # Verify concrete primes q in {19, 23, 29, 31, 37} across r in {1, 2}
    # (which exhaustively includes prime powers 19^2, 23^2, 29^2, 31^2, 37^2
    # for every m === -1 mod q), plus sample r=3 boundary slopes for each prime.
    primes = (19, 23, 29, 31, 37)
    checks_run = 0
    prime_powers_checked = []

    for q in primes:
        for r in (1, 2):
            mod = q ** r
            slopes = list(range(q - 1, mod, q))
            for m in slopes:
                A = tuple(x % mod for x in range(-5, 6))
                B = tuple(x % mod for x in range(-5, 6))
                C = tuple(x % mod for x in range(-8, 11))
                uncovered = [
                    (a, b)
                    for a, b in product(range(-5, 6), repeat=2)
                    if (a + b) not in range(-8, 11)
                ]
                require(
                    uncovered == [(-5, -5), (-5, -4), (-4, -5)],
                    "unexpected uncovered integer sums",
                )
                D = tuple((a + m * b) % mod for a, b in uncovered)
                require(len(C) == 19 and len(set(C)) == 19, "bad C cardinality")
                require(len(D) == 3 and len(set(D)) == 3, "bad D cardinality")
                require(len({x % q for x in C}) == 19, "C projection collapsed")
                require({x % q for x in D} == {0, 1, q - 1}, "D projection mismatch")
                require(len(C) + len(D) == 22, "output slot count != 22")
                c_set = set(C)
                d_set = set(D)
                covered = sum(
                    1
                    for a, b in product(A, B)
                    if (a + b) % mod in c_set or (a + m * b) % mod in d_set
                )
                require(covered == 121, f"expected 121 covered pairs at q={q}, r={r}, m={m}")
                checks_run += 1
            if r == 2:
                prime_powers_checked.append(
                    {"q": q, "r": r, "mod": mod, "slopes_checked": len(slopes)}
                )

    # Also verify explicit r=3 boundary slopes for q in {19, 23, 29, 31, 37}.
    r3_checks = 0
    for q in primes:
        mod = q ** 3
        for m in (q - 1, 2 * q - 1, mod - q - 1, mod - 1):
            A = tuple(x % mod for x in range(-5, 6))
            B = tuple(x % mod for x in range(-5, 6))
            C = tuple(x % mod for x in range(-8, 11))
            D = tuple((a + m * b) % mod for a, b in ((-5, -5), (-5, -4), (-4, -5)))
            require(len({x % q for x in C}) == 19, "C projection collapsed at r=3")
            require({x % q for x in D} == {0, 1, q - 1}, "D projection mismatch at r=3")
            c_set = set(C)
            d_set = set(D)
            require(
                all((a + b) % mod in c_set or (a + m * b) % mod in d_set for a, b in product(A, B)),
                f"uncovered pair at q={q}, r=3, m={m}",
            )
            r3_checks += 1
            checks_run += 1

    # Explicitly confirm 19^2 and 23^2 were checked exhaustively.
    mods_checked = {entry["mod"] for entry in prime_powers_checked}
    require(361 in mods_checked and 529 in mods_checked, "missing 19^2 or 23^2")

    return {
        "primes_tested": list(primes),
        "prime_powers_exhaustive": prime_powers_checked,
        "r3_boundary_checks": r3_checks,
        "total_instances_verified": checks_run,
        "output_slots": 22,
        "c_slots": 19,
        "d_slots": 3,
        "pairs_covered_per_instance": 121,
    }


def main():
    t0_ns = time.monotonic_ns()
    parser = argparse.ArgumentParser(
        description="Wave 82 Track T05: AP two-residue extension and q=17 audit."
    )
    parser.add_argument("--repo", required=True, help="Path to repository checkout")
    parser.add_argument("--out", required=True, help="Path to output JSON file")
    args = parser.parse_args()

    ast_info = check_ast_and_line_endings(__file__)
    require(
        ast_info["floats"] == 0
        and ast_info["asserts"] == 0
        and ast_info["divs"] == 0
        and ast_info["crlf"] == 0
        and ast_info["bare_cr"] == 0,
        f"AST/line-ending check failed: {ast_info}",
    )

    repo_dir = Path(args.repo)
    require(repo_dir.is_dir(), f"repo directory not found: {repo_dir}")

    ap_single = verify_ap_single_residue_section(repo_dir)
    q17 = verify_q17_section(repo_dir)
    ap_two = verify_ap_two_residue_extension(repo_dir)
    family_22 = verify_analytic_22slot_cover_family()

    elapsed_ms = (time.monotonic_ns() - t0_ns) // 1000000

    checks = {
        "ast_0_0_0": True,
        "line_endings_lf_only": True,
        "ap_2040_zero_covers_verified": True,
        "q17_224_covers_and_20_orbits_verified": True,
        "q17_20_pure_c_witnesses_mod289_verified": True,
        "q17_tie_fixed_lb_positive_schema_closed": True,
        "q17_mixed_23slot_99pairs_verified": True,
        "ap_two_residue_15564_to_1102_to_18_verified": True,
        "analytic_22slot_family_verified": True,
        "b1_b5_status_open": True,
    }
    require(all(type(v) is bool and v is True for v in checks.values()), "checks must be strictly True")

    result = {
        "track": "W82_T05",
        "status": "PASS",
        "elapsed_ms": elapsed_ms,
        "skipped": [],
        "errors": [],
        "ast_counts": {
            "floats": ast_info["floats"],
            "asserts": ast_info["asserts"],
            "divs": ast_info["divs"],
        },
        "line_endings": {
            "crlf": ast_info["crlf"],
            "bare_cr": ast_info["bare_cr"],
        },
        # Top-level q=17 & AP single-residue fields (preserving exact positive tie_fixed_lb_orbits).
        "ap_base_cases_verified": ap_single["base_cases_verified"],
        "ap_large_q_threshold": ap_single["large_q_threshold"],
        "ap_singleton_configs_tested": ap_single["configs_tested"],
        "ap_singleton_necessary_consistent": ap_single["necessary_consistent"],
        "ap_singleton_full_covers": ap_single["full_covers"],
        "q17_orbits_verified": q17["orbits_verified"],
        "q17_covers_verified": q17["covers_verified"],
        "q17_pure_c_witnesses_verified": q17["pure_c_witnesses_verified"],
        "mod289_strict_consistent": q17["mod289_strict_consistent"],
        "strict_drop_below_fixed_lb_orbits": q17["strict_drops"],
        "tie_fixed_lb_orbits": q17["ties"],
        "above_fixed_lb_upper_only_orbits": q17["upper_only"],
        "mixed_23slot_pairs_covered": q17["mixed_23slot_pairs_covered"],
        # Top-level AP two-residue & 22-slot cover family fields.
        "ap_two_residue_configs_tested": ap_two["configs_tested"],
        "ap_two_residue_necessary_consistent": ap_two["necessary_consistent"],
        "ap_two_residue_full_covers": ap_two["full_covers"],
        "ap_two_residue_sat_cases_verified": ap_two["sat_cases_verified"],
        "analytic_22slot_instances_verified": family_22["total_instances_verified"],
        "b1_b5_all_open": True,
        "ap_single_residue": ap_single,
        "q17_audit": q17,
        "ap_two_residue_extension": ap_two,
        "analytic_22slot_cover_family": family_22,
        "checks": checks,
    }

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    sys.stdout.write(json.dumps(result, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
