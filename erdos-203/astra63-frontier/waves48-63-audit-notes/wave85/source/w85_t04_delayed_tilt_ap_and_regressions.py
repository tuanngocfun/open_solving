#!/usr/bin/env python3
"""W85 T04: Delayed-tilt AP theorem (q>=23), q=17 C-only membership closure,
M6/AP/two-residue/22-slot regression, and two-moduli restricted CRT bounds.

Strict AST 0/0/0: 0 float literals, 0 ast.Assert, 0 ast.Div, LF only.
"""
from __future__ import annotations

import argparse
import ast
from collections import Counter
from itertools import combinations, product
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import time


def check_self_ast_and_eol() -> dict:
    raw = Path(__file__).read_bytes()
    crlf = raw.count(b"\r\n")
    bare_cr = raw.replace(b"\r\n", b"").count(b"\r")
    tree = ast.parse(raw.decode("utf-8"))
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
        "float_literals": floats,
        "assert_nodes": asserts,
        "div_nodes": divs,
        "crlf": crlf,
        "bare_cr": bare_cr,
    }


def verify_delayed_tilt_ap(base: Path, repo: Path) -> tuple[dict, list[str]]:
    errors: list[str] = []
    shards = base.joinpath("wave83", "review", "m6_ap")
    council_dir = base.joinpath("wave84", "review", "council")
    council_json = json.loads(council_dir.joinpath("ap_delayed_council.json").read_text(encoding="utf-8"))

    interval = tuple(range(-5, 6))
    pairs = list(product(interval, interval))
    counts = Counter()
    families: list[list[int]] = []
    unit_dist = Counter()
    expected_families = [[-10, -9], [-10, 9], [-9, 10], [9, 10]]

    for k in (1, 2, 3, 4):
        c0 = set(range(k - 9, 10 - k))
        d0 = set(range(-k, k + 1))
        additions = tuple(
            (f, j)
            for f, s_set in (("C", c0), ("D", d0))
            for j in range(-10, 11)
            if j not in s_set
        )
        if len(additions) != 22:
            errors.append(f"delayed_tilt k={k}: additions len {len(additions)} != 22")
        universe = set()
        for d in range(3):
            universe.update(frozenset(x) for x in combinations(additions, d))
        data = json.loads(shards.joinpath(f"ap_all_large_prime_k{k}.json").read_text(encoding="utf-8"))
        if len(data) != 254 or len(universe) != 254:
            errors.append(f"delayed_tilt k={k}: universe size {len(data)}/{len(universe)} != 254")
        for row in data:
            extra = frozenset(tuple(x) for x in row["extra"])
            if extra not in universe or len(extra) != len(row["extra"]) or row["k"] != k:
                errors.append(f"delayed_tilt k={k}: invalid config {row.get('extra')}")
                continue
            universe.remove(extra)
            c_set = c0 | {j for f, j in extra if f == "C"}
            d_set = d0 | {j for f, j in extra if f == "D"}
            if not all(x + y in c_set or x - y in d_set for x, y in pairs):
                errors.append(f"delayed_tilt k={k}: base coverage failed")
                continue
            counts["configurations"] += 1
            if row["status"] == "contradiction":
                keys = (
                    [("A", j) for j in interval]
                    + [("B", j) for j in interval]
                    + [("C", j) for j in sorted(c_set)]
                    + [("D", j) for j in sorted(d_set)]
                )
                idx = {v: i for i, v in enumerate(keys)}
                vec = [0] * len(keys)
                beta = [0] * len(interval)
                eligible = set()
                for x, y in pairs:
                    cs = x + y in c_set
                    ds = x - y in d_set
                    if cs != ds:
                        eligible.add((x, y, "C" if cs else "D", x + y if cs else x - y))
                for x, y, f, z, c in row["terms"]:
                    if (x, y, f, z) not in eligible or type(c) is not int or c == 0:
                        errors.append(f"delayed_tilt k={k}: invalid or duplicate term {(x, y, f, z, c)}")
                        continue
                    eligible.remove((x, y, f, z))
                    vec[idx[("A", x)]] += c
                    vec[idx[("B", y)]] += c if f == "C" else -c
                    vec[idx[(f, z)]] -= c
                    if f == "D":
                        beta[y + 5] += c
                    counts["certificate_terms"] += 1
                if vec != [0] * len(keys):
                    errors.append(f"delayed_tilt k={k}: nonzero base m=-1 combination")
                    continue
                u = sum(j * c for j, c in zip(interval, beta))
                if u != -row["rhs"] or not (0 < abs(u) < 23):
                    errors.append(f"delayed_tilt k={k}: bad unit u={u} rhs={row['rhs']}")
                    continue
                unit_dist[abs(u)] += 1
                counts["contradictions"] += 1
                counts[f"excluded_size_{len(extra)}"] += 1
                for q, r in ((23, 2), (29, 3), (101, 4), (23, 6)):
                    modulus = q ** r
                    for va in range(2):
                        lifted_b = [(j + q * (7 * j * j + 13 * va * j + 2)) % modulus for j in interval]
                        big_u = sum(c * b for c, b in zip(beta, lifted_b)) % modulus
                        if big_u % q != u % q:
                            errors.append(f"delayed_tilt unit reduction failed k={k} q={q} r={r}")
                        for s in range(1, r):
                            if ((q ** s) * (q - 2) * big_u) % modulus == 0:
                                errors.append(f"delayed_tilt contradiction failed k={k} q={q} r={r} s={s}")
                            counts["supplementary_unit_checks"] += 1
            elif row["status"] == "cover_all_depth":
                if k != 1 or len(extra) != 2 or not all(f == "C" for f, _ in extra):
                    errors.append(f"delayed_tilt bad construction family: {row}")
                    continue
                missing = [(x, y) for x, y in pairs if x + y not in c_set]
                if (
                    sorted(missing) != sorted(tuple(p) for p in row["missing_pairs"])
                    or len(missing) != 3
                    or {x - y for x, y in missing} != d_set
                ):
                    errors.append(f"delayed_tilt bad missing pattern: {row}")
                    continue
                families.append(sorted(z for _, z in extra))
                for q, r in ((23, 2), (29, 3), (31, 4), (23, 6)):
                    modulus = q ** r
                    ts = range(1, q) if r == 2 else (1, q, q ** (r - 2), q ** (r - 1) - 1)
                    for t in ts:
                        slope = -1 + q * t
                        lifts_c = {z % modulus for z in c_set}
                        lifts_d = {(x + slope * y) % modulus for x, y in missing}
                        if len(lifts_d) != len(d_set) or {z % q for z in lifts_d} != {z % q for z in d_set}:
                            errors.append(f"delayed_tilt distinct D residues failed q={q} r={r} t={t}")
                        if not all((x + y) % modulus in lifts_c or (x + slope * y) % modulus in lifts_d for x, y in pairs):
                            errors.append(f"delayed_tilt explicit witness failed q={q} r={r} t={t}")
                        counts["construction_checks"] += 1
                counts["constructive_families"] += 1
            else:
                errors.append(f"delayed_tilt unknown status: {row['status']}")
        if universe:
            errors.append(f"delayed_tilt k={k}: missing {len(universe)} configs")

    unit_dist_str = {str(k): v for k, v in sorted(unit_dist.items())}
    if counts["configurations"] != 1016 or counts["contradictions"] != 1012 or counts["certificate_terms"] != 8009:
        errors.append(f"delayed_tilt totals mismatch: {dict(counts)}")
    if sorted(families) != expected_families:
        errors.append(f"delayed_tilt families mismatch: {sorted(families)}")
    if set(unit_dist.keys()) != {1, 2, 7, 8, 9, 10}:
        errors.append(f"delayed_tilt unit support mismatch: {sorted(unit_dist.keys())}")
    if council_json.get("status") != "PASS":
        errors.append(f"ap_delayed_council.json status != PASS: {council_json.get('status')}")
    if council_json.get("counts") != dict(counts):
        errors.append("delayed_tilt counts differ from ap_delayed_council.json")
    if council_json.get("unit_distribution") != unit_dist_str:
        errors.append("delayed_tilt unit_distribution differs from ap_delayed_council.json")
    if council_json.get("families") != sorted(families):
        errors.append("delayed_tilt families differ from ap_delayed_council.json")

    council_script = council_dir.joinpath("ap_delayed_council.py")
    with tempfile.NamedTemporaryFile(suffix=".json", delete=False) as tf:
        tmp_out = Path(tf.name)
    try:
        res = subprocess.run(
            [sys.executable, "-B", "-O", str(council_script), "--repo", str(repo), "--out", str(tmp_out)],
            capture_output=True,
            text=True,
            check=False,
        )
        if res.returncode != 0:
            errors.append(f"ap_delayed_council.py failed rc={res.returncode}: {res.stderr[:300]}")
        else:
            ref_out = json.loads(tmp_out.read_text(encoding="utf-8"))
            if ref_out.get("status") != "PASS":
                errors.append("ap_delayed_council.py output status != PASS")
    finally:
        if tmp_out.exists():
            tmp_out.unlink()

    return {
        "counts": dict(counts),
        "unit_distribution": unit_dist_str,
        "families": sorted(families),
        "council_script_rc": res.returncode,
        "matches_ap_delayed_council_json": (
            council_json.get("counts") == dict(counts)
            and council_json.get("unit_distribution") == unit_dist_str
            and council_json.get("families") == sorted(families)
        ),
    }, errors


def verify_q17_membership(base: Path, repo: Path) -> tuple[dict, list[str]]:
    errors: list[str] = []
    q17_path = base.joinpath("wave79", "review", "q17", "independent_q17.json")
    data = json.loads(q17_path.read_text(encoding="utf-8"))

    covers = 0
    distinct_within_shape = 0
    cert_terms = 0
    c_only_verified = 0
    bad: list[dict] = []

    for s in data:
        m = s["m"]
        shape = s["shape"]
        seen: set[tuple[tuple[int, ...], ...]] = set()
        for e in s["entries"]:
            a_set, b_set, c_set, d_set = (set(x) for x in e["cover"])
            covers += 1
            key = (
                tuple(sorted(a_set)),
                tuple(sorted(b_set)),
                tuple(sorted(c_set)),
                tuple(sorted(d_set)),
            )
            if key in seen:
                bad.append({"reason": "duplicate_cover", "shape": shape, "m": m})
            seen.add(key)
            forced_c_only = {
                (x, y, (x + y) % 17)
                for x, y in product(a_set, b_set)
                if (x + m * y) % 17 not in d_set
            }
            cert = e["certificate"]
            rows = cert["rows"]
            terms_seen: set[tuple[int, int, int]] = set()
            sums: dict[tuple[str, int], int] = {}
            for x, y, z, c in rows:
                cert_terms += 1
                in_bounds = 0 <= x < 17 and 0 <= y < 17 and 0 <= z < 17
                if (x, y, z) not in forced_c_only or z not in c_set or not in_bounds or c % 17 == 0:
                    bad.append({"reason": "ineligible_or_not_c_only", "shape": shape, "m": m, "row": [x, y, z, c]})
                elif (x, y, z) in terms_seen:
                    bad.append({"reason": "duplicate_row", "shape": shape, "m": m, "row": [x, y, z, c]})
                else:
                    c_only_verified += 1
                terms_seen.add((x, y, z))
                for label, coeff in ((("A", x), c), (("B", y), c), (("C", z), -c)):
                    sums[label] = (sums.get(label, 0) + coeff) % 17
            rhs = sum(-c * ((x + y - z) // 17) for x, y, z, c in rows) % 17
            if any(sums.values()) or rhs != cert["rhs_mod17"] or rhs == 0:
                bad.append({"reason": "no_contradiction", "shape": shape, "m": m})
        distinct_within_shape += len(seen)

    if bad:
        errors.append(f"q17_membership found {len(bad)} bad entries: {bad[:3]}")
    if covers != 224 or distinct_within_shape != 224:
        errors.append(f"q17_membership covers={covers}, distinct={distinct_within_shape} != 224")
    if cert_terms != 4330 or c_only_verified != 4330:
        errors.append(f"q17_membership cert_terms={cert_terms}, c_only={c_only_verified} != 4330")

    ref_script = base.joinpath("wave83", "review", "m6_ap", "q17_cert_membership.py")
    ref_res = subprocess.run(
        [sys.executable, "-B", "-O", str(ref_script), str(repo)],
        capture_output=True,
        text=True,
        check=False,
    )
    if ref_res.returncode != 0:
        errors.append(f"q17_cert_membership.py failed rc={ref_res.returncode}")

    return {
        "covers": covers,
        "distinct_within_shape": distinct_within_shape,
        "cert_terms": cert_terms,
        "mandatory_c_only_verified": c_only_verified,
        "bad_count": len(bad),
        "ref_script_rc": ref_res.returncode,
    }, errors


def run_w83_t05_regression(base: Path, repo: Path) -> tuple[dict, list[str]]:
    errors: list[str] = []
    t05_script = base.joinpath("wave83", "source", "w83_t05_m6_2136_and_ap_regression.py")
    with tempfile.NamedTemporaryFile(suffix=".json", delete=False) as tf:
        out_path = Path(tf.name)
    try:
        res = subprocess.run(
            [sys.executable, "-B", "-O", str(t05_script), "--repo", str(repo), "--out", str(out_path)],
            capture_output=True,
            text=True,
            check=False,
        )
        if res.returncode != 0:
            errors.append(f"w83_t05 failed rc={res.returncode}: {res.stderr[:300]}")
            return {"rc": res.returncode}, errors
        data = json.loads(out_path.read_text(encoding="utf-8"))
    finally:
        if out_path.exists():
            out_path.unlink()

    if data.get("status") != "PASS":
        errors.append(f"w83_t05 status={data.get('status')}")
    if data.get("errors"):
        errors.append(f"w83_t05 errors={data.get('errors')}")

    m6 = data.get("m6_bounds", {})
    w64 = m6.get("width_64_models", {})
    w128 = m6.get("width_128_models", {})
    multi = w128.get("council_multi_atom_cofactor", {})
    ap1 = data.get("ap_single_residue", {})
    q17 = data.get("q17_audit", {})
    ap2 = data.get("ap_two_residue_extension", {})
    fam = data.get("analytic_22slot_cover_family", {})

    if w64.get("abstract", {}).get("K_min") != 1412:
        errors.append("w64 abstract K_min != 1412")
    if w64.get("step_a_forbid4", {}).get("K_min") != 1424:
        errors.append("w64 step_a K_min != 1424")
    if w64.get("step_b_forbid8", {}).get("K_min") != 1503:
        errors.append("w64 step_b K_min != 1503")
    if w128.get("trivial_no_cofactor", {}).get("K_min") != 2132:
        errors.append("w128 trivial K_min != 2132")
    if w128.get("single_atom_cofactor", {}).get("K_min") != 2135:
        errors.append("w128 single K_min != 2135")
    if multi.get("K_min") != 2136 or multi.get("deficit_at_K_minus_1") != "38921423/13676562900":
        errors.append(f"w128 multi mismatch: {multi}")
    if (ap1.get("configs_tested"), ap1.get("necessary_consistent"), ap1.get("full_covers")) != (2040, 92, 0):
        errors.append(f"ap_single mismatch: {ap1}")
    if q17.get("tie_fixed_lb_orbits") != 9 or q17.get("covers_verified") != 224:
        errors.append(f"q17_audit mismatch: {q17}")
    if (ap2.get("configs_tested"), ap2.get("necessary_consistent"), ap2.get("full_covers")) != (15564, 1102, 18):
        errors.append(f"ap_two_residue mismatch: {ap2}")
    if fam.get("instances_verified") != 164 or fam.get("output_slots") != 22:
        errors.append(f"analytic_22slot mismatch: {fam}")

    return {
        "rc": res.returncode,
        "w83_t05_status": data.get("status"),
        "w83_t05_elapsed_ms": data.get("elapsed_ms"),
        "w64_K_min": {
            "abstract": w64.get("abstract", {}).get("K_min"),
            "step_a_forbid4": w64.get("step_a_forbid4", {}).get("K_min"),
            "step_b_forbid8": w64.get("step_b_forbid8", {}).get("K_min"),
        },
        "w128_K_min": {
            "trivial_no_cofactor": w128.get("trivial_no_cofactor", {}).get("K_min"),
            "single_atom_cofactor": w128.get("single_atom_cofactor", {}).get("K_min"),
            "council_multi_atom_cofactor": multi.get("K_min"),
            "deficit_at_2135": multi.get("deficit_at_K_minus_1"),
        },
        "ap_single": {
            "configs_tested": ap1.get("configs_tested"),
            "necessary_consistent": ap1.get("necessary_consistent"),
            "full_covers": ap1.get("full_covers"),
        },
        "q17_audit": q17,
        "ap_two_residue": {
            "configs_tested": ap2.get("configs_tested"),
            "necessary_consistent": ap2.get("necessary_consistent"),
            "full_covers": ap2.get("full_covers"),
        },
        "analytic_22slot": fam,
    }, errors


def verify_two_moduli_restricted_bounds(base: Path) -> tuple[dict, list[str]]:
    errors: list[str] = []
    path = base.joinpath("wave84", "review", "council", "crt_bounds_peer.json")
    data = json.loads(path.read_text(encoding="utf-8"))
    if data.get("status") != "PASS":
        errors.append(f"crt_bounds_peer.json status={data.get('status')}")
    expected = {
        "17,19": {"line_pairs": 1152, "exclusive_cells": 18000, "bound": 577143},
        "17,23": {"line_pairs": 1408, "exclusive_cells": 26160, "bound": 705399},
        "19,23": {"line_pairs": 1584, "exclusive_cells": 32700, "bound": 793583},
    }
    results = data.get("results", {})
    for pair_key, exp_vals in expected.items():
        if results.get(pair_key) != exp_vals:
            errors.append(f"crt_bounds_peer {pair_key} mismatch: {results.get(pair_key)} != {exp_vals}")
    if data.get("orders_checked") != 2000 or data.get("nontrivial_bins") != 18:
        errors.append(f"crt_bounds_peer header mismatch: {data}")
    return data, errors


def main() -> int:
    t0 = time.monotonic_ns()
    parser = argparse.ArgumentParser(description="W85 T04 delayed-tilt AP theorem and regressions")
    parser.add_argument("--repo", required=True, help="Path to repo_w82 checkout")
    parser.add_argument("--out", required=True, help="Path to output JSON file")
    args = parser.parse_args()

    repo = Path(args.repo)
    base = repo.joinpath("erdos-203", "astra63-frontier", "waves48-63-audit-notes")
    errors: list[str] = []
    skipped: list[str] = []

    ast_info = check_self_ast_and_eol()
    ast_ok = all(v == 0 for v in ast_info.values())
    if not ast_ok:
        errors.append(f"AST/EOL check failed: {ast_info}")

    delayed, delayed_errs = verify_delayed_tilt_ap(base, repo)
    errors.extend(delayed_errs)

    q17_mem, q17_errs = verify_q17_membership(base, repo)
    errors.extend(q17_errs)

    m6_reg, m6_errs = run_w83_t05_regression(base, repo)
    errors.extend(m6_errs)

    crt_bounds, crt_errs = verify_two_moduli_restricted_bounds(base)
    errors.extend(crt_errs)

    elapsed_ms = (time.monotonic_ns() - t0) // 1_000_000
    status = "PASS" if not errors and not skipped else "FAIL"

    dcounts = delayed.get("counts", {})
    checks = {
        "ast_0_0_0": ast_ok,
        "delayed_tilt_ap_1016_1012_8009_4_verified": (
            dcounts.get("configurations") == 1016
            and dcounts.get("contradictions") == 1012
            and dcounts.get("certificate_terms") == 8009
            and dcounts.get("constructive_families") == 4
            and delayed.get("matches_ap_delayed_council_json") is True
            and delayed.get("council_script_rc") == 0
        ),
        "delayed_tilt_unit_support_1_2_7_8_9_10_verified": (
            set(delayed.get("unit_distribution", {}).keys()) == {"1", "2", "7", "8", "9", "10"}
        ),
        "delayed_tilt_4_families_verified": (
            delayed.get("families") == [[-10, -9], [-10, 9], [-9, 10], [9, 10]]
        ),
        "q17_4330_c_only_membership_verified": (
            q17_mem.get("covers") == 224
            and q17_mem.get("cert_terms") == 4330
            and q17_mem.get("mandatory_c_only_verified") == 4330
            and q17_mem.get("bad_count") == 0
        ),
        "m6_w128_2136_deficit_verified": (
            m6_reg.get("w128_K_min", {}).get("council_multi_atom_cofactor") == 2136
            and m6_reg.get("w128_K_min", {}).get("deficit_at_2135") == "38921423/13676562900"
        ),
        "ap_single_2040_92_0_verified": (
            m6_reg.get("ap_single") == {"configs_tested": 2040, "necessary_consistent": 92, "full_covers": 0}
        ),
        "q17_tie_fixed_lb_orbits_9_verified": (
            m6_reg.get("q17_audit", {}).get("tie_fixed_lb_orbits") == 9
        ),
        "ap_two_residue_15564_1102_18_verified": (
            m6_reg.get("ap_two_residue") == {"configs_tested": 15564, "necessary_consistent": 1102, "full_covers": 18}
        ),
        "two_moduli_restricted_bounds_577143_705399_793583_verified": (
            crt_bounds.get("results", {}).get("17,19", {}).get("bound") == 577143
            and crt_bounds.get("results", {}).get("17,23", {}).get("bound") == 705399
            and crt_bounds.get("results", {}).get("19,23", {}).get("bound") == 793583
        ),
    }

    report = {
        "track": "T04",
        "status": status,
        "elapsed_ms": elapsed_ms,
        "ast_eol": ast_info,
        "checks": checks,
        "delayed_tilt_ap": delayed,
        "q17_membership": q17_mem,
        "w83_t05_regression": m6_reg,
        "two_moduli_restricted_bounds": crt_bounds,
        "errors": errors,
        "skipped": skipped,
    }
    Path(args.out).write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return 0 if status == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
