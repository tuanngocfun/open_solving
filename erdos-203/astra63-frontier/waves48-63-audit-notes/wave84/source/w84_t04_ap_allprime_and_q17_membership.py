#!/usr/bin/env python3
"""W84 T04: AP all-large-prime theorem (q>=23), q=17 C-only membership closure,
and M6/AP/two-residue/22-slot regression.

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


def verify_ap_all_large_prime(base: Path) -> tuple[dict, list[str]]:
    errors: list[str] = []
    m6_ap_dir = base.joinpath("wave83", "review", "m6_ap")
    summary_path = m6_ap_dir.joinpath("ap_all_large_prime_summary.json")
    summary = json.loads(summary_path.read_text(encoding="utf-8"))

    expected_witnesses = {(-10, -9), (-10, 9), (-9, 10), (9, 10)}
    counts = Counter()
    rhs_seen: set[int] = set()
    all_witnesses: set[tuple[int, int]] = set()
    term_count = 0

    for k in range(1, 5):
        rec_path = m6_ap_dir.joinpath(f"ap_all_large_prime_k{k}.json")
        records = json.loads(rec_path.read_text(encoding="utf-8"))
        c0 = set(range(k - 9, 10 - k))
        d0 = set(range(-k, k + 1))
        active = tuple(
            (f, z)
            for f, s_set in (("C", c0), ("D", d0))
            for z in range(-10, 11)
            if z not in s_set
        )
        if len(active) != 22:
            errors.append(f"ap_allprime k={k}: len(active)={len(active)} != 22")
        expected = {x for n in range(3) for x in combinations(active, n)}
        seen: set[tuple[tuple[str, int], ...]] = set()

        for rec in records:
            if rec.get("k") != k:
                errors.append(f"ap_allprime k={k}: mismatched rec['k']={rec.get('k')}")
                continue
            extra = tuple(tuple(x) for x in rec["extra"])
            if extra not in expected or extra in seen:
                errors.append(f"ap_allprime k={k}: unexpected or duplicate extra={extra}")
                continue
            seen.add(extra)
            c_set = c0 | {z for f, z in extra if f == "C"}
            d_set = d0 | {z for f, z in extra if f == "D"}
            status = rec.get("status")
            if status == "contradiction":
                vec: Counter = Counter()
                bval = 0
                used: set[tuple[int, int]] = set()
                for a, b, f, z, coef in rec["terms"]:
                    term_count += 1
                    if type(coef) is not int or coef == 0 or (a, b) in used:
                        errors.append(f"ap_allprime k={k} extra={extra}: bad term {(a, b, f, z, coef)}")
                        continue
                    used.add((a, b))
                    if a not in range(-5, 6) or b not in range(-5, 6):
                        errors.append(f"ap_allprime k={k} extra={extra}: out of range {(a, b)}")
                        continue
                    s_val = a + b
                    d_val = a - b
                    if (s_val in c_set) == (d_val in d_set):
                        errors.append(f"ap_allprime k={k} extra={extra}: pair {(a, b)} not mandatory")
                        continue
                    expected_fz = ("C", s_val) if s_val in c_set else ("D", d_val)
                    if (f, z) != expected_fz:
                        errors.append(f"ap_allprime k={k} extra={extra}: label mismatch {(f, z)} != {expected_fz}")
                        continue
                    vec[("A", a)] += coef
                    vec[("B", b)] += coef if f == "C" else -coef
                    vec[(f, z)] -= coef
                    if f == "D":
                        bval += -b * coef
                if any(vec.values()):
                    errors.append(f"ap_allprime k={k} extra={extra}: nonzero residual vector")
                elif bval != rec["rhs"] or not (0 < abs(bval) < 23):
                    errors.append(f"ap_allprime k={k} extra={extra}: bad rhs {bval} vs {rec['rhs']}")
                else:
                    counts["contradictions"] += 1
                    rhs_seen.add(abs(bval))
            elif status == "cover_all_depth":
                if k != 1 or len(extra) != 2 or not all(f == "C" for f, _ in extra):
                    errors.append(f"ap_allprime bad witness header: {rec}")
                    continue
                ex = tuple(z for _, z in extra)
                if ex not in expected_witnesses or ex in all_witnesses:
                    errors.append(f"ap_allprime unexpected witness: {ex}")
                    continue
                all_witnesses.add(ex)
                miss = [(a, b) for a, b in product(range(-5, 6), repeat=2) if a + b not in c_set]
                if miss != [tuple(x) for x in rec["missing_pairs"]] or len(miss) != 3:
                    errors.append(f"ap_allprime witness missing_pairs mismatch: {ex}")
                    continue
                if {a - b for a, b in miss} != d_set:
                    errors.append(f"ap_allprime witness D coverage mismatch: {ex}")
                    continue
                c_mods_ok = True
                for q in (23, 29, 31, 101):
                    for r in (2, 3, 4):
                        n = q ** r
                        c_mod = {c % n for c in c_set}
                        d_mod_q = {z % q for z in d_set}
                        for t in (0, 1, q - 1, q, q * q + 1):
                            m = -1 + q * t
                            ds = {(a + m * b) % n for a, b in miss}
                            if len(ds) != len(d_set) or {z % q for z in ds} != d_mod_q:
                                c_mods_ok = False
                                errors.append(f"ap_allprime witness ds fail: {ex} q={q} r={r} t={t}")
                                break
                            if not all(
                                (a + b) % n in c_mod or (a + m * b) % n in ds
                                for a, b in product(range(-5, 6), repeat=2)
                            ):
                                c_mods_ok = False
                                errors.append(f"ap_allprime witness cover fail: {ex} q={q} r={r} t={t}")
                                break
                            counts["cover_samples"] += 1
                        if not c_mods_ok:
                            break
                    if not c_mods_ok:
                        break
                if c_mods_ok:
                    counts["cover_families"] += 1
            else:
                errors.append(f"ap_allprime unknown status: {status}")

        if seen != expected:
            errors.append(f"ap_allprime k={k}: coverage {len(seen)} != {len(expected)}")
        counts["active_configurations"] += len(records)

    if all_witnesses != expected_witnesses:
        errors.append(f"ap_allprime witnesses {sorted(all_witnesses)} != {sorted(expected_witnesses)}")
    if counts["active_configurations"] != 1016:
        errors.append(f"ap_allprime active_configurations={counts['active_configurations']} != 1016")
    if counts["contradictions"] != 1012:
        errors.append(f"ap_allprime contradictions={counts['contradictions']} != 1012")
    if counts["cover_families"] != 4:
        errors.append(f"ap_allprime cover_families={counts['cover_families']} != 4")
    if summary.get("active_configurations") != 1016 or summary.get("contradictions") != 1012:
        errors.append("ap_allprime summary counts mismatch")
    if sorted(rhs_seen) != summary.get("absolute_rhs_values"):
        errors.append(f"ap_allprime rhs mismatch: {sorted(rhs_seen)} vs {summary.get('absolute_rhs_values')}")

    peer_path = base.joinpath("wave83", "review", "council", "ap_allprime_peer.py")
    peer_res = subprocess.run(
        [sys.executable, "-B", "-O", str(peer_path)],
        capture_output=True,
        text=True,
        check=False,
    )
    if peer_res.returncode != 0:
        errors.append(f"ap_allprime_peer.py failed rc={peer_res.returncode}: {peer_res.stderr[:300]}")

    return {
        "active_configurations": counts["active_configurations"],
        "contradictions": counts["contradictions"],
        "contradiction_terms_verified": term_count,
        "cover_families": counts["cover_families"],
        "cover_samples_verified": counts["cover_samples"],
        "absolute_rhs_values": sorted(rhs_seen),
        "exceptional_primes_summary": summary.get("exceptional_primes"),
        "witness_families": [list(x) for x in sorted(all_witnesses)],
        "peer_script_rc": peer_res.returncode,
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
    if covers != 224:
        errors.append(f"q17_membership covers={covers} != 224")
    if distinct_within_shape != 224:
        errors.append(f"q17_membership distinct_within_shape={distinct_within_shape} != 224")
    if cert_terms != 4330 or c_only_verified != 4330:
        errors.append(f"q17_membership cert_terms={cert_terms}, c_only_verified={c_only_verified} != 4330")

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
    multi = w128.get("council_multi_atom_cofactor", {})
    if multi.get("K_min") != 2136:
        errors.append("w128 multi K_min != 2136")
    if multi.get("deficit_at_K_minus_1") != "38921423/13676562900":
        errors.append(f"w128 multi deficit mismatch: {multi.get('deficit_at_K_minus_1')}")

    ap1 = data.get("ap_single_residue", {})
    if (ap1.get("configs_tested"), ap1.get("necessary_consistent"), ap1.get("full_covers")) != (2040, 92, 0):
        errors.append(f"ap_single mismatch: {ap1}")

    q17 = data.get("q17_audit", {})
    if q17.get("tie_fixed_lb_orbits") != 9 or q17.get("covers_verified") != 224:
        errors.append(f"q17_audit mismatch: {q17}")

    ap2 = data.get("ap_two_residue_extension", {})
    if (ap2.get("configs_tested"), ap2.get("necessary_consistent"), ap2.get("full_covers")) != (15564, 1102, 18):
        errors.append(f"ap_two_residue mismatch: {ap2}")

    fam = data.get("analytic_22slot_cover_family", {})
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


def main() -> int:
    t0 = time.monotonic_ns()
    parser = argparse.ArgumentParser(description="W84 T04 AP all-prime and q=17 membership verifier")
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

    ap_allprime, ap_errs = verify_ap_all_large_prime(base)
    errors.extend(ap_errs)

    q17_mem, q17_errs = verify_q17_membership(base, repo)
    errors.extend(q17_errs)

    m6_reg, m6_errs = run_w83_t05_regression(base, repo)
    errors.extend(m6_errs)

    elapsed_ms = (time.monotonic_ns() - t0) // 1_000_000
    status = "PASS" if not errors and not skipped else "FAIL"

    checks = {
        "ast_0_0_0": ast_ok,
        "ap_allprime_1016_1012_4_verified": (
            ap_allprime.get("active_configurations") == 1016
            and ap_allprime.get("contradictions") == 1012
            and ap_allprime.get("cover_families") == 4
            and ap_allprime.get("peer_script_rc") == 0
        ),
        "ap_allprime_240_cover_samples_verified": ap_allprime.get("cover_samples_verified") == 240,
        "q17_4330_c_only_membership_verified": (
            q17_mem.get("covers") == 224
            and q17_mem.get("cert_terms") == 4330
            and q17_mem.get("mandatory_c_only_verified") == 4330
            and q17_mem.get("bad_count") == 0
        ),
        "m6_w64_1412_1424_1503_verified": (
            m6_reg.get("w64_K_min") == {"abstract": 1412, "step_a_forbid4": 1424, "step_b_forbid8": 1503}
        ),
        "m6_w128_2132_2135_2136_deficit_verified": (
            m6_reg.get("w128_K_min", {}).get("trivial_no_cofactor") == 2132
            and m6_reg.get("w128_K_min", {}).get("single_atom_cofactor") == 2135
            and m6_reg.get("w128_K_min", {}).get("council_multi_atom_cofactor") == 2136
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
        "analytic_22slot_164_verified": (
            m6_reg.get("analytic_22slot", {}).get("instances_verified") == 164
            and m6_reg.get("analytic_22slot", {}).get("output_slots") == 22
        ),
    }

    report = {
        "track": "T04",
        "status": status,
        "elapsed_ms": elapsed_ms,
        "ast_eol": ast_info,
        "checks": checks,
        "ap_all_large_prime": ap_allprime,
        "q17_membership": q17_mem,
        "w83_t05_regression": m6_reg,
        "errors": errors,
        "skipped": skipped,
    }
    Path(args.out).write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return 0 if status == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
