#!/usr/bin/env python3
"""W85 T06: Provenance (S19 85/85, GE100 557/557, separated historical gaps),
git tracked scan for 0 private W62 queue files, and wave84 SHA256SUMS manifests.

Strict AST 0/0/0: 0 float literals, 0 ast.Assert, 0 ast.Div, LF only.
"""
from __future__ import annotations

import argparse
import ast
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import time


W83_BASELINE = "035e23d5e6073bad03737d4460c7500e370c69a0"
W85_HEAD = "3c8d5de9b4fe4302ebfb6fded8e3049ca567d705"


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


def verify_sha256sums(manifest_path: Path) -> tuple[dict, list[str]]:
    errors: list[str] = []
    if not manifest_path.is_file():
        return {"present": False, "entries": 0, "verified": 0}, [f"Missing manifest: {manifest_path}"]
    parent = manifest_path.parent
    lines = [
        ln.strip()
        for ln in manifest_path.read_text(encoding="utf-8").splitlines()
        if ln.strip() and not ln.strip().startswith("#")
    ]
    verified = 0
    mismatches: list[str] = []
    missing: list[str] = []
    for ln in lines:
        parts = ln.split(None, 1)
        if len(parts) != 2:
            errors.append(f"Malformed SHA256SUMS line in {manifest_path.name}: {ln}")
            continue
        exp_h = parts[0].lower()
        rel = parts[1].lstrip("*")
        fp = parent.joinpath(rel)
        if not fp.is_file():
            missing.append(rel)
            errors.append(f"Missing file in {manifest_path}: {rel}")
        else:
            got_h = hashlib.sha256(fp.read_bytes()).hexdigest()
            if got_h != exp_h:
                mismatches.append(rel)
                errors.append(f"SHA256 mismatch in {manifest_path}: {rel}")
            else:
                verified += 1
    total_with_manifest = sum(1 for p in parent.rglob("*") if p.is_file())
    return {
        "present": True,
        "entries": len(lines),
        "verified": verified,
        "missing": missing,
        "mismatches": mismatches,
        "total_files_in_dir": total_with_manifest,
        "manifest_sha256": hashlib.sha256(manifest_path.read_bytes()).hexdigest(),
    }, errors


def scan_git_tracked_private_queue(repo: Path) -> tuple[dict, list[str]]:
    errors: list[str] = []
    res = subprocess.run(
        ["git", "-C", str(repo), "ls-files"],
        capture_output=True,
        text=True,
        check=False,
    )
    if res.returncode != 0:
        return {"rc": res.returncode}, [f"git ls-files failed: {res.stderr[:200]}"]
    files = [ln.strip() for ln in res.stdout.splitlines() if ln.strip()]
    suspicious: list[str] = []
    for fp in files:
        low = fp.lower()
        if "688" in low and ("queue" in low or "private" in low or "w62" in low):
            suspicious.append(fp)
        elif "private" in low and "queue" in low:
            suspicious.append(fp)
    if suspicious:
        errors.append(f"Found suspicious private queue files: {suspicious}")
    return {
        "rc": 0,
        "tracked_file_count": len(files),
        "private_queue_hits": len(suspicious),
        "hits": suspicious,
    }, errors


def main() -> int:
    t0 = time.monotonic_ns()
    parser = argparse.ArgumentParser(description="W85 T06 provenance and wave84 manifests")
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

    t07_script = base.joinpath("wave83", "source", "w83_t07_provenance_and_issue3_audit.py")
    src_text = t07_script.read_text(encoding="utf-8")
    patched_text = src_text.replace(
        f'EXPECTED_REPO_HEAD = "{W83_BASELINE}"',
        f'EXPECTED_REPO_HEAD = "{W85_HEAD}"',
    )
    if patched_text == src_text:
        patched_text = src_text.replace(W83_BASELINE, W85_HEAD, 1)

    with tempfile.TemporaryDirectory() as td:
        tmp_script = Path(td).joinpath("w83_t07_w85head.py")
        out_path = Path(td).joinpath("out.json")
        tmp_script.write_text(patched_text, encoding="utf-8")
        res = subprocess.run(
            [sys.executable, "-B", "-O", str(tmp_script), "--repo", str(repo), "--out", str(out_path)],
            capture_output=True,
            text=True,
            check=False,
        )
        if res.returncode != 0:
            errors.append(f"w83_t07 live run failed rc={res.returncode}: {res.stderr[:300]}")
            d07: dict = {}
        else:
            d07 = json.loads(out_path.read_text(encoding="utf-8"))

    if d07.get("status") != "PASS":
        errors.append(f"w83_t07 status={d07.get('status')}")
    if d07.get("errors"):
        errors.append(f"w83_t07 errors={d07.get('errors')}")

    s19 = d07.get("s19_exact_closure", {})
    ge100 = d07.get("ge100_census", {})
    c07 = d07.get("checks", {})

    s19_ok = (
        c07.get("s19_85_of_85_numerical_closure_verified") is True
        and c07.get("s19_2633_distinct_primes_and_orders_verified") is True
        and c07.get("s19_6081_occurrences_6328_exponents_max_val_6") is True
        and d07.get("historical_s19_originals_missing") == 85
        and d07.get("historical_s18_delta_rows_unresolved") == 678
    )
    if not s19_ok:
        errors.append("S19 85/85 closure or historical separation mismatch")

    ge100_ok = (
        c07.get("ge100_557_of_557_mass_ge1_verified") is True
        and c07.get("ge100_49240_occurrences_10157_prime_order_pairs_verified") is True
        and ge100.get("distinct_prime_order_pairs") == 10157
        and ge100.get("distinct_order_values_e") == 9169
    )
    if not ge100_ok:
        errors.append(
            f"GE100 census mismatch: pairs={ge100.get('distinct_prime_order_pairs')}, e={ge100.get('distinct_order_values_e')}"
        )

    git_scan, git_errs = scan_git_tracked_private_queue(repo)
    errors.extend(git_errs)

    w84_src_manifest, src_errs = verify_sha256sums(base.joinpath("wave84", "source", "SHA256SUMS.txt"))
    w84_rev_manifest, rev_errs = verify_sha256sums(base.joinpath("wave84", "review", "SHA256SUMS.txt"))
    errors.extend(src_errs)
    errors.extend(rev_errs)

    total_w84_files = sum(1 for p in base.joinpath("wave84").rglob("*") if p.is_file())
    src_manifest_ok = (
        w84_src_manifest.get("entries") == 14
        and w84_src_manifest.get("verified") == 14
        and w84_src_manifest.get("total_files_in_dir") == 15
    )
    rev_manifest_ok = (
        w84_rev_manifest.get("entries") == 89
        and w84_rev_manifest.get("verified") == 89
        and w84_rev_manifest.get("total_files_in_dir") == 90
    )
    total_w84_ok = total_w84_files == 105
    if not src_manifest_ok:
        errors.append(f"wave84/source manifest unexpected counts: {w84_src_manifest}")
    if not rev_manifest_ok:
        errors.append(f"wave84/review manifest unexpected counts: {w84_rev_manifest}")
    if not total_w84_ok:
        errors.append(f"wave84 total file count {total_w84_files} != 105")

    elapsed_ms = (time.monotonic_ns() - t0) // 1_000_000
    status = "PASS" if not errors and not skipped else "FAIL"

    checks = {
        "ast_0_0_0": ast_ok,
        "w83_t07_live_pass_at_w85_head": d07.get("status") == "PASS",
        "s19_85_6081_2633_verified": s19_ok,
        "ge100_557_49240_10157_9169_verified": ge100_ok,
        "historical_gaps_85_and_678_separated": (
            d07.get("historical_s19_originals_missing") == 85
            and d07.get("historical_s18_delta_rows_unresolved") == 678
            and c07.get("historical_provenance_obligations_separated_from_numerical_closure") is True
        ),
        "git_tracked_0_private_queue": git_scan.get("private_queue_hits") == 0,
        "wave84_source_manifest_14_of_14": src_manifest_ok,
        "wave84_review_manifest_89_of_89_plus_manifest": rev_manifest_ok,
        "wave84_total_105_files": total_w84_ok,
    }

    report = {
        "track": "T06",
        "status": status,
        "elapsed_ms": elapsed_ms,
        "ast_eol": ast_info,
        "checks": checks,
        "s19_exact_closure": s19,
        "ge100_census": {
            "rows_verified": ge100.get("total_targets"),
            "total_occurrences": ge100.get("prime_occurrences"),
            "distinct_prime_order_pairs": ge100.get("distinct_prime_order_pairs"),
            "distinct_order_values_e": ge100.get("distinct_order_values_e"),
        },
        "historical_provenance_separated": {
            "historical_s19_originals_missing": d07.get("historical_s19_originals_missing"),
            "historical_s18_delta_rows_unresolved": d07.get("historical_s18_delta_rows_unresolved"),
        },
        "git_private_queue_scan": git_scan,
        "wave84_source_manifest": w84_src_manifest,
        "wave84_review_manifest": w84_rev_manifest,
        "wave84_total_files": total_w84_files,
        "w83_t07_elapsed_ms": d07.get("elapsed_ms"),
        "errors": errors,
        "skipped": skipped,
    }
    Path(args.out).write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return 0 if status == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
