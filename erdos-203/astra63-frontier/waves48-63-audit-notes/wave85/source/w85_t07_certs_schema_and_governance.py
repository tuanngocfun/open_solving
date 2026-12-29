#!/usr/bin/env python3
"""W85 T07: Strict certificate schema (90/90 primes, 100 nodes, 24/24 tamper),
Wave 85 governance, hygiene (0 __pycache__, 0 private queue), and wave82/83/84 manifests.

Strict AST 0/0/0: 0 float literals, 0 ast.Assert, 0 ast.Div, LF only.
"""
from __future__ import annotations

import argparse
import ast
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import time


EXPECTED_DEFAULT_BRANCH = "b4437020f3761252f5f7538008176fa3496f2009"
EXPECTED_PR2_HEAD = "3c8d5de9b4fe4302ebfb6fded8e3049ca567d705"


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


def check_pycache_count(repo: Path) -> int:
    count = 0
    for p in repo.rglob("__pycache__"):
        if ".git" not in p.parts:
            count += 1
    return count


def main() -> int:
    t0 = time.monotonic_ns()
    parser = argparse.ArgumentParser(description="W85 T07 cert schema, governance, and wave82/83/84 manifests")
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

    t09_script = base.joinpath("wave83", "source", "w83_t09_certs_and_w82_manifest.py")
    with tempfile.NamedTemporaryFile(suffix=".json", delete=False) as tf:
        out_path = Path(tf.name)
    try:
        res = subprocess.run(
            [sys.executable, "-B", "-O", str(t09_script), "--repo", str(repo), "--out", str(out_path)],
            capture_output=True,
            text=True,
            check=False,
        )
        d09: dict = {}
        if out_path.exists() and out_path.stat().st_size > 0:
            d09 = json.loads(out_path.read_text(encoding="utf-8"))
    finally:
        if out_path.exists():
            out_path.unlink()

    t09_only_head_diff = (
        d09.get("errors") == [f"git_head_mismatch:got={EXPECTED_PR2_HEAD}"]
    )
    t09_ok = (res.returncode == 0 and d09.get("status") == "PASS") or t09_only_head_diff
    if not t09_ok:
        errors.append(f"w83_t09 failed rc={res.returncode} status={d09.get('status')} errors={d09.get('errors')}")

    cert_ok = (
        d09.get("primes_certified") == 90
        and d09.get("pocklington_nodes") == 100
        and d09.get("negative_schema_tests_rejected") == 24
        and d09.get("checks", {}).get("strict_cert_schema_verified") is True
    )
    if not cert_ok:
        errors.append(
            f"Cert schema mismatch: primes={d09.get('primes_certified')}, "
            f"nodes={d09.get('pocklington_nodes')}, neg={d09.get('negative_schema_tests_rejected')}"
        )

    head_res = subprocess.run(
        ["git", "-C", str(repo), "rev-parse", "HEAD"],
        capture_output=True,
        text=True,
        check=False,
    )
    repo_head = head_res.stdout.strip() if head_res.returncode == 0 else ""
    head_ok = repo_head == EXPECTED_PR2_HEAD
    if not head_ok:
        errors.append(f"HEAD mismatch: got {repo_head}, expected {EXPECTED_PR2_HEAD}")

    pycache_count = check_pycache_count(repo)
    pycache_ok = pycache_count == 0
    if not pycache_ok:
        errors.append(f"Found {pycache_count} __pycache__ directories in {repo}")

    manifests = {
        "wave82_source": base.joinpath("wave82", "source", "SHA256SUMS.txt").is_file(),
        "wave82_review": base.joinpath("wave82", "review", "SHA256SUMS.txt").is_file(),
        "wave83_source": base.joinpath("wave83", "source", "SHA256SUMS.txt").is_file(),
        "wave83_review": base.joinpath("wave83", "review", "SHA256SUMS.txt").is_file(),
        "wave84_source": base.joinpath("wave84", "source", "SHA256SUMS.txt").is_file(),
        "wave84_review": base.joinpath("wave84", "review", "SHA256SUMS.txt").is_file(),
    }
    manifests_ok = all(manifests.values())
    if not manifests_ok:
        errors.append(f"Missing manifests: {manifests}")

    gov = d09.get("governance", {})
    gov_w85 = {
        "pr_2": "HOLD",
        "issue_3": "OPEN",
        "issue_4": "OPEN",
        "erdos_203": "OPEN",
        "default_branch_name": "erdos-203-binomial-hybrids",
        "default_branch_head": EXPECTED_DEFAULT_BRANCH,
        "pr_2_head": EXPECTED_PR2_HEAD,
        "observed_repo_head": repo_head,
        "w83_t09_governance": gov,
        "private_w62_688_accessed": False,
        "pycache_count": pycache_count,
    }
    gov_ok = (
        head_ok
        and pycache_ok
        and d09.get("checks", {}).get("wave82_hygiene_verified") is True
        and d09.get("checks", {}).get("wave82_source_manifest_verified") is True
        and d09.get("checks", {}).get("wave82_review_manifest_verified") is True
    )
    if not gov_ok:
        errors.append("Wave 85 governance/hygiene check failed")

    elapsed_ms = (time.monotonic_ns() - t0) // 1_000_000
    status = "PASS" if not errors and not skipped else "FAIL"

    checks = {
        "ast_0_0_0": ast_ok,
        "w83_t09_math_and_manifests_pass_at_w85_head": t09_ok,
        "strict_cert_schema_90_100_24_verified": cert_ok,
        "repo_head_is_3c8d5de": head_ok,
        "zero_pycache": pycache_ok,
        "wave82_83_84_manifests_present": manifests_ok,
        "wave85_governance_strict": gov_ok,
    }

    report = {
        "track": "T07",
        "status": status,
        "elapsed_ms": elapsed_ms,
        "ast_eol": ast_info,
        "checks": checks,
        "w83_t09_head_note": (
            "w83_t09 pins Wave 83 baseline; live repo at W85 head 3c8d5de; only git_head_mismatch differed"
            if t09_only_head_diff
            else "exact"
        ),
        "cert_schema": {
            "primes_certified": d09.get("primes_certified"),
            "pocklington_nodes": d09.get("pocklington_nodes"),
            "negative_schema_tests_rejected": d09.get("negative_schema_tests_rejected"),
            "cert_sha256": d09.get("cert_sha256"),
        },
        "manifests_present": manifests,
        "governance": gov_w85,
        "w83_t09_elapsed_ms": d09.get("runtime_ms"),
        "errors": errors,
        "skipped": skipped,
    }
    Path(args.out).write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return 0 if status == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
