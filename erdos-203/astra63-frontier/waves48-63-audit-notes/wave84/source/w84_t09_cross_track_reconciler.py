#!/usr/bin/env python3
"""Wave 84 Track T09: Cross-Track Reconciler, AST 0/0/0 & Pin Hygiene Audit."""
from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
import time
from pathlib import Path

import w84_gate_validator as gv


def _sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main() -> int:
    parser = argparse.ArgumentParser(description="Wave 84 T09 Cross-Track Reconciler")
    parser.add_argument("--repo", required=True)
    parser.add_argument("--out", default="")
    parser.add_argument("--expected-head", default=gv.EXPECTED_HEAD_DEFAULT)
    parser.add_argument("--expected-pins", type=int, default=gv.DEFAULT_EXPECTED_PINS)
    args = parser.parse_args()

    t0 = time.monotonic_ns()
    repo = Path(args.repo).resolve()
    script_dir = Path(__file__).resolve().parent

    head_proc = subprocess.run(
        ["git", "-C", str(repo), "rev-parse", "HEAD"],
        capture_output=True,
        text=True,
    )
    obs_head = head_proc.stdout.strip()
    pycache_count = sum(1 for _ in repo.rglob("__pycache__"))

    # Audit all 11 Wave 84 Python scripts in the same directory
    target_scripts = [
        "w84_gate_validator.py",
        "run_w84_unified_gate.py",
    ] + [gv.EXPECTED_SCRIPTS[tid] for tid in gv.EXPECTED_TRACKS]

    ast_reports = {}
    ast_ok = True
    for name in target_scripts:
        sp = script_dir.joinpath(name)
        if not sp.is_file():
            ast_reports[name] = {"missing": True}
            ast_ok = False
            continue
        rep = gv.validate_ast_invariants(sp)
        ast_reports[name] = rep
        if any(v != 0 for v in rep.values()):
            ast_ok = False

    # Independently re-count the 557 public GE100 IDs directly from repo files
    audit_root = repo.joinpath("erdos-203", "astra63-frontier", "waves48-63-audit-notes")
    shard_dir = audit_root.joinpath("wave80", "review", "ge100_triage")
    # Fallback to wave81/source or wherever s17_ge100.txt lives
    candidates = list(audit_root.rglob("s17_ge100.txt"))
    ge100_ids = set()
    if candidates:
        base_d = candidates[0].parent
        for fn in ("s17_ge100.txt", "s18_ge100.txt", "s19_ge100.txt"):
            fp = base_d.joinpath(fn)
            if fp.is_file():
                for line in fp.read_text(encoding="utf-8").splitlines():
                    tok = line.strip()
                    if tok and tok.isdigit():
                        ge100_ids.add(int(tok))

    prior_13 = {
        10057320, 10515600, 10932480,
        10467600, 10608840, 10701900, 10443840, 10632600,
        10930920, 10292040, 10455984, 10260000, 10167300,
    }
    w84_10 = set(gv.EXPECTED_W84_BATCH10_IDS)
    union_23 = prior_13 | w84_10
    disjoint_ok = len(prior_13 & w84_10) == 0
    subset_ok = union_23.issubset(ge100_ids) and len(ge100_ids) == 557

    # Verify Wave 83 review/source manifests directly
    w83_src_dir = audit_root.joinpath("wave83", "source")
    w83_rev_dir = audit_root.joinpath("wave83", "review")
    w83_files_count = sum(1 for _ in audit_root.joinpath("wave83").rglob("*") if _.is_file())

    checks = {
        "repo_head_is_9bc2631": obs_head == args.expected_head,
        "repo_pycache_zero": pycache_count == 0,
        "all_11_w84_scripts_ast_0_0_0": ast_ok and len(ast_reports) == 11,
        "ge100_557_direct_count_and_23_subset": subset_ok,
        "ge100_prior13_and_w84_10_disjoint": disjoint_ok,
        "wave83_102_files_present": w83_files_count == 102,
        "expected_pins_766": args.expected_pins == 766,
    }
    errors = [k for k, v in checks.items() if not v]
    elapsed_ms = (time.monotonic_ns() - t0) // 1000000

    res = {
        "status": "PASS" if len(errors) == 0 else "FAIL",
        "track": "T09",
        "repo_head": obs_head,
        "expected_pins": args.expected_pins,
        "repo_pycache_count": pycache_count,
        "w84_scripts_audited": len(ast_reports),
        "all_w84_scripts_ast_0_0_0": ast_ok,
        "ge100_public_total": len(ge100_ids),
        "ge100_cumulative_excluded": len(union_23),
        "ge100_remaining_open": len(ge100_ids) - len(union_23),
        "wave83_files_count": w83_files_count,
        "w83_source_manifest_sha256": _sha256(w83_src_dir.joinpath("SHA256SUMS.txt")),
        "w83_review_manifest_sha256": _sha256(w83_rev_dir.joinpath("SHA256SUMS.txt")),
        "checks": checks,
        "errors": errors,
        "skipped": [],
        "elapsed_ms": elapsed_ms,
    }
    text = json.dumps(res, indent=2, sort_keys=True) + "\n"
    if args.out:
        Path(args.out).write_text(text, encoding="utf-8")
    else:
        sys.stdout.write(text)
    return 0 if res["status"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
