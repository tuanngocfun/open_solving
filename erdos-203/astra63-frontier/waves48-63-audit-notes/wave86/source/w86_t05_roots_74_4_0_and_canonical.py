#!/usr/bin/env python3
"""W86 T05: 78 roots (74/4/0) + 8 exceptions (4/4/0) + W4 Bezout 785->302
and canonical v_2=0, v_3!=0 + char-0 62/63 + 4 rank-2 shapes regression at a433e53.

Strict AST 0/0/0: 0 float literals, 0 ast.Assert, 0 ast.Div, LF only.
"""
from __future__ import annotations

import argparse
import ast
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import time


W83_BASELINE = "035e23d5e6073bad03737d4460c7500e370c69a0"
W86_HEAD = "a433e534a5a64e7676dff765343410f8248e9124"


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


def _run_track(script: Path, repo: Path) -> tuple[int, dict, str]:
    with tempfile.NamedTemporaryFile(suffix=".json", delete=False) as tf:
        out_path = Path(tf.name)
    try:
        res = subprocess.run(
            [sys.executable, "-B", "-O", str(script), "--repo", str(repo), "--out", str(out_path)],
            capture_output=True,
            text=True,
            check=False,
        )
        data = {}
        if out_path.exists() and out_path.stat().st_size > 0:
            data = json.loads(out_path.read_text(encoding="utf-8"))
        return res.returncode, data, res.stderr[:400]
    finally:
        if out_path.exists():
            out_path.unlink()


def main() -> int:
    t0 = time.monotonic_ns()
    parser = argparse.ArgumentParser(description="W86 T05 roots 74/4/0 and canonical M3/M2 regression")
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

    s_t04 = base.joinpath("wave83", "source", "w83_t04_78roots_74_4_0_and_rank2_witnesses.py")
    s_t06 = base.joinpath("wave83", "source", "w83_t06_canonical_m3_m2_regression.py")

    with ThreadPoolExecutor(max_workers=2) as ex:
        fut_t04 = ex.submit(_run_track, s_t04, repo)
        fut_t06 = ex.submit(_run_track, s_t06, repo)
        rc04, d04, err04 = fut_t04.result()
        rc06, d06, err06 = fut_t06.result()

    if rc04 != 0 or d04.get("status") != "PASS":
        errors.append(f"w83_t04 failed rc={rc04} status={d04.get('status')} stderr={err04}")

    c06 = d06.get("checks", {})
    t06_failed = [k for k, v in c06.items() if not v]
    t06_only_head_diff = (
        d06.get("errors") == []
        and d06.get("repo_head") == W86_HEAD
        and t06_failed == ["repo_head_matched"]
    )
    t06_math_ok = (rc06 == 0 and d06.get("status") == "PASS") or t06_only_head_diff
    if not t06_math_ok:
        errors.append(f"w83_t06 failed rc={rc06} status={d06.get('status')} failed_checks={t06_failed} stderr={err06}")

    c04 = d04.get("checks", {})

    w4_bezout_ok = (
        d04.get("strata_completely_factored") == 56
        and d04.get("bezout_identities_verified") == 116
        and d04.get("max_resultant_gcd_bits") == 785
        and d04.get("max_bezout_cgcd_bits") == 302
        and d04.get("exceptional_proper_primes_total") == 201
        and d04.get("exceptional_proper_primes_unique") == 106
        and d04.get("w4_consistent_exceptions_total") == 118
        and d04.get("w4_consistent_exceptions_q_le_307") == 42
        and d04.get("w4_consistent_exceptions_q_gt_307") == 76
        and d04.get("w4_w6_eliminated_total") == 110
        and d04.get("w4_w6_remaining_total") == 8
        and c04.get("dedup_8_vs_176_exact") is True
    )
    if not w4_bezout_ok:
        errors.append("W4 Bezout/census verification failed")

    roots78 = d04.get("specialization_78_partition", {})
    exc8 = d04.get("exceptions_8_partition", {})
    roots_ok = (
        c04.get("roots_78_partition_74_4_0") is True
        and c04.get("roots_78_zero_v2_and_singular_w8_closed") is True
        and c04.get("roots_78_rank2_covers_verified") is True
        and d04.get("ledgers_explicitly_separated") is True
    )
    exc_ok = (
        c04.get("exceptions_8_partition_4_4_0") is True
        and c04.get("exceptions_8_zero_v2_closed") is True
        and c04.get("all_8_local_covers_verified") is True
    )
    if not roots_ok:
        errors.append("78 roots 74/4/0 ledger check failed")
    if not exc_ok:
        errors.append("8 exceptions 4/4/0 ledger check failed")

    t03_cert = d06.get("t03_cert_verification", {})
    counts06 = d06.get("counts", {})
    canon_ok = (
        c06.get("t03_canonical_pass") is True
        and c06.get("t03_cert_tree_57_92_117") is True
        and c06.get("t04_canonical_pass") is True
    )
    char0_ok = (
        c06.get("strata_counts_63_eq_56_6_1_and_4_rank2") is True
        and c06.get("char0_w7_w8_eliminations_verified") is True
        and c06.get("only_survivor_is_8_11_13_4_m_neg1") is True
        and c06.get("integer_cover_witness_88_pairs_verified") is True
        and c06.get("char0_scope_explicitly_v2nonzero_and_separate") is True
    )
    if not canon_ok:
        errors.append("Canonical v_2=0, v_3!=0 verification failed")
    if not char0_ok:
        errors.append("Char-0 62/63 / M_2 verification failed")

    cand = sorted(base.joinpath("wave83", "review", "canonical").glob("*.json"))
    m2_summary = {
        "generic_rank2_shapes": d06.get("generic_rank2_shapes"),
        "t06_counts": counts06,
        "canonical_review_files": [p.name for p in cand],
    }
    m2_ok = (
        c06.get("strata_counts_63_eq_56_6_1_and_4_rank2") is True
        and len(d06.get("generic_rank2_shapes", [])) == 4
    )
    if not m2_ok:
        errors.append("4 rank-2 shapes check failed")

    elapsed_ms = (time.monotonic_ns() - t0) // 1_000_000
    status = "PASS" if not errors and not skipped else "FAIL"

    checks = {
        "ast_0_0_0": ast_ok,
        "w4_bezout_785_to_302_and_census_verified": w4_bezout_ok,
        "dedup_8_subset_176_verified": bool(c04.get("dedup_8_vs_176_exact")),
        "roots_78_74_4_0_and_2_singular_w8_verified": roots_ok,
        "exceptions_8_4_4_0_and_8_covers_verified": exc_ok,
        "canonical_v2_0_v3_nz_92_117_verified": canon_ok,
        "char0_62_63_m_neg1_88_verified": char0_ok,
        "m2_4_rank2_shapes_verified": m2_ok,
        "w83_t04_and_t06_math_pass_at_w86_head": rc04 == 0 and t06_math_ok,
    }

    report = {
        "track": "T05",
        "status": status,
        "elapsed_ms": elapsed_ms,
        "ast_eol": ast_info,
        "checks": checks,
        "w83_t06_head_note": (
            f"w83_t06 pins {W83_BASELINE}; live repo at W86 head {W86_HEAD}; only repo_head_matched differed"
            if t06_only_head_diff
            else "exact"
        ),
        "w4_bezout": {
            "strata_completely_factored": d04.get("strata_completely_factored"),
            "bezout_identities_verified": d04.get("bezout_identities_verified"),
            "max_resultant_gcd_bits": d04.get("max_resultant_gcd_bits"),
            "max_bezout_cgcd_bits": d04.get("max_bezout_cgcd_bits"),
            "exceptional_proper_primes_total": d04.get("exceptional_proper_primes_total"),
            "exceptional_proper_primes_unique": d04.get("exceptional_proper_primes_unique"),
            "w4_consistent_exceptions_total": d04.get("w4_consistent_exceptions_total"),
            "w4_consistent_exceptions_q_le_307": d04.get("w4_consistent_exceptions_q_le_307"),
            "w4_consistent_exceptions_q_gt_307": d04.get("w4_consistent_exceptions_q_gt_307"),
            "w4_w6_eliminated_total": d04.get("w4_w6_eliminated_total"),
            "w4_w6_remaining_total": d04.get("w4_w6_remaining_total"),
            "dedup_8_vs_176": d04.get("dedup_8_vs_176"),
        },
        "ledgers_separated": {
            "specialization_78_partition": roots78,
            "exceptions_8_partition": exc8,
        },
        "canonical_and_char0": {
            "t03_cert_verification": t03_cert,
            "counts": counts06,
            "branch_scope": d06.get("branch_scope"),
            "integer_cover_witness": d06.get("integer_cover_witness"),
            "m2_summary": m2_summary,
        },
        "subprocess_elapsed_ms": {
            "w83_t04_ms": d04.get("runtime_ms"),
            "w83_t06_ms": d06.get("elapsed_ms"),
        },
        "errors": errors,
        "skipped": skipped,
    }
    Path(args.out).write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return 0 if status == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
