#!/usr/bin/env python3
"""Wave 105 Master Regression Harness (Erdos Problem #203).

Runs all 10 Wave 105 tracks end-to-end with exact child Python flag propagation
(-B / -BO), zero hardcoded temporary/workspace paths, zero asserts, zero bare
excepts, and zero Python 3.12+ SyntaxWarnings.
"""

from __future__ import annotations

import argparse
import json
import os
import pathlib
import subprocess
import sys
import tempfile
import time
from typing import Any


def child_python_cmd() -> list[str]:
    flags = "-"
    if sys.flags.dont_write_bytecode:
        flags += "B"
    if sys.flags.optimize >= 2:
        flags += "OO"
    elif sys.flags.optimize == 1:
        flags += "O"
    cmd = [sys.executable]
    if flags != "-":
        cmd.append(flags)
    return cmd


def run_step(
    name: str,
    cmd: list[str],
    cwd: pathlib.Path,
    expected_rc: int = 0,
    timeout_sec: int = 240,
) -> dict[str, Any]:
    t0 = time.monotonic()
    proc = subprocess.run(
        cmd,
        cwd=str(cwd),
        capture_output=True,
        text=True,
        timeout=timeout_sec,
    )
    dt = round(time.monotonic() - t0, 3)
    ok = proc.returncode == expected_rc
    return {
        "name": name,
        "ok": ok,
        "rc": proc.returncode,
        "expected_rc": expected_rc,
        "elapsed_sec": dt,
        "stdout_tail": proc.stdout[-400:],
        "stderr_tail": proc.stderr[-400:],
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Wave 105 Master Regression Harness")
    parser.add_argument("--pkg-dir", default=None, help="Package directory (default: script dir)")
    parser.add_argument("--out", default=None, help="Optional JSON report output path")
    args = parser.parse_args(argv)

    pkg_dir = pathlib.Path(args.pkg_dir).resolve() if args.pkg_dir else pathlib.Path(__file__).resolve().parent
    py = child_python_cmd()
    steps: list[dict[str, Any]] = []
    t_start = time.monotonic()

    with tempfile.TemporaryDirectory(prefix="w105_reg_") as td:
        tmp = pathlib.Path(td)
        gcd_bin = tmp / "w103_exact_gcd_verifier"
        fan_bin = tmp / "w103_fast_fan_engine"

        # Compile C++17+GMP dual-mode verifiers
        steps.append(run_step(
            "compile_w103_gcd",
            ["g++", "-O3", "-std=c++17", str(pkg_dir / "w103_exact_gcd_verifier.cpp"), "-o", str(gcd_bin), "-lgmp"],
            cwd=pkg_dir,
        ))
        steps.append(run_step(
            "compile_w103_fan",
            ["g++", "-O3", "-std=c++17", str(pkg_dir / "w103_fast_fan_engine.cpp"), "-o", str(fan_bin), "-lgmp"],
            cwd=pkg_dir,
        ))

        # Track 1a: Dual-mode 32/32 W102 C++/Python parity
        steps.append(run_step(
            "track1_dual_32_w102",
            py + [
                str(pkg_dir / "w105_proof_carrying_receipt_gate.py"),
                "--mode", "dual",
                str(pkg_dir / "w102_beyond_ge100_hard_certificates.json"),
                "--gcd-bin", str(gcd_bin),
                "--fan-bin", str(fan_bin),
                "--out", str(tmp / "t1_dual.json"),
            ],
            cwd=pkg_dir,
        ))

        # Track 1b: Receipt-mode 12/12 fixtures (positive + fail-closed negative)
        receipt_cases = [
            ("cs_1x1_all_valid.json", 0),
            ("cs_1x1_nonempty_valid.json", 0),
            ("cs_1x1_convention_mismatch.json", 1),
            ("codex_b7_exhaustive_valid.json", 0),
            ("codex_b7_witness_q17_valid.json", 0),
            ("false_witness_cert.json", 1),
            ("refutation_not_strict.json", 1),
            ("refutation_strict_valid.json", 0),
            ("missing_manifest_sha256.json", 1),
            ("missing_support.json", 1),
            ("missing_center_convention.json", 1),
            ("invalid_k_premise.json", 1),
        ]
        for fname, exp_rc in receipt_cases:
            steps.append(run_step(
                f"track1_receipt_{fname}",
                py + [
                    str(pkg_dir / "w105_proof_carrying_receipt_gate.py"),
                    "--mode", "receipt",
                    str(pkg_dir / "fixtures_receipt" / fname),
                ],
                cwd=pkg_dir,
                expected_rc=exp_rc,
            ))

        # Track 2: Cutoff-free receipt verifier (5,170 heavy primes, 16/16 witnesses, 46/74/62/74)
        steps.append(run_step(
            "track2_cutoff_free_receipt",
            py + [
                str(pkg_dir / "w105_cutoff_free_receipt_verifier.py"),
                "--heavy-tsv", str(pkg_dir / "w105_heavy_weights.tsv"),
                "--witnesses", str(pkg_dir / "w105_cutoff_free_witnesses.json"),
                "--out", str(tmp / "t2_receipt.json"),
            ],
            cwd=pkg_dir,
        ))

        # Track 3: True reciprocal A/B H3 bridge
        steps.append(run_step(
            "track3_h3_reciprocal_bridge",
            py + [
                str(pkg_dir / "w105_h3_true_reciprocal_bridge.py"),
                "--out", str(tmp / "t3_bridge.json"),
            ],
            cwd=pkg_dir,
        ))

        # Track 4: Conditional r=1 theorem & sole survivor N=10, p=11
        steps.append(run_step(
            "track4_h3_r1_survivor",
            py + [
                str(pkg_dir / "w105_h3_r1_theorem_and_survivor.py"),
                "--out", str(tmp / "t4_r1.json"),
            ],
            cwd=pkg_dir,
        ))

        # Track 5a: Full 48/48 H3 fail-closed v3 replay
        steps.append(run_step(
            "track5_h3_all48_replay",
            py + [
                str(pkg_dir / "w105_h3_all48_failclosed_v3.py"),
                "--all",
                "--pinned-support", str(pkg_dir / "w104_h3_pinned_support_48.json"),
                "--no-external-factor",
                "--out", str(tmp / "t5_all48.json"),
            ],
            cwd=pkg_dir,
        ))

        # Track 5b: Negative fail-closed selection tests (0-row, out-of-range, duplicate, reversed)
        for tag, extra_args in [
            ("empty_indices", ["--indices", ""]),
            ("oor_99", ["--indices", "99"]),
            ("dup_1_1", ["--indices", "1,1"]),
            ("rev_range", ["--range", "10", "5"]),
        ]:
            steps.append(run_step(
                f"track5_h3_neg_{tag}",
                py + [str(pkg_dir / "w105_h3_all48_failclosed_v3.py")] + extra_args,
                cwd=pkg_dir,
                expected_rc=1,
            ))

        # Track 6: Fast C++17+GMP Joint-Order Census & 5M B=4731 engine
        joint_bin = tmp / "w105_joint_order_engine"
        steps.append(run_step(
            "compile_w105_joint_order",
            ["g++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-Werror",
             str(pkg_dir / "w105_joint_order_engine.cpp"), "-o", str(joint_bin), "-lgmp"],
            cwd=pkg_dir,
        ))
        steps.append(run_step(
            "track6_joint_order_cpp",
            py + [
                str(pkg_dir / "w105_joint_order_audit.py"),
                "--engine", str(joint_bin),
                "--tsv", str(pkg_dir / "w103_ultra_hp19_pool_5m.tsv"),
                "--output", str(tmp / "t6_joint.json"),
            ],
            cwd=pkg_dir,
        ))

        # Track 7: CRT-Primary & Exact Quotient-Grid Density Projection
        steps.append(run_step(
            "track7_crt_density",
            py + [
                str(pkg_dir / "w105_crt_primary_density_audit.py"),
                "--tsv", str(pkg_dir / "w103_ultra_hp19_pool_5m.tsv"),
                "--out", str(tmp / "t7_crt.json"),
            ],
            cwd=pkg_dir,
        ))

        # Track 8: Lean 4.19.0 static verification (check file exists & zero forbidden tokens)
        lean_path = pkg_dir / "W105ReceiptAndTopK.lean"
        lean_src = lean_path.read_text(encoding="utf-8") if lean_path.is_file() else ""
        t8_ok = (
            lean_path.is_file()
            and "namespace W105ReceiptSoundness" in lean_src
            and "witness_gt_refutes_upper_bound" in lean_src
            and "witness_le_insufficient_for_upper_bound" in lean_src
            and "pointwise_inferior_prefix_preserves_global_max" in lean_src
            and "import Mathlib" not in lean_src
        )
        steps.append({
            "name": "track8_lean4_static_check",
            "ok": t8_ok,
            "rc": 0 if t8_ok else 1,
            "expected_rc": 0,
            "elapsed_sec": 0.0,
            "note": "External kernel compile requires Lean v4.19.0 (lake env lean W105ReceiptAndTopK.lean)",
        })

        # Track 9: Provenance Manifest v9 (10 checkpoints + MANIFEST_SHA256.json + 0 SyntaxWarning)
        steps.append(run_step(
            "track9_provenance_v9",
            py + [
                str(pkg_dir / "w105_provenance_manifest_v9.py"),
                "--pkg-dir", str(pkg_dir),
                "--out", str(tmp / "t9_prov.json"),
            ],
            cwd=pkg_dir,
        ))

        # Track 10: Red-Team Gate v5 (10/10 live mutations MUT-77..MUT-86)
        steps.append(run_step(
            "track10_redteam_v5",
            py + [
                str(pkg_dir / "w105_redteam_gate_v5.py"),
                "--out", str(tmp / "t10_rt.json"),
            ],
            cwd=pkg_dir,
        ))

    passed = sum(1 for s in steps if s["ok"])
    total = len(steps)
    report = {
        "schema_version": "w105_master_regression_v1",
        "wave105_status": "CANDIDATE_WAVE105_PENDING_CODEX_AUDIT",
        "python_flags": {
            "dont_write_bytecode": bool(sys.flags.dont_write_bytecode),
            "optimize": int(sys.flags.optimize),
        },
        "passed": passed,
        "total": total,
        "all_passed": passed == total,
        "total_elapsed_sec": round(time.monotonic() - t_start, 3),
        "governance": {
            "Erdos_203": "OPEN",
            "PR_2": "DRAFT/HOLD",
            "Issue_3": "OPEN",
            "Issue_4": "OPEN",
            "ratified_ge100": 557,
            "ratified_beyond_ge100": 32,
        },
        "steps": steps,
    }
    text = json.dumps(report, indent=2) + "\n"
    if args.out:
        pathlib.Path(args.out).write_text(text, encoding="utf-8")
    sys.stdout.write(text)
    return 0 if passed == total else 1


if __name__ == "__main__":
    raise SystemExit(main())
