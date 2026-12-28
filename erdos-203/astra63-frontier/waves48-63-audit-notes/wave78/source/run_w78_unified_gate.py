#!/usr/bin/env python3
"""Wave 78 Unified Release Gate (Single Shared Production Validator).

Imports w78_gate_validator directly — the exact same module self-tested by
w78_t09_gate_selftest.py (zero duplicate validator logic).
Runs ALL 9 Wave 78 tracks (T01..T09) live with python3 -B -O and enforces:
  - AST 0/0/0 (0 floats, 0 asserts, 0 ast.Div) and LF-only across all .py files
  - Strict stdout-only single JSON line validation via w78_gate_validator
  - Release-mode contract with skipped == [] and required live flags
"""
import concurrent.futures
import json
import os
import pathlib
import subprocess
import sys
import time

import w78_gate_validator as gv

EXPECTED_TRACKS = gv.EXPECTED_TRACKS

TRACK_SPECS = [
    ("T03", "w78_t03_m2_repaired_and_m_neg1_lift.py", []),
    ("T07", "w78_t07_s19_public_batch_gmp.py", ["--count", "25"]),
    ("T01", "w78_t01_h3_resultant_subbranch_b.py", []),
    ("T08", "w78_t08_residual_primality_audit.py", []),
    ("T05", "w78_t05_q17_q19_replacement_and_b1_b5.py", []),
    ("T02", "w78_t02_h3_common_factors_and_m3.py", []),
    ("T04", "w78_t04_projection_necessity_q13.py", []),
    ("T06", "w78_t06_m6_dp_and_w1024_verify.py", []),
    ("T09", "w78_t09_gate_selftest.py", []),
]

REQUIRED_W78_RELEASE_FLAGS = {
    "T07": ("--count", "25"),
}


def _run_one_track(pkg_dir, env, track_id, script_name, extra_args):
    script_path = pkg_dir.joinpath(script_name)
    if not script_path.is_file():
        raise FileNotFoundError(f"missing track script {script_name}")
    cmd = [sys.executable, "-B", "-O", str(script_path)] + list(extra_args)
    t_start = time.monotonic_ns()
    proc = subprocess.run(
        cmd,
        cwd=str(pkg_dir),
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    t_ms = (time.monotonic_ns() - t_start) // 1_000_000
    rec = gv.validate_track_result(
        expected_track=track_id,
        returncode=proc.returncode,
        stdout_text=proc.stdout,
        stderr_text=proc.stderr,
        require_empty_skipped=True,
    )
    return track_id, cmd, {
        "script": script_name,
        "status": rec["status"],
        "checks_passed": len(rec["checks"]),
        "elapsed_ms": t_ms,
    }


def main():
    t0 = time.monotonic_ns()
    pkg_dir = pathlib.Path(__file__).resolve().parent
    repo_dir = pathlib.Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w78")).resolve()
    if not repo_dir.is_dir():
        raise SystemExit(f"FATAL: ERDOS_REPO_DIR not found: {repo_dir}")

    ast_reports = {}
    for py_file in sorted(pkg_dir.glob("*.py")):
        ast_reports[py_file.name] = gv.validate_ast_invariants(py_file)

    env = dict(os.environ)
    env["ERDOS_REPO_DIR"] = str(repo_dir)
    env["PYTHONDONTWRITEBYTECODE"] = "1"

    cmd_map = {}
    track_summaries = {}
    errors = []

    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        future_map = {
            pool.submit(_run_one_track, pkg_dir, env, tid, sname, args): tid
            for tid, sname, args in TRACK_SPECS
        }
        for fut in concurrent.futures.as_completed(future_map):
            tid = future_map[fut]
            try:
                track_id, cmd, info = fut.result()
            except Exception as exc:
                errors.append(f"{tid}:{exc}")
                raise SystemExit(f"GATE_FAIL:{tid}:{exc}") from exc
            cmd_map[track_id] = cmd
            track_summaries[track_id] = info

    executed_tracks = sorted(track_summaries.keys())
    gv.validate_release_mode_contract(
        executed_tracks=executed_tracks,
        skipped=[],
        expected_tracks=EXPECTED_TRACKS,
        cmd_map=cmd_map,
        required_flags_map=REQUIRED_W78_RELEASE_FLAGS,
    )

    total_ms = (time.monotonic_ns() - t0) // 1_000_000
    summary = {
        "gate_label": "W78_UNIFIED_GATE_RELEASE_ALL_TRACKS",
        "status": "PASS",
        "validator_module": pathlib.Path(gv.__file__).name,
        "executed_tracks": executed_tracks,
        "skipped": [],
        "errors": errors,
        "ast_checked_files": len(ast_reports),
        "ast_all_0_0_0": True,
        "tracks": {k: track_summaries[k] for k in executed_tracks},
        "total_elapsed_ms": total_ms,
    }
    print(json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
