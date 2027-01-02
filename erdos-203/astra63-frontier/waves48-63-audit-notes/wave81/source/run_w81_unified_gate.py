#!/usr/bin/env python3
"""Wave 81 Unified Gate Runner (AST 0/0/0, fail-closed, max_workers=4)."""
from __future__ import annotations

import argparse
import concurrent.futures
import json
import os
import subprocess
import sys
import time
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import w81_gate_validator as gv

EXPECTED_HEAD = "d8b90c1ecadac036fc0fdc9e2e0626ac85fd5b8e"
TRACK_ORDER = gv.EXPECTED_TRACKS


def run_one_track(track_id: str, script_name: str, repo_dir: str, timeout_s: int) -> tuple[str, list[str], dict | None, str | None, int]:
    script_path = SCRIPT_DIR.joinpath(script_name)
    cmd = [sys.executable, "-B", "-O", str(script_path)]
    t0 = time.monotonic_ns()
    if not script_path.is_file():
        return track_id, cmd, None, f"missing_script:{script_name}", 0
    env = dict(os.environ)
    env["ERDOS_REPO_DIR"] = repo_dir
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    try:
        proc = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            timeout=timeout_s,
            env=env,
        )
    except subprocess.TimeoutExpired:
        elapsed_ms = (time.monotonic_ns() - t0) // 1000000
        return track_id, cmd, None, f"timeout_after_{timeout_s}s", elapsed_ms
    elapsed_ms = (time.monotonic_ns() - t0) // 1000000
    try:
        record = gv.validate_track_result(
            track_id,
            proc.returncode,
            proc.stdout,
            proc.stderr,
            require_empty_skipped=True,
            require_semantic_contract=True,
        )
        return track_id, cmd, record, None, elapsed_ms
    except gv.GateValidationError as exc:
        return track_id, cmd, None, str(exc), elapsed_ms


def main() -> int:
    parser = argparse.ArgumentParser(description="Wave 81 Unified Gate Runner")
    parser.add_argument("--repo", default=os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w80"))
    parser.add_argument("--max-workers", type=int, default=4)
    parser.add_argument("--timeout", type=int, default=300)
    args = parser.parse_args()

    t_start = time.monotonic_ns()
    errors: list[str] = []
    ast_ok = True
    for py_path in sorted(SCRIPT_DIR.glob("*.py")):
        try:
            gv.validate_ast_invariants(py_path)
        except gv.GateValidationError as exc:
            ast_ok = False
            errors.append(str(exc))

    tracks_dict: dict[str, dict] = {}
    cmd_map: dict[str, list[str]] = {}
    elapsed_map: dict[str, int] = {}

    with concurrent.futures.ThreadPoolExecutor(max_workers=args.max_workers) as pool:
        futs = {
            pool.submit(
                run_one_track,
                tid,
                gv.EXPECTED_SCRIPTS[tid],
                args.repo,
                args.timeout,
            ): tid
            for tid in TRACK_ORDER
        }
        for fut in concurrent.futures.as_completed(futs):
            tid, cmd, record, err, ems = fut.result()
            cmd_map[tid] = cmd
            elapsed_map[tid] = ems
            if err is not None or record is None:
                errors.append(f"{tid}:{err}")
                tracks_dict[tid] = {
                    "track": tid,
                    "status": "FAIL",
                    "error": err or "unknown_error",
                    "elapsed_ms": ems,
                }
            else:
                tracks_dict[tid] = record

    executed_tracks = [tid for tid in TRACK_ORDER if tid in tracks_dict]
    skipped: list[str] = []
    try:
        gv.validate_release_mode_contract(
            executed_tracks,
            skipped,
            TRACK_ORDER,
            cmd_map,
        )
    except gv.GateValidationError as exc:
        errors.append(f"release_contract:{exc}")

    ordered_tracks = {tid: tracks_dict[tid] for tid in TRACK_ORDER}
    passed = sum(1 for tid in TRACK_ORDER if ordered_tracks[tid].get("status") == "PASS")
    all_passed = (passed == len(TRACK_ORDER) and len(errors) == 0 and ast_ok)

    gate_payload = {
        "gate_label": gv.EXPECTED_GATE_LABEL,
        "status": "PASS" if all_passed else "FAIL",
        "repo_head": EXPECTED_HEAD,
        "executed_tracks": executed_tracks,
        "skipped": skipped,
        "errors": errors,
        "total_tracks": len(TRACK_ORDER),
        "passed_tracks": passed,
        "failed_tracks": len(TRACK_ORDER) - passed,
        "ast_all_0_0_0": ast_ok,
        "semantic_contracts_enforced": True,
        "elapsed_ms": (time.monotonic_ns() - t_start) // 1000000,
        "track_elapsed_ms": {tid: elapsed_map.get(tid, 0) for tid in TRACK_ORDER},
        "tracks": ordered_tracks,
    }

    print(json.dumps(gate_payload, sort_keys=True))
    return 0 if all_passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
