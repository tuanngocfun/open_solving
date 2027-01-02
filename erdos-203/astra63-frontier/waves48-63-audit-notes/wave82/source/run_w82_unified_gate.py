#!/usr/bin/env python3
"""Wave 82 Unified Gate Runner (AST 0/0/0, fail-closed, 9 tracks, max_workers=4)."""
from __future__ import annotations

import argparse
import concurrent.futures
import json
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import w82_gate_validator as gv


def run_one_track(
    track_id: str,
    script_name: str,
    repo_dir: str,
    out_dir: Path,
    timeout_s: int,
    expected_pins: int,
) -> tuple[str, dict | None, str | None, int]:
    script_path = SCRIPT_DIR.joinpath(script_name)
    out_path = out_dir.joinpath(f"w82_{track_id.lower()}_out.json")
    cmd = [
        sys.executable,
        "-B",
        "-O",
        str(script_path),
        "--repo",
        repo_dir,
        "--out",
        str(out_path),
    ]
    t0 = time.monotonic_ns()
    if not script_path.is_file():
        return track_id, None, f"missing_script:{script_name}", 0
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
        return track_id, None, f"timeout_after_{timeout_s}s", elapsed_ms
    elapsed_ms = (time.monotonic_ns() - t0) // 1000000
    if proc.returncode != 0:
        return track_id, None, f"nonzero_exit:{proc.returncode}:{proc.stderr.strip()[:120]}", elapsed_ms
    if not out_path.is_file():
        return track_id, None, f"missing_output_json:{out_path.name}", elapsed_ms
    try:
        payload_text = out_path.read_text(encoding="utf-8")
        # T06 invokes legacy w81_t04 (SymPy) which may emit benign deprecation text on stderr.
        allow_err = track_id == "T06"
        record = gv.validate_track_result(
            track_id,
            proc.returncode,
            payload_text,
            proc.stderr,
            require_empty_skipped=True,
            require_semantic_contract=True,
            allow_stderr=allow_err,
            expected_pins=expected_pins,
        )
        return track_id, record, None, elapsed_ms
    except gv.GateValidationError as exc:
        return track_id, None, str(exc), elapsed_ms


def main() -> int:
    parser = argparse.ArgumentParser(description="Wave 82 Unified Gate Runner")
    parser.add_argument("--repo", required=True)
    parser.add_argument("--out", default="")
    parser.add_argument("--timeout", type=int, default=180)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--expected-pins", type=int, default=gv.DEFAULT_EXPECTED_PINS)
    args = parser.parse_args()

    t0 = time.monotonic_ns()
    repo = Path(args.repo).resolve()
    head_proc = subprocess.run(
        ["git", "-C", str(repo), "rev-parse", "HEAD"],
        capture_output=True,
        text=True,
    )
    repo_head = head_proc.stdout.strip()

    tracks_out = {}
    errors = []
    timings_ms = {}

    with tempfile.TemporaryDirectory(prefix="w82_gate_") as tmp_s:
        out_dir = Path(tmp_s)
        with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
            futs = [
                pool.submit(
                    run_one_track,
                    tid,
                    gv.EXPECTED_SCRIPTS[tid],
                    str(repo),
                    out_dir,
                    args.timeout,
                    args.expected_pins,
                )
                for tid in gv.EXPECTED_TRACKS
            ]
            for fut in concurrent.futures.as_completed(futs):
                tid, rec, err, ms = fut.result()
                timings_ms[tid] = ms
                if err is not None or rec is None:
                    errors.append(f"{tid}:{err}")
                else:
                    tracks_out[tid] = rec

    ordered_tracks = {tid: tracks_out[tid] for tid in gv.EXPECTED_TRACKS if tid in tracks_out}
    total_checks = sum(len(rec.get("checks", {})) for rec in ordered_tracks.values())
    passed_count = len(ordered_tracks)
    head_ok = repo_head == gv.EXPECTED_HEAD_DEFAULT
    if not head_ok:
        errors.append(f"repo_head_mismatch:expected={gv.EXPECTED_HEAD_DEFAULT},got={repo_head}")

    status = "PASS" if (passed_count == len(gv.EXPECTED_TRACKS) and len(errors) == 0) else "FAIL"
    elapsed_ms = (time.monotonic_ns() - t0) // 1000000

    result = {
        "status": status,
        "gate_label": gv.EXPECTED_GATE_LABEL,
        "repo_head": repo_head,
        "executed_tracks": list(ordered_tracks.keys()),
        "tracks_passed": passed_count,
        "tracks_total": len(gv.EXPECTED_TRACKS),
        "total_checks_passed": total_checks,
        "timings_ms": {tid: timings_ms.get(tid, 0) for tid in gv.EXPECTED_TRACKS},
        "elapsed_ms": elapsed_ms,
        "errors": sorted(errors),
        "tracks": ordered_tracks,
    }
    text = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.out:
        Path(args.out).write_text(text, encoding="utf-8")
    else:
        sys.stdout.write(text)
    return 0 if status == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
