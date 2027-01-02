#!/usr/bin/env python3
"""Wave 84 Unified Gate Runner (AST 0/0/0, 9/9 tracks, cross-track reconciliation)."""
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

import w84_gate_validator as gv


def run_one_track(
    tid: str,
    script_name: str,
    repo: str,
    out_dir: Path,
    timeout: int,
    expected_head: str,
    expected_pins: int,
) -> tuple:
    t0 = time.monotonic_ns()
    script_path = Path(__file__).resolve().parent.joinpath(script_name)
    out_json = out_dir.joinpath(f"{tid}.json")
    cmd = [sys.executable, "-B", "-O", str(script_path), "--repo", repo, "--out", str(out_json)]
    if tid in ("T08", "T09"):
        cmd.extend(["--expected-head", expected_head, "--expected-pins", str(expected_pins)])
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout, env=env)
    except subprocess.TimeoutExpired:
        ms = (time.monotonic_ns() - t0) // 1000000
        return (tid, None, "timeout", ms)
    ms = (time.monotonic_ns() - t0) // 1000000
    if proc.returncode != 0 or not out_json.is_file():
        return (tid, None, f"rc={proc.returncode}:{proc.stderr.strip()[:200]}", ms)
    try:
        rec = json.loads(out_json.read_text(encoding="utf-8"))
        gv.validate_track_record(
            tid,
            rec,
            require_empty_skipped=True,
            require_semantic_contract=True,
            expected_head=expected_head,
            expected_pins=expected_pins,
        )
    except (ValueError, gv.GateValidationError) as exc:
        return (tid, None, str(exc), ms)
    return (tid, rec, None, ms)


def main() -> int:
    parser = argparse.ArgumentParser(description="Wave 84 Unified Gate Runner")
    parser.add_argument("--repo", required=True)
    parser.add_argument("--out", default="")
    parser.add_argument("--timeout", type=int, default=240)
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

    with tempfile.TemporaryDirectory(prefix="w84_gate_") as tmp_s:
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
                    gv.EXPECTED_HEAD_DEFAULT,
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
    if repo_head != gv.EXPECTED_HEAD_DEFAULT:
        errors.append(f"repo_head_mismatch:expected={gv.EXPECTED_HEAD_DEFAULT},got={repo_head}")

    xtrack = {}
    if passed_count == len(gv.EXPECTED_TRACKS):
        try:
            xtrack = gv.validate_cross_track_consistency(ordered_tracks)
        except gv.GateValidationError as exc:
            errors.append(f"xtrack:{exc}")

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
        "cross_track_reconciliation": xtrack,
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
