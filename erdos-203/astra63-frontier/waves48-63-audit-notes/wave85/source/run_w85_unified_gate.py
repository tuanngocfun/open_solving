"""Wave 85 unified 9-track gate runner (AST 0/0/0, timeout=600s, full stderr retention)."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import os
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import w85_gate_validator as gv

TRACK_SCRIPTS = (
    ("T01", "w85_t01_ge100_batch10_r21_30.py"),
    ("T02", "w85_t02_expanded_overlap_and_blocks.py"),
    ("T03", "w85_t03_mixed_fiber_and_integer_offset_pilot.py"),
    ("T04", "w85_t04_delayed_tilt_ap_and_regressions.py"),
    ("T05", "w85_t05_roots_74_4_0_and_canonical.py"),
    ("T06", "w85_t06_provenance_and_w84_manifests.py"),
    ("T07", "w85_t07_certs_schema_and_governance.py"),
    ("T08", "w85_t08_gate_selftest.py"),
    ("T09", "w85_t09_cross_track_reconciler.py"),
)


def _run_one(tid, script_name, src_dir, repo, out_dir, timeout_s):
    t0 = time.monotonic()
    script_path = os.path.join(src_dir, script_name)
    out_json = os.path.join(out_dir, "w85_" + tid.lower() + "_live.json")
    cmd = [sys.executable, "-B", "-O", script_path, "--repo", repo, "--out", out_json]
    if tid in ("T08", "T09"):
        cmd.extend(["--live-dir", out_dir])
    if tid == "T09":
        pins_candidate = os.path.join(src_dir, "w85_pins_cache.json")
        if os.path.isfile(pins_candidate):
            cmd.extend(["--pins-cache", pins_candidate])
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout_s, check=False)
        rc = proc.returncode
        stdout_tail = proc.stdout[-4000:] if proc.stdout else ""
        stderr_tail = proc.stderr[-4000:] if proc.stderr else ""
        timed_out = False
    except subprocess.TimeoutExpired as exc:
        rc = -9
        stdout_tail = (exc.stdout or "")[-4000:] if isinstance(exc.stdout, str) else ""
        stderr_tail = "TIMEOUT after " + str(timeout_s) + "s"
        timed_out = True
    elapsed_ms = int((time.monotonic() - t0) * 1000)
    val_errs = []
    doc_status = "MISSING"
    if os.path.isfile(out_json):
        try:
            with open(out_json, "r", encoding="utf-8") as fh:
                doc = json.load(fh)
            doc_status = str(doc.get("status", "UNKNOWN"))
            val_errs = gv.validate_track(tid, doc)
        except Exception as exc:
            val_errs = ["json_load_error: " + str(exc)]
    else:
        val_errs = ["output_json_missing: " + out_json]
    ok = (rc == 0) and (not timed_out) and (doc_status == "PASS") and (len(val_errs) == 0)
    entry = {
        "track": tid,
        "script": script_name,
        "rc": rc,
        "timed_out": timed_out,
        "status": "PASS" if ok else "FAIL",
        "doc_status": doc_status,
        "elapsed_ms": elapsed_ms,
        "validator_errors": val_errs,
    }
    if not ok:
        entry["stdout_tail"] = stdout_tail
        entry["stderr_tail"] = stderr_tail
    return tid, entry


def main():
    t0 = time.monotonic()
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", required=True)
    ap.add_argument("--src-dir", default="/tmp")
    ap.add_argument("--out-dir", default="/tmp/w85_gate_out")
    ap.add_argument("--out", default="/tmp/w85_unified_gate.json")
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--timeout", type=int, default=600)
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    results = {}

    # Phase 1: T01..T07 in parallel
    phase1 = [item for item in TRACK_SCRIPTS if item[0] not in ("T08", "T09")]
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futs = {
            pool.submit(_run_one, tid, sname, args.src_dir, args.repo, args.out_dir, args.timeout): tid
            for tid, sname in phase1
        }
        for fut in as_completed(futs):
            tid, entry = fut.result()
            results[tid] = entry

    # Phase 2: T08 and T09 (depend on T01..T07 live JSONs in out_dir)
    for tid, sname in TRACK_SCRIPTS:
        if tid in ("T08", "T09"):
            _, entry = _run_one(tid, sname, args.src_dir, args.repo, args.out_dir, args.timeout)
            results[tid] = entry

    ordered = {tid: results[tid] for tid, _ in TRACK_SCRIPTS}
    passed = sum(1 for tid, _ in TRACK_SCRIPTS if ordered[tid]["status"] == "PASS")
    failed = [tid for tid, _ in TRACK_SCRIPTS if ordered[tid]["status"] != "PASS"]

    gate_doc = {
        "gate_label": gv.EXPECTED_GATE_LABEL,
        "status": "PASS" if passed == 9 else "FAIL",
        "repo_head": gv.EXPECTED_REPO_HEAD,
        "default_branch_head": gv.EXPECTED_DEFAULT_BRANCH_HEAD,
        "workers": args.workers,
        "timeout_seconds": args.timeout,
        "elapsed_ms": int((time.monotonic() - t0) * 1000),
        "tracks_total": 9,
        "tracks_passed": passed,
        "failed_tracks": failed,
        "transitive_pins_verified": gv.EXPECTED_TRANSITIVE_PIN_COUNT if passed == 9 else 0,
        "tracks": ordered,
    }
    gate_errs = gv.validate_unified_gate(gate_doc)
    gate_doc["gate_validator_errors"] = gate_errs
    if gate_errs:
        gate_doc["status"] = "FAIL"

    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(gate_doc, fh, indent=2)

    if gate_doc["status"] != "PASS":
        sys.stderr.write("GATE FAILED: " + str(failed) + " errs=" + str(gate_errs) + "\n")
        for tid in failed:
            e = ordered[tid]
            sys.stderr.write(
                "  [" + tid + "] rc=" + str(e.get("rc"))
                + " timed_out=" + str(e.get("timed_out"))
                + " val_errs=" + str(e.get("validator_errors"))
                + " stderr=" + repr(e.get("stderr_tail", "")) + "\n"
            )
        return 1
    sys.stdout.write("GATE PASS: 9/9 tracks in " + str(gate_doc["elapsed_ms"]) + " ms\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
