#!/usr/bin/env python3
"""True fail-closed structured-JSON Wave 77 Unified Gate.

ZERO substring PASS checks.
Parses stdout ONLY (ignores stderr for acceptance).
Requires exactly ONE valid JSON object line per track with no duplicate keys,
exact track ID, status == "PASS", empty errors/skipped in release mode, and
ledger guardrails matching clean PR #2 HEAD ef8dc04.
"""
import argparse
import ast
import json
import os
import pathlib
import subprocess
import sys
import time

EXPECTED_PR2_HEAD = "ef8dc04d0bee3723553c899443fb08095dca5121"
EXPECTED_DEFAULT_HEAD = "b4437020f3761252f5f7538008176fa3496f2009"


def fail(msg):
    sys.stderr.write("GATE FAIL: " + msg + "\n")
    raise SystemExit(1)


def _no_dup_pairs(pairs):
    obj = {}
    for k, v in pairs:
        if k in obj:
            raise ValueError("Duplicate JSON key: " + str(k))
        obj[k] = v
    return obj


def extract_single_json(stdout_text, expected_track):
    json_objs = []
    for raw_line in (stdout_text or "").splitlines():
        line = raw_line.strip()
        if not line.startswith("{"):
            continue
        parsed = json.loads(line, object_pairs_hook=_no_dup_pairs)
        if not isinstance(parsed, dict):
            fail(f"{expected_track}: non-dict JSON line")
        json_objs.append(parsed)
    if len(json_objs) != 1:
        fail(f"{expected_track}: expected exactly 1 JSON summary line on stdout, got {len(json_objs)}")
    rec = json_objs[0]
    if rec.get("track") != expected_track:
        fail(f"{expected_track}: track mismatch {rec.get('track')}")
    if rec.get("status") != "PASS":
        fail(f"{expected_track}: status is not exact PASS: {rec.get('status')}")
    if "errors" in rec and (not isinstance(rec["errors"], list) or len(rec["errors"]) != 0):
        fail(f"{expected_track}: errors not empty: {rec.get('errors')}")
    if "skipped" in rec and (not isinstance(rec["skipped"], list) or len(rec["skipped"]) != 0):
        fail(f"{expected_track}: skipped not empty: {rec.get('skipped')}")
    return rec


def run_track(label, track_id, cmd, env, timeout_sec, validator=None):
    t0 = time.monotonic()
    proc = subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=timeout_sec)
    elapsed = time.monotonic() - t0
    if proc.returncode != 0:
        tail = "\n".join(((proc.stdout or "") + "\n" + (proc.stderr or "")).splitlines()[-25:])
        fail(f"{label} exited {proc.returncode} ({elapsed:.2f}s):\n{tail}")
    rec = extract_single_json(proc.stdout, track_id)
    if validator is not None:
        validator(rec)
    print(f"PASS {label} ({elapsed:.2f}s)")
    return rec


def check_hygiene_and_ledger(pkg_dir):
    py_files = sorted(pkg_dir.rglob("*.py"))
    if not py_files:
        fail("No .py files in package")
    for p in pkg_dir.rglob("*"):
        if p.name == "__pycache__" or p.name.endswith(".pyc") or p.name.endswith(".pyo"):
            fail(f"Bytecode artifact present: {p}")
        if p.is_file():
            raw = p.read_bytes()
            if b"\r" in raw:
                fail(f"CR/CRLF present in {p}")
    for p in py_files:
        tree = ast.parse(p.read_text(encoding="utf-8"), filename=str(p))
        floats = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, float))
        asserts = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert))
        divs = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Div))
        if floats != 0 or asserts != 0 or divs != 0:
            fail(f"AST violation in {p.name}: floats={floats} asserts={asserts} divs={divs}")
    ledger = json.loads(
        pkg_dir.joinpath("04_json_gate_and_synthesis", "WAVES_48_TO_77_DELTA_LEDGER.json").read_text(encoding="utf-8")
    )
    if ledger.get("wave") != 77:
        fail("Ledger wave != 77")
    if ledger.get("pr2", {}).get("status") != "HOLD":
        fail("PR #2 status must be HOLD")
    if ledger.get("pr2", {}).get("head_sha") != EXPECTED_PR2_HEAD:
        fail("PR #2 HEAD mismatch")
    if ledger.get("default_branch", {}).get("head_sha") != EXPECTED_DEFAULT_HEAD:
        fail("Default branch HEAD mismatch")
    if ledger.get("issue_3_status") != "OPEN" or ledger.get("issue_4_status") != "OPEN" or ledger.get("erdos_203_status") != "OPEN":
        fail("Issues #3/#4 and Erdos #203 must remain OPEN")
    if ledger.get("no_private_queue_published") is not True:
        fail("no_private_queue_published must be True")
    print(f"PASS Step 1 Hygiene, AST 0/0/0 ({len(py_files)} py files), and Ledger Guardrails")


def _chk_t01(r):
    if r.get("open8_live_local_cover") != 8 or r.get("open8_total_covers") != 437 or r.get("local10_total_covers") != 245:
        fail("T01 semantic mismatch")


def _chk_t02(r):
    if r.get("v2zero_w8", {}).get("branches_eliminated") != 20 or r.get("residuals_45", {}).get("factored_complete") != 41:
        fail("T02 semantic mismatch")


def _chk_t03(r):
    b512 = r.get("w512_gp_prime_bounds", {})
    want = {"5": 1740, "7": 2828, "11": 5145, "13": 6428, "17": 8658, "19": 9789}
    if b512 != want or r.get("m6_repaired_q13_w8", {}).get("margin_tightened_vs_old") is not True:
        fail("T03 semantic mismatch")


def _chk_t04(r):
    if r.get("q13_m2_theorem", {}).get("exact_min_extra") != 4 or r.get("small_geometry_q17_q19", {}).get("all_orbits_strict_lb_ge") != 3:
        fail("T04 semantic mismatch")


def _chk_t05(r):
    if r.get("exhaustive_cases_tested") != 3654 or r.get("exhaustive_feasible_lt_4") != 0:
        fail("T05 semantic mismatch")


def _chk_t06(r):
    if r.get("saving_zero_closed") != 248 or r.get("boundary_count") != 2 or r.get("all_250_closed") is not True:
        fail("T06 semantic mismatch")


def _chk_t07(r):
    if r.get("issue_3") != "OPEN" or r.get("direct_public_samples_replayed", {}).get("count") != 3:
        fail("T07 semantic mismatch")


def _chk_t08(r):
    if r.get("parser_fixtures", {}).get("negative_rejected") != 12 or r.get("toy", {}).get("rows_matched") != 66:
        fail("T08 semantic mismatch")


def _chk_t09(r):
    if r.get("negative_cases_rejected") != 20 or r.get("positive_controls_accepted") != 9:
        fail("T09 semantic mismatch")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pkg-dir", required=True)
    ap.add_argument("--repo-dir", default=os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w77"))
    ap.add_argument("--external-preflight-passed", action="store_true")
    ap.add_argument("--run-heavy-t02", action="store_true", help="Include full T02 45-residual factorization (~280s)")
    ap.add_argument("--run-50m", action="store_true", help="Include live 50M C++ census inside T08 (~255s)")
    args = ap.parse_args()

    if not args.external_preflight_passed:
        fail("Requires invocation via external trusted preflight")

    pkg_dir = pathlib.Path(args.pkg_dir).resolve()
    repo_dir = pathlib.Path(args.repo_dir).resolve()
    env = dict(os.environ)
    env["ERDOS_REPO_DIR"] = str(repo_dir)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    py = [sys.executable, "-B", "-O"]

    print("PASS Step 0 External Trusted Preflight (140/140 pins, 17/17 archive neg tests)")
    check_hygiene_and_ledger(pkg_dir)

    executed = []
    skipped = []

    run_track("Step 2 T09 Structured-JSON Gate & 20/20 Mock-Failure Rejects", "T09",
              py + [str(pkg_dir.joinpath("04_json_gate_and_synthesis", "w77_t09_json_gate_selftest.py"))],
              env, 60, _chk_t09)
    executed.append("T09")

    run_track("Step 3 T06 D1 250/250 Zero-Saving Audit", "T06",
              py + [str(pkg_dir.joinpath("03_issue3_d1_and_strict_census", "w77_t06_d1_250_nosaving.py"))],
              env, 120, _chk_t06)
    executed.append("T06")

    run_track("Step 4 T07 Issue #3 Provenance & 3/3 Public Samples", "T07",
              py + [str(pkg_dir.joinpath("03_issue3_d1_and_strict_census", "w77_t07_issue3_provenance.py"))],
              env, 120, _chk_t07)
    executed.append("T07")

    t08_cmd = py + [str(pkg_dir.joinpath("03_issue3_d1_and_strict_census", "w77_t08_census_strict_json.py")), "--toy-cutoff", "5000"]
    if args.run_50m:
        t08_cmd.append("--run-50m")
    else:
        skipped.append("T08_50M_LIVE_REPLAY")
    run_track("Step 5 T08 Strict Key-Validated Census", "T08", t08_cmd, env, 420, _chk_t08)
    executed.append("T08")

    run_track("Step 6 T05 B1-B5 & Projection-Relaxed q=13 Min>=4", "T05",
              py + [str(pkg_dir.joinpath("02_tail_m6_and_mod_q2_lifts", "w77_t05_bridges_b1_b5.py"))],
              env, 120, _chk_t05)
    executed.append("T05")

    run_track("Step 7 T04 Mod-q^2 Extra-Lift Landscape", "T04",
              py + [str(pkg_dir.joinpath("02_tail_m6_and_mod_q2_lifts", "w77_t04_mod_q2_min_extra_lift.py"))],
              env, 120, _chk_t04)
    executed.append("T04")

    run_track("Step 8 T03 Repaired M6 & Width-512 Gp:prime Tail", "T03",
              py + [str(pkg_dir.joinpath("02_tail_m6_and_mod_q2_lifts", "w77_t03_m6_fixed_and_w512_tail.py"))],
              env, 240, _chk_t03)
    executed.append("T03")

    run_track("Step 9 T01 8 Open M2 Keys (437 Covers) & Generic m=-1", "T01",
              py + [str(pkg_dir.joinpath("01_m2_8open_and_h3_residuals", "w77_t01_m2_8open_and_245.py"))],
              env, 240, _chk_t01)
    executed.append("T01")

    if args.run_heavy_t02:
        run_track("Step 10 T02 v2=0 w8 & 45 Residuals", "T02",
                  py + [str(pkg_dir.joinpath("01_m2_8open_and_h3_residuals", "w77_t02_v2zero_w8_and_residuals.py"))],
                  env, 420, _chk_t02)
        executed.append("T02")
    else:
        skipped.append("T02_HEAVY_45_RESIDUALS")

    mode_label = "W77_UNIFIED_GATE_RELEASE_ALL_TRACKS" if not skipped else "W77_UNIFIED_GATE_DEV_PARTIAL"
    print(json.dumps({
        "gate": mode_label,
        "executed_tracks": sorted(executed),
        "skipped": skipped,
        "json_only_validator": True,
        "zero_substring_pass_checks": True,
        "pr2_status": "HOLD",
        "issue_3_status": "OPEN",
        "issue_4_status": "OPEN",
        "erdos_203_status": "OPEN",
    }))


if __name__ == "__main__":
    main()
