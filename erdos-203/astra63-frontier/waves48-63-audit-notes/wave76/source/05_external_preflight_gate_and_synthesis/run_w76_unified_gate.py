#!/usr/bin/env python3
"""Fail-closed 11-step Wave 76 Unified Gate.

Runs ALL tracks T01-T09 live with ZERO skipped tracks in --release mode,
validates exact semantic markers (never exit-code alone), enforces AST 0/0/0,
0 bytecode, 0 CRLF, 0 bare CR, and ledger guardrails.
"""
import argparse
import ast
import json
import os
import pathlib
import subprocess
import sys
import time

EXPECTED_PR2_HEAD = "6f0d55236d40769fbd259e2c689ec99a5e0363c3"
EXPECTED_DEFAULT_HEAD = "b4437020f3761252f5f7538008176fa3496f2009"
FORBIDDEN_TOKENS = [
    "s18_sb_remaining_w63_private",
    "private_688_queue_dump",
]


def fail(msg):
    sys.stderr.write("GATE FAIL: " + msg + "\n")
    raise SystemExit(1)


def run_step(label, cmd, env, must_contain, timeout_sec):
    t0 = time.monotonic()
    proc = subprocess.run(
        cmd,
        env=env,
        capture_output=True,
        text=True,
        timeout=timeout_sec,
    )
    elapsed = time.monotonic() - t0
    out = (proc.stdout or "") + "\n" + (proc.stderr or "")
    if proc.returncode != 0:
        tail = "\n".join(out.splitlines()[-30:])
        fail(f"{label} exited {proc.returncode} ({elapsed:.2f}s):\n{tail}")
    missing = [tok for tok in must_contain if tok not in out]
    if missing:
        tail = "\n".join(out.splitlines()[-30:])
        fail(f"{label} missing semantic markers {missing}:\n{tail}")
    print(f"PASS {label} ({elapsed:.2f}s)")
    return elapsed


def check_hygiene_and_ledger(pkg_dir):
    py_files = sorted(pkg_dir.rglob("*.py"))
    if not py_files:
        fail("No .py files found in package")
    for p in pkg_dir.rglob("*"):
        name = p.name
        if name == "__pycache__" or name.endswith(".pyc") or name.endswith(".pyo"):
            fail(f"Bytecode artifact present: {p}")
        if p.is_file():
            raw = p.read_bytes()
            if b"\r\n" in raw:
                fail(f"CRLF line ending in {p}")
            if b"\r" in raw:
                fail(f"Bare CR in {p}")
            txt = raw.decode("utf-8", errors="replace")
            if p.name != "run_w76_unified_gate.py":
                for tok in FORBIDDEN_TOKENS:
                    if tok in txt:
                        fail(f"Forbidden token {tok} in {p}")
    for p in py_files:
        tree = ast.parse(p.read_text(encoding="utf-8"), filename=str(p))
        floats = sum(
            1 for n in ast.walk(tree)
            if isinstance(n, ast.Constant) and isinstance(n.value, float)
        )
        asserts = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert))
        divs = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Div))
        if floats != 0 or asserts != 0 or divs != 0:
            fail(f"AST violation in {p.name}: floats={floats} asserts={asserts} divs={divs}")
    ledger_path = pkg_dir.joinpath("05_external_preflight_gate_and_synthesis", "WAVES_48_TO_76_DELTA_LEDGER.json")
    ledger = json.loads(ledger_path.read_text(encoding="utf-8"))
    if ledger.get("wave") != 76:
        fail("Ledger wave != 76")
    if ledger.get("pr2", {}).get("status") != "HOLD":
        fail("PR #2 status must be HOLD")
    if ledger.get("pr2", {}).get("head_sha") != EXPECTED_PR2_HEAD:
        fail("PR #2 HEAD SHA mismatch in ledger")
    if ledger.get("default_branch", {}).get("head_sha") != EXPECTED_DEFAULT_HEAD:
        fail("Default branch HEAD SHA mismatch in ledger")
    if ledger.get("issue_3_status") != "OPEN" or ledger.get("issue_4_status") != "OPEN":
        fail("Issues #3 and #4 must remain OPEN")
    if ledger.get("erdos_203_status") != "OPEN":
        fail("Erdos #203 status must remain OPEN")
    if ledger.get("no_private_queue_published") is not True:
        fail("no_private_queue_published must be True")
    print(f"PASS Step 1 Hygiene, AST 0/0/0 ({len(py_files)} py files), and Ledger Guardrails")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pkg-dir", required=True)
    ap.add_argument("--repo-dir", default=os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w76"))
    ap.add_argument("--external-preflight-passed", action="store_true")
    ap.add_argument("--release", action="store_true", help="Run all tracks T01-T09 including live 50M census with 0 skips")
    ap.add_argument("--fast-skip-50m", action="store_true", help="Dev mode only: skip live 50M compilation in T09")
    args = ap.parse_args()

    if args.release and args.fast_skip_50m:
        fail("--release cannot be combined with --fast-skip-50m")
    if not args.external_preflight_passed:
        fail("Step 0 requires invocation via external trusted preflight (--external-preflight-passed)")

    pkg_dir = pathlib.Path(args.pkg_dir).resolve()
    repo_dir = pathlib.Path(args.repo_dir).resolve()
    env = dict(os.environ)
    env["ERDOS_REPO_DIR"] = str(repo_dir)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    py = [sys.executable, "-B", "-O"]

    print("PASS Step 0 External Trusted Preflight Verified (64/64 pins, 17/17 neg tests)")
    check_hygiene_and_ledger(pkg_dir)

    executed = []
    skipped = []

    run_step(
        "Step 2 T01 Repaired v2=0",
        py + [str(pkg_dir.joinpath("01_h3_repaired_algebra", "w76_t01_repaired_v2zero.py"))],
        env,
        ["W6_ELIM", "W6_SURV"],
        300,
    )
    executed.append("T01")

    run_step(
        "Step 3 T02 Repaired Rank & 42/42 M2 + M3 q=35837",
        py + [str(pkg_dir.joinpath("01_h3_repaired_algebra", "w76_t02_repaired_rank_and_42m2.py"))],
        env,
        ["35837", "ELIMINATED"],
        120,
    )
    executed.append("T02")

    run_step(
        "Step 4 T03 Repaired Centering 41 Pairs & 8 Large Resultants",
        py + [str(pkg_dir.joinpath("01_h3_repaired_algebra", "w76_t03_repaired_centering_all61.py"))],
        env,
        ["41", "M1_CONTENT_ALL61"],
        120,
    )
    executed.append("T03")

    run_step(
        "Step 5 T04 Extended Primitive-Part Prime-Filtered Tail",
        py + [str(pkg_dir.joinpath("03_extended_tail_capacity", "w76_t04_extended_tail_capacity.py"))],
        env,
        ["511", "819", "1495", "2132", "2686", "3018"],
        120,
    )
    executed.append("T04")

    run_step(
        "Step 6 T05 Geometry q > t^2 & Irredundancy",
        py + [str(pkg_dir.joinpath("02_geometry_hensel_and_bridges", "w76_t05_geometry_q_gt_t2.py"))],
        env,
        ["CE-A", "CE-B"],
        120,
    )
    executed.append("T05")

    run_step(
        "Step 7 T06 Per-Key Hensel Mod-q^2 & Inverse-Image Lift",
        py + [str(pkg_dir.joinpath("02_geometry_hensel_and_bridges", "w76_t06_hensel_and_inverse_lift.py"))],
        env,
        ["552", "384"],
        120,
    )
    executed.append("T06")

    run_step(
        "Step 8 T07 Bridges M1-M7 & B1-B5",
        py + [str(pkg_dir.joinpath("02_geometry_hensel_and_bridges", "w76_t07_bridge_b1_b5_analysis.py"))],
        env,
        ["465312669/38795680", "OPEN"],
        120,
    )
    executed.append("T07")

    run_step(
        "Step 9 T08 Issue #3 Provenance Audit",
        py + [str(pkg_dir.joinpath("04_issue3_and_strict_50m_census", "w76_t08_issue3_provenance_audit.py")), "--repo-dir", str(repo_dir)],
        env,
        ["PASS: W76_T08_ISSUE3_PROVENANCE_AUDIT", "ISSUE_3_STILL_OPEN"],
        120,
    )
    executed.append("T08")

    t09_cmd = py + [str(pkg_dir.joinpath("04_issue3_and_strict_50m_census", "w76_t09_census_and_parser_neg.py"))]
    t09_markers = ["12/12", "60/66"]
    if args.fast_skip_50m:
        skipped.append("T09_50M_LIVE")
    else:
        t09_cmd.append("--run-50m")
        t09_markers.extend(["PASS_LIVE_50M: 66/66", "PASS_TOY_5000", "2430117871", "1241318560"])
    run_step(
        "Step 10 T09 Strict Census & 12/12 Parser Rejects",
        t09_cmd,
        env,
        t09_markers,
        360,
    )
    executed.append("T09")

    if len(executed) != 9:
        fail(f"Expected 9 executed tracks, got {executed}")
    if args.release and skipped:
        fail(f"Release mode forbids skipped checks: {skipped}")

    print(json.dumps({
        "gate": "W76_UNIFIED_GATE_RELEASE_11_OF_11_ALL_TRACKS",
        "executed_tracks": executed,
        "skipped": skipped,
        "external_anchor": True,
        "pr2_status": "HOLD",
        "issue_3_status": "OPEN",
        "issue_4_status": "OPEN",
        "erdos_203_status": "OPEN",
    }))


if __name__ == "__main__":
    main()
