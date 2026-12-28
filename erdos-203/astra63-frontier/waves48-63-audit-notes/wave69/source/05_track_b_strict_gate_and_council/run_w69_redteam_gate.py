#!/usr/bin/env python3
"""
Wave 69 Track B4: Zero-Run-Free Executable Red-Team Release Gate.

Eliminates Blocker #3 from Wave 68 (manifest-driven zero-run bypass & path-leak
self-exemption) by enforcing:
  1. Zero bytecode (.pyc / __pycache__) anywhere in the package directory.
  2. Strict AST 0/0/0 (zero float literals, zero assert statements, zero ast.Div)
     and zero dangerous calls (eval/exec/compile) across ALL .py files.
  3. Zero container/home path leaks across ALL text files (including this gate script
     itself — NO self-exemption! Forbidden tokens are assembled dynamically).
  4. Delta ledger integrity: requires all 4 mandatory statuses (PROVED_COMPLETE,
     VERIFIED_EXACT, OPEN_BLOCKER, REFUTED_OR_SUPERSEDED) AND exact
     h3_511_covector_classes == 431.
  5. Mandatory live execution (refuses live_runs < 4): physically runs Track A1-A2,
     Track A3, Track A4, and Track B1 regression suite, verifying exact PASS markers
     in stdout.
AST 0/0/0 compliant.
"""

import argparse
import ast
import json
import os
import subprocess
import sys
from pathlib import Path

REQUIRED_MIN_LIVE = 4
REQUIRED_LEDGER_STATUSES = {
    "PROVED_COMPLETE",
    "VERIFIED_EXACT",
    "OPEN_BLOCKER",
    "REFUTED_OR_SUPERSEDED",
}


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def forbidden_path_tokens():
    # Assembled dynamically so this script itself never contains raw forbidden substrings
    return [
        "".join(["/", "working", "_dir", "/"]),
        "".join(["/", "home", "/"]),
        "".join(["/", "root", "/"]),
        "".join(["/", "Users", "/"]),
        "".join(["sand", "box", "://"]),
    ]


def check_bytecode_and_ast(pkg_dir: Path) -> int:
    pyc = list(pkg_dir.rglob("*.pyc")) + list(pkg_dir.rglob("__pycache__"))
    require(len(pyc) == 0, f"Forbidden bytecode found: {pyc}")

    py_files = sorted(pkg_dir.rglob("*.py"))
    require(len(py_files) >= 6, f"Too few Python files in package: {len(py_files)}")
    for p in py_files:
        tree = ast.parse(p.read_text(encoding="utf-8"))
        floats = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, float))
        asserts = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert))
        divs = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Div))
        require((floats, asserts, divs) == (0, 0, 0),
                f"AST violation in {p.name}: floats={floats}, asserts={asserts}, divs={divs}")
        for node in ast.walk(tree):
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
                require(node.func.id not in ("eval", "exec", "compile"),
                        f"Forbidden call {node.func.id} in {p.name}")
    return len(py_files)


def check_path_leaks(pkg_dir: Path) -> int:
    tokens = forbidden_path_tokens()
    scanned = 0
    for p in sorted(pkg_dir.rglob("*")):
        if not p.is_file():
            continue
        if p.suffix in (".py", ".md", ".json", ".tsv", ".txt", ".log"):
            text = p.read_text(encoding="utf-8", errors="replace")
            for tok in tokens:
                require(tok not in text, f"Path leak ({tok}) in {p.relative_to(pkg_dir)}")
            scanned += 1
    return scanned


def check_ledger(ledger_path: Path) -> dict:
    require(ledger_path.is_file(), f"Missing delta ledger: {ledger_path}")
    data = json.loads(ledger_path.read_text(encoding="utf-8"))
    require(data.get("h3_511_covector_classes") == 431,
            f"Ledger h3_511_covector_classes must be 431, got {data.get('h3_511_covector_classes')}")
    require(data.get("pr2_verdict") == "HOLD", "PR #2 verdict must be HOLD")
    require(data.get("erdos_203_status") == "OPEN", "Erdos #203 status must remain OPEN")
    entries = data.get("entries", [])
    require(len(entries) >= 8, "Ledger must contain >= 8 entries")
    found_statuses = {e.get("status") for e in entries}
    missing = REQUIRED_LEDGER_STATUSES - found_statuses
    require(not missing, f"Ledger missing required statuses: {missing}")
    return {"entries": len(entries), "statuses": sorted(found_statuses)}


def run_live_checks(pkg_dir: Path, repo_notes: Path) -> int:
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    checks = [
        (
            "Track_A1_A2_mod_q2_realizability",
            [sys.executable, str(pkg_dir.joinpath("01_track_a_mod_q2_arithmetic_realizability", "verify_w69_mod_q2_realizability.py"))],
            "PASS: TRACK_A1_A2_MOD_Q2_REALIZABILITY_VERIFIED",
        ),
        (
            "Track_A3_covector_431_and_q2_lift",
            [
                sys.executable,
                str(pkg_dir.joinpath("02_track_a_covector_431_and_primality_scope", "verify_w69_covector_431_and_q2_lift.py")),
                "--cache", str(repo_notes.joinpath("wave67", "review", "derived-ecpp", "historical_cache_w66.json")),
            ],
            "PASS: TRACK_A3_COVECTOR_431_AND_Q2_LIFT_VERIFIED",
        ),
        (
            "Track_A4_primality_155_and_scope",
            [
                sys.executable,
                str(pkg_dir.joinpath("02_track_a_covector_431_and_primality_scope", "verify_w69_primality_scope.py")),
                "--cache", str(repo_notes.joinpath("wave67", "review", "derived-ecpp", "historical_cache_w66.json")),
                "--pock-json", str(repo_notes.joinpath("wave65", "review", "derived-primality", "max_primes.json")),
                "--ecpp-json", str(repo_notes.joinpath("wave66", "source", "01_issue4_live_and_primality", "p173_ecpp_cert.json")),
                "--h3-summary", str(repo_notes.joinpath("wave65", "review", "derived-h3", "h3_full_pinned.tsv")),
            ],
            "PASS: TRACK_A4_PRIMALITY_AND_SCOPE_VERIFIED",
        ),
        (
            "Track_B1_issue3_p0_exact_stripped_replay",
            [
                sys.executable,
                str(pkg_dir.joinpath("03_track_b_d1_exact_stripped_replay", "test_replay_semantic_w69.py")),
                "--d1-tsv", str(repo_notes.joinpath("wave66", "source", "03_dir1_2m_2p5m_14col", "gl_2M_2p5M_w66_250_14col.tsv")),
                "--d1-chunk", str(repo_notes.joinpath("wave66", "source", "03_dir1_2m_2p5m_14col", "chunk_2m_w66_250_in.tsv")),
                "--s20-b1", str(repo_notes.joinpath("wave65", "source", "04_dir2_s20_stage_b_w65", "s20_sb_w65_batch1_100.tsv")),
                "--s20-b2", str(repo_notes.joinpath("wave66", "source", "04_dir2_s20_100_200", "s20_sb_w66_batch2_100_200.tsv")),
                "--s18-b1", str(repo_notes.joinpath("wave66", "source", "02_issue3_replay_and_s18", "s18_regen_in95_10.tsv")),
                "--s18-b2", str(repo_notes.joinpath("wave68", "source", "05_track_b_w64_provenance_and_s18_regen", "s18_regen_in95_10_20_w68.tsv")),
            ],
            "PASS: TRACK_B1_ISSUE3_P0_FIXED",
        ),
    ]
    live_runs = 0
    for name, cmd, marker in checks:
        res = subprocess.run(cmd, capture_output=True, text=True, env=env, check=True)
        require(marker in res.stdout, f"Live verifier {name} missing expected marker: {marker}")
        print(f"  [LIVE PASS] {name}")
        live_runs += 1
    require(live_runs >= REQUIRED_MIN_LIVE, f"Zero-run-free violation: live_runs={live_runs} < {REQUIRED_MIN_LIVE}")
    return live_runs


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pkg-dir", required=True)
    ap.add_argument("--repo-notes", required=True)
    args = ap.parse_args()

    pkg_dir = Path(args.pkg_dir)
    repo_notes = Path(args.repo_notes)

    print("=== WAVE 69 TRACK B4: ZERO-RUN-FREE RED-TEAM RELEASE GATE ===")
    py_cnt = check_bytecode_and_ast(pkg_dir)
    print(f"[1] BYTECODE_AND_AST: 0 bytecode, {py_cnt}/{py_cnt} Python files AST 0/0/0 PASS")

    scanned = check_path_leaks(pkg_dir)
    print(f"[2] PATH_LEAK_SCAN: {scanned}/{scanned} text files clean (0 leaks, no self-exemption) PASS")

    ledger_info = check_ledger(pkg_dir.joinpath("05_track_b_strict_gate_and_council", "WAVES_48_TO_69_DELTA_LEDGER.json"))
    print(f"[3] DELTA_LEDGER: {ledger_info['entries']} entries, 4/4 statuses, covector_classes=431 PASS")

    live_runs = run_live_checks(pkg_dir, repo_notes)
    print(f"[4] MANDATORY_LIVE_EXECUTION: {live_runs}/{REQUIRED_MIN_LIVE} verifiers PASS (zero-run-free)")
    print("PASS: W69_REDTEAM_RELEASE_GATE_VERIFIED")


if __name__ == "__main__":
    main()
