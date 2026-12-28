#!/usr/bin/env python3
"""
Wave 70 Track B4: Unified All-Track Zero-Run-Free Release Gate.

Integrates ALL 4 live tracks (A1-A2 general-m census, A3-A4 consolidated strict W65/W67
primality & geometry, B1 consolidated D1 1/e_p + exact stripped-GCD, AND B2 pinned S18
public in95 187/187 reconciliation + live independent libgmp Stage B replay with real
pmax=22,000,000 progression-product cap) plus optional integrated bijective ZIP & 7/7
negative archive verification (--zip-path).

Static checks:
  - 0 bytecode (.pyc / __pycache__)
  - Strict AST 0/0/0 across ALL Python files + zero eval/exec/compile
  - Selected-token path-leak scan (explicitly described as a selected-token scan, not a
    claim of universal portability; no self-exemption)
  - Delta ledger validation: all 4 required statuses + h3_511_covector_classes == 431
    + no_private_queue_published == True + pr2_verdict == HOLD + erdos_203_status == OPEN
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


def selected_forbidden_tokens():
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
    require(len(py_files) >= 6, f"Too few Python files: {len(py_files)}")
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


def check_selected_token_scan(pkg_dir: Path) -> int:
    tokens = selected_forbidden_tokens()
    scanned = 0
    for p in sorted(pkg_dir.rglob("*")):
        if not p.is_file():
            continue
        if p.suffix in (".py", ".md", ".json", ".tsv", ".txt", ".log"):
            text = p.read_text(encoding="utf-8", errors="replace")
            for tok in tokens:
                require(tok not in text, f"Selected-token leak ({tok}) in {p.relative_to(pkg_dir)}")
            scanned += 1
    return scanned


def check_ledger(ledger_path: Path) -> dict:
    require(ledger_path.is_file(), f"Missing delta ledger: {ledger_path}")
    data = json.loads(ledger_path.read_text(encoding="utf-8"))
    require(data.get("h3_511_covector_classes") == 431, "Ledger covector_classes must be 431")
    require(data.get("pr2_verdict") == "HOLD", "Ledger pr2_verdict must be HOLD")
    require(data.get("erdos_203_status") == "OPEN", "Ledger erdos_203_status must be OPEN")
    require(data.get("no_private_queue_published") is True, "no_private_queue_published must be True")
    entries = data.get("entries", [])
    require(len(entries) >= 8, "Ledger must have >= 8 entries")
    found = {e.get("status") for e in entries}
    require(REQUIRED_LEDGER_STATUSES.issubset(found), f"Missing statuses: {REQUIRED_LEDGER_STATUSES - found}")
    return {"entries": len(entries), "statuses": sorted(found)}


def run_all_live_tracks(pkg_dir: Path, repo_notes: Path) -> int:
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["PYTHONOPTIMIZE"] = "1"
    checks = [
        (
            "Track_A1_A2_general_m_census",
            [
                sys.executable, "-B", "-O",
                str(pkg_dir.joinpath("01_track_a_general_m_arithmetic_census", "run_w70_general_m_census.py")),
                "--scan-cpp", str(repo_notes.joinpath("wave69", "review", "arithmetic", "scan_all_joint_orders.cpp")),
                "--verify-py", str(repo_notes.joinpath("wave69", "review", "arithmetic", "verify_census_minima.py")),
            ],
            "PASS: TRACK_A1_A2_GENERAL_M_CENSUS_VERIFIED",
        ),
        (
            "Track_A3_A4_consolidated_strict_primality_geometry",
            [
                sys.executable, "-B", "-O",
                str(pkg_dir.joinpath("02_track_a_consolidated_strict_primality_and_geometry", "run_w70_strict_primality_and_geometry.py")),
                "--cache", str(repo_notes.joinpath("wave67", "review", "derived-ecpp", "historical_cache_w66.json")),
                "--h3-summary", str(repo_notes.joinpath("wave65", "review", "derived-h3", "h3_full_pinned.tsv")),
                "--pock-json", str(repo_notes.joinpath("wave65", "review", "derived-primality", "max_primes.json")),
                "--ecpp-json", str(repo_notes.joinpath("wave66", "source", "01_issue4_live_and_primality", "p173_ecpp_cert.json")),
                "--strict-ecpp", str(repo_notes.joinpath("wave67", "source", "02_ecpp_strict_and_cache", "verify_ecpp_strict_w67.py")),
                "--strict-pock", str(repo_notes.joinpath("wave65", "review", "derived-primality", "verify_max_primes.py")),
            ],
            "PASS: TRACK_A3_A4_CONSOLIDATED_STRICT_VERIFIED",
        ),
        (
            "Track_B1_consolidated_d1_1_over_ep_and_stripped_gcd",
            [
                sys.executable, "-B", "-O",
                str(pkg_dir.joinpath("03_track_b_consolidated_d1_exact_order_and_stripped_gcd", "test_replay_d1_strict_w70.py")),
                "--d1-corrected", str(repo_notes.joinpath("wave67", "review", "derived-finite", "d1_strict_corrected_w66_250.tsv")),
                "--d1-old-1overp", str(repo_notes.joinpath("wave66", "source", "03_dir1_2m_2p5m_14col", "gl_2M_2p5M_w66_250_14col.tsv")),
                "--d1-raw-legacy", str(repo_notes.joinpath("wave66", "source", "03_dir1_2m_2p5m_14col", "gl_2M_2p5M_w66_250_raw.tsv")),
                "--d1-chunk", str(repo_notes.joinpath("wave66", "source", "03_dir1_2m_2p5m_14col", "chunk_2m_w66_250_in.tsv")),
            ],
            "PASS: TRACK_B1_CONSOLIDATED_D1_1_OVER_EP_VERIFIED",
        ),
        (
            "Track_B2_s18_complete_public_in95_and_libgmp_stage_b",
            [
                sys.executable, "-B", "-O",
                str(pkg_dir.joinpath("04_track_b_s18_complete_public_in95_and_gmp_stage_b", "run_w70_s18_complete_in95_and_gmp_stage_b.py")),
                "--producer-cpp", str(repo_notes.joinpath("wave67", "review", "derived-producers", "stage_b_s18_w67_strict.cpp")),
                "--s18-in", str(repo_notes.joinpath("wave67", "provenance-w64", "selected", "wave_64", "w64_s3", "replay_inputs", "s18_in95_100.txt")),
                "--s18-ref", str(repo_notes.joinpath("wave67", "provenance-w64", "selected", "wave_63", "w63_s5_S18", "s18_in95_100_sb_w63.tsv")),
                "--s17-ref", str(repo_notes.joinpath("wave67", "provenance-w64", "selected", "wave_64", "w64_s4", "s17_in95_100_sb_w64.tsv")),
                "--out-s18-tsv", str(pkg_dir.joinpath("04_track_b_s18_complete_public_in95_and_gmp_stage_b", "s18_regen_in95_60_187_w70.tsv")),
                "--verify-only",
                "--gmp-sample", "6",
            ],
            "PASS: TRACK_B2_S18_COMPLETE_PUBLIC_IN95_AND_LIBGMP_VERIFIED",
        ),
    ]
    live_runs = 0
    for name, cmd, marker in checks:
        res = subprocess.run(cmd, capture_output=True, text=True, env=env, check=True)
        require(marker in res.stdout, f"Live verifier {name} missing marker: {marker}")
        print(f"  [LIVE PASS] {name}")
        live_runs += 1
    require(live_runs >= REQUIRED_MIN_LIVE, f"Zero-run-free violation: {live_runs} < {REQUIRED_MIN_LIVE}")
    return live_runs


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pkg-dir", required=True)
    ap.add_argument("--repo-notes", required=True)
    ap.add_argument("--zip-path", default="", help="Optional ZIP path for integrated bijective + 7/7 neg check")
    args = ap.parse_args()

    pkg_dir = Path(args.pkg_dir)
    repo_notes = Path(args.repo_notes)

    print("=== WAVE 70 TRACK B4: UNIFIED ALL-TRACK ZERO-RUN-FREE RELEASE GATE ===")
    py_cnt = check_bytecode_and_ast(pkg_dir)
    print(f"[1] BYTECODE_AND_AST: 0 bytecode, {py_cnt}/{py_cnt} Python files AST 0/0/0 PASS")

    scanned = check_selected_token_scan(pkg_dir)
    print(f"[2] SELECTED_TOKEN_SCAN: {scanned}/{scanned} text files clean (0 selected-token leaks, no self-exemption) PASS")

    ledger_info = check_ledger(pkg_dir.joinpath("05_track_b_unified_all_track_gate_and_council", "WAVES_48_TO_70_DELTA_LEDGER.json"))
    print(f"[3] DELTA_LEDGER: {ledger_info['entries']} entries, 4/4 statuses, covector_classes=431 PASS")

    live_runs = run_all_live_tracks(pkg_dir, repo_notes)
    print(f"[4] MANDATORY_LIVE_EXECUTION (python3 -B -O): {live_runs}/{REQUIRED_MIN_LIVE} tracks (incl. B2 libgmp) PASS")

    if args.zip_path:
        chk = pkg_dir.joinpath("05_track_b_unified_all_track_gate_and_council", "check_archive_completeness_w70.py")
        zres = subprocess.run(
            [sys.executable, "-B", "-O", str(chk), "--run-neg", args.zip_path],
            capture_output=True, text=True, check=True,
        )
        require("PASS: ARCHIVE_COMPLETENESS_W70_VERIFIED" in zres.stdout, "Integrated ZIP check failed")
        print("[5] INTEGRATED_ARCHIVE_COMPLETENESS: bijective ZIP + 7/7 negative tamper tests PASS")

    print("PASS: W70_UNIFIED_ALL_TRACK_RELEASE_GATE_VERIFIED")


if __name__ == "__main__":
    main()
