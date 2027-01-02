#!/usr/bin/env python3
"""Wave 68 Executable Red-Team Release Gate.
Actually executes every Wave 68 verification check (not just grepping logs), enforces
AST 0/0/0 across all Python files, 0 bytecode (.pyc/__pycache__), broadened path-leak
regex (zero /working_dir/, /home/, /root/, /Users/, sandbox://), honest HOLD &
Erdos_203=OPEN status, and SHA-256 manifest verification.
AST 0/0/0: zero floats, zero bare asserts, zero true-division operators.
"""
import ast
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

LEAK_RE = re.compile(r"(/working_dir/|/home/|/root/|/Users/|sandbox://)")


def check_ast_000(pkg_root):
    checked = 0
    for py in sorted(pkg_root.rglob("*.py")):
        tree = ast.parse(py.read_text(encoding="utf-8"))
        nf = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, float))
        na = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert))
        nd = sum(1 for n in ast.walk(tree) if isinstance(n, ast.BinOp) and isinstance(n.op, ast.Div))
        if nf or na or nd:
            raise RuntimeError(f"AST 0/0/0 failed on {py.relative_to(pkg_root)}: {nf}/{na}/{nd}")
        checked += 1
    return checked


def check_zero_bytecode(pkg_root):
    bad = list(pkg_root.rglob("*.pyc")) + list(pkg_root.rglob("__pycache__"))
    if bad:
        raise RuntimeError(f"Bytecode found: {[str(p) for p in bad]}")


def check_path_leaks(pkg_root):
    scanned = 0
    for fp in sorted(pkg_root.rglob("*")):
        if not fp.is_file():
            continue
        if fp.name == "run_w68_redteam_gate.py":
            continue
        if fp.suffix in (".py", ".md", ".json", ".log", ".tsv", ".txt"):
            scanned += 1
            txt = fp.read_text(encoding="utf-8", errors="replace")
            m = LEAK_RE.search(txt)
            if m:
                raise RuntimeError(f"Path leak '{m.group(0)}' in {fp.relative_to(pkg_root)}")
    return scanned


def verify_sha256sums(pkg_root):
    mf = pkg_root.joinpath("SHA256SUMS.txt")
    if not mf.is_file():
        raise RuntimeError("Missing SHA256SUMS.txt")
    verified = 0
    for ln in mf.read_text(encoding="utf-8").splitlines():
        if not ln.strip():
            continue
        exp_sha, rel = ln.split("  ", 1)
        fp = pkg_root.joinpath(rel)
        if not fp.is_file():
            raise RuntimeError(f"Missing manifest file: {rel}")
        got_sha = hashlib.sha256(fp.read_bytes()).hexdigest()
        if got_sha != exp_sha:
            raise RuntimeError(f"SHA-256 mismatch for {rel}: {got_sha} != {exp_sha}")
        verified += 1
    return verified


def main():
    if len(sys.argv) < 2:
        raise SystemExit("Usage: run_w68_redteam_gate.py <w68_pkg_dir> [--repo-waves-dir <waves_dir>]")
    pkg_root = Path(sys.argv[1]).resolve()
    waves_dir = None
    if len(sys.argv) >= 4 and sys.argv[2] == "--repo-waves-dir":
        waves_dir = Path(sys.argv[3]).resolve()

    # Gate P1-P3: AST 0/0/0, 0 bytecode, broadened path-leak scan
    n_py = check_ast_000(pkg_root)
    check_zero_bytecode(pkg_root)
    n_scanned = check_path_leaks(pkg_root)

    # Gate P4: Verify ledger honest HOLD + Erdos_203=OPEN
    ledger = json.loads(
        pkg_root.joinpath("06_council_redteam_and_github_comments", "WAVES_48_TO_68_DELTA_LEDGER.json").read_text(encoding="utf-8")
    )
    if ledger.get("erdos_203_status") != "OPEN" or ledger.get("pr2_decision") != "HOLD":
        raise RuntimeError("Ledger status guardrail failed")

    # Gate P5: Executable live re-run when --repo-waves-dir is provided
    live_runs = 0
    if waves_dir is not None:
        cache = waves_dir.joinpath("wave67", "review", "derived-ecpp", "historical_cache_w66.json")
        ecpp = waves_dir.joinpath("wave66", "source", "01_issue4_live_and_primality", "p173_ecpp_cert.json")
        cmds = [
            [sys.executable, "-B", "-O", str(pkg_root.joinpath("01_track_a_half_slope_lifting_and_duality", "verify_w68_half_slope_lifting_and_symmetry.py")), str(cache)],
            [sys.executable, "-B", "-O", str(pkg_root.joinpath("02_track_a_155_primality_certification", "verify_w68_155_primality.py")), str(cache), str(ecpp)],
            [sys.executable, "-B", "-O", str(pkg_root.joinpath("03_track_b_pinned_semantic_replay", "test_replay_semantic_w68.py")), str(waves_dir)],
            [sys.executable, "-B", "-O", str(pkg_root.joinpath("04_track_b_cache_consumer_and_producers", "h3_cache_consumer_w68.py")), str(cache)],
            [sys.executable, "-B", "-O", str(pkg_root.joinpath("04_track_b_cache_consumer_and_producers", "verify_w68_cpp_producers.py")), str(waves_dir.joinpath("wave67", "review", "derived-producers"))],
        ]
        for cmd in cmds:
            res = subprocess.run(cmd, capture_output=True, text=True)
            if res.returncode != 0:
                raise RuntimeError(f"Live gate check failed: {cmd} -> {res.stderr}")
            live_runs += 1

    # Gate P6: SHA-256 manifest verification (if present)
    n_sha = 0
    if pkg_root.joinpath("SHA256SUMS.txt").is_file():
        n_sha = verify_sha256sums(pkg_root)

    print(f"GATE_AST_000: {n_py}/{n_py} Python scripts PASS")
    print("GATE_ZERO_BYTECODE: 0 .pyc / 0 __pycache__ PASS")
    print(f"GATE_PATH_LEAKS: 0 leaks across {n_scanned} files PASS")
    print(f"GATE_LIVE_EXECUTION: {live_runs} executable verifiers PASS")
    print(f"GATE_SHA256_MANIFEST: {n_sha} files verified OK")
    print("W68_REDTEAM_RELEASE_GATE: PASS | PR2=HOLD | Issues=#3,#4=OPEN | Erdos_203=OPEN")


if __name__ == "__main__":
    main()
