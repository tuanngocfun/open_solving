#!/usr/bin/env python3
"""
Master Runner for Wave 36 Mega-Swarm & Councils:
Verifies 0 bare asserts via AST across all Python files, then executes all 3 standalone verifiers under python3 -B -O.
"""
import ast
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SCRIPTS = [
    ROOT / "verifiers/verify_frontier_coupled_fibre.py",
    ROOT / "verifiers/verify_bbmst_tail_and_2_0.py",
    ROOT / "verifiers/verify_b0b_coincidence_nogo.py",
]


def check_no_bare_asserts():
    py_files = sorted(ROOT.rglob("*.py"))
    for p in py_files:
        tree = ast.parse(p.read_text(encoding="utf-8"), filename=str(p))
        for node in ast.walk(tree):
            if isinstance(node, ast.Assert):
                raise RuntimeError(f"Bare assert found in {p}:{node.lineno}")
    print(f"[PASS] AST audit: 0 bare asserts across {len(py_files)} Python files.")


def main():
    check_no_bare_asserts()
    for s in SCRIPTS:
        res = subprocess.run([sys.executable, "-B", "-O", str(s)], check=False)
        if res.returncode != 0:
            raise RuntimeError(f"Verifier failed: {s} (rc={res.returncode})")
    print("[ALL PASS] Wave 36 standalone verification suite completed with 0 errors.")


if __name__ == "__main__":
    main()
