#!/usr/bin/env python3
"""
Master Runner: verifies zero bare asserts via AST across all Python files,
then executes all standalone verifiers under python3 -B -O.
"""
import ast
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SCRIPTS = [
    ROOT / "verifiers/verify_L120120_coupled_fibre.py",
    ROOT / "verifiers/verify_structured_families_and_q3.py",
    ROOT / "verifiers/verify_ledger_coincidence_and_bbmst.py",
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
    print("[ALL PASS] Wave 34-35 standalone verification suite completed with 0 errors.")


if __name__ == "__main__":
    main()
