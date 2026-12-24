#!/usr/bin/env python3
"""Master verification runner for Wave 41 bundle (python3 -B -O, zero bare asserts)."""
import ast
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent

def check_no_bare_asserts():
    py_files = sorted(ROOT.rglob("*.py"))
    violations = []
    for p in py_files:
        tree = ast.parse(p.read_text(encoding="utf-8"), filename=str(p))
        for node in ast.walk(tree):
            if isinstance(node, ast.Assert):
                violations.append((p.relative_to(ROOT), node.lineno))
    if violations:
        for rel, ln in violations:
            print(f"[FAIL] Bare assert found: {rel}:{ln}", file=sys.stderr)
        sys.exit(1)
    print(f"[PASS] AST audit: 0 bare assert statements across {len(py_files)} Python files")

def run_step(rel_script):
    res = subprocess.run([sys.executable, "-B", "-O", str(ROOT / rel_script)], check=False)
    if res.returncode != 0:
        print(f"[FAIL] {rel_script} exited with code {res.returncode}", file=sys.stderr)
        sys.exit(res.returncode)

def main():
    check_no_bare_asserts()
    for script in [
        "verify_w41_dir1_closure_1m.py",
        "verify_w41_dir2_giga_2b.py",
        "verify_w41_dir3_algebra.py",
        "src/w41_c3_closure479.py",
    ]:
        print(f"--- Running {script} ---")
        run_step(script)
    print("[ALL PASS] Wave 41 Mega-Swarm & Councils verification suite completed cleanly.")

if __name__ == "__main__":
    main()
