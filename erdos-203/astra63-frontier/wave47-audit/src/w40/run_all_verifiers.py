"""Master Wave 40 Verifier: AST zero-bare-assert check + execute all 5 standalone verifiers."""
import ast
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCRIPTS = [
    "verify_w40_dir1_500k_and_1m_summary.py",
    "verify_w40_dir2_1081m_and_joint_theorem.py",
    "verify_w40_dir3_symbolic_4x4_5x5_m5.py",
    "verify_w40_dir3_close_4x4_q11_and_5x5_q19.py",
    "verify_w40_dir3_q17_exceptions.py",
    "verify_w40_dir3_m4_q11.py",
]


def check_no_bare_asserts(py_files):
    for p in py_files:
        tree = ast.parse(p.read_text(encoding="utf-8"), filename=str(p))
        for node in ast.walk(tree):
            if isinstance(node, ast.Assert):
                raise RuntimeError(f"Bare assert found in {p.name} at line {node.lineno}")


def main():
    all_py = sorted(HERE.glob("*.py"))
    check_no_bare_asserts(all_py)
    print(f"AST CHECK PASS: 0 bare asserts across {len(all_py)} Python files.")
    for name in SCRIPTS:
        cmd = [sys.executable, "-B", "-O", str(HERE / name)]
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode != 0:
            print(res.stdout)
            print(res.stderr, file=sys.stderr)
            raise RuntimeError(f"Verifier failed: {name} (exit {res.returncode})")
        last_line = [ln for ln in res.stdout.strip().splitlines() if ln.strip()][-1]
        print(f"OK [{name}] -> {last_line}")
    print(f"ALL {len(SCRIPTS)}/{len(SCRIPTS)} WAVE 40 VERIFIERS PASSED UNDER python3 -B -O.")


if __name__ == "__main__":
    main()
