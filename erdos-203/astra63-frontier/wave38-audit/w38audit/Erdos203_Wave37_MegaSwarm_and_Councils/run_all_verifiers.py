import ast
import subprocess
import sys
from pathlib import Path

SCRIPTS = [
    "verify_w37_mandatory_overlap_and_jamison_counterexample.py",
    "verify_w37_analytic_barrier_and_subset_cmax.py",
    "verify_w37_ik_closed_form_and_q11_13_nogo.py",
]


def check_no_bare_asserts(path: Path):
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    for node in ast.walk(tree):
        if isinstance(node, ast.Assert):
            raise RuntimeError(f"Bare assert found in {path.name}:{node.lineno}")


def main():
    here = Path(__file__).resolve().parent
    for name in SCRIPTS + ["run_all_verifiers.py"]:
        check_no_bare_asserts(here / name)
    print("AST check: ZERO bare asserts across all Wave 37 scripts.")

    for name in SCRIPTS:
        print(f"\n>>> Running python3 -B -O {name} ...")
        res = subprocess.run([sys.executable, "-B", "-O", str(here / name)], check=False)
        if res.returncode != 0:
            raise RuntimeError(f"{name} failed with exit code {res.returncode}")

    print("\n============================================================")
    print("ALL 3 WAVE 37 VERIFIERS PASSED UNDER python3 -B -O (ZERO BARE ASSERTS)")
    print("============================================================")


if __name__ == "__main__":
    main()
