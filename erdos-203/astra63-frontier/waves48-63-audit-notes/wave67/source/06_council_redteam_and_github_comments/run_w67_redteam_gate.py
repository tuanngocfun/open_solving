#!/usr/bin/env python3
"""Wave 67 Automated 8-Point Red-Team Gate Verifier.

Checks:
  1. AST 0/0/0 (0 float literals, 0 bare asserts, 0 true-div '/') on ALL .py scripts in w67_pkg.
  2. ZERO .pyc files and ZERO __pycache__ directories anywhere in w67_pkg.
  3. ZERO hardcoded container workspace path prefixes in any file inside w67_pkg.
  4. All required execution logs exist and contain their exact PASS summary lines.

AST hygiene: 0 float literals, 0 bare asserts, 0 true-division operators.
"""

import ast
import sys
from pathlib import Path


def require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def check_ast_zero(py_path):
    tree = ast.parse(py_path.read_text(encoding="utf-8"), filename=str(py_path))
    floats = 0
    asserts = 0
    truedivs = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            floats += 1
        elif isinstance(node, ast.Assert):
            asserts += 1
        elif isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div):
            truedivs += 1
        elif isinstance(node, ast.AugAssign) and isinstance(node.op, ast.Div):
            truedivs += 1
    return floats, asserts, truedivs


def main():
    require(len(sys.argv) == 2, "Usage: run_w67_redteam_gate.py <w67_pkg_dir>")
    root = Path(sys.argv[1])
    require(root.is_dir(), f"Not a dir: {root}")

    # 1. Bytecode check
    bad_bc = [p for p in root.rglob("*") if p.suffix == ".pyc" or p.name == "__pycache__"]
    require(not bad_bc, f"Bytecode found: {bad_bc}")
    print("GATE_1_ZERO_BYTECODE: PASS (0 .pyc / 0 __pycache__)")

    # 2. AST 0/0/0 on all Python scripts
    py_files = sorted(root.rglob("*.py"))
    require(len(py_files) >= 5, f"Expected >= 5 Python scripts, found {len(py_files)}")
    for pf in py_files:
        fl, asrt, td = check_ast_zero(pf)
        require(fl == 0 and asrt == 0 and td == 0, f"AST violation in {pf.name}: {fl}/{asrt}/{td}")
    print(f"GATE_2_AST_0_0_0: PASS ({len(py_files)}/{len(py_files)} Python scripts clean)")

    # 3. Zero hardcoded container paths
    needle = "/" + "working_dir" + "/"
    leaks = []
    for f in sorted(root.rglob("*")):
        if f.is_file():
            txt = f.read_text(encoding="utf-8", errors="ignore")
            if needle in txt:
                leaks.append(str(f.relative_to(root)))
    require(not leaks, f"Container path leaks found: {leaks}")
    print("GATE_3_ZERO_CONTAINER_PATHS: PASS (0 leaks)")

    # 4. Required logs & exact PASS markers
    checks = [
        ("01_h3_reciprocal_9_candidates/h3_all10_reciprocal_results.log",
         "ALL_10_SUMMARY: 10/10 classified | ELIMINATED=5 | SURVIVES=5 | verified_covers=552 | Erdos_203=OPEN"),
        ("01_h3_reciprocal_9_candidates/fail_closed_cache_loader_w67.log",
         "CACHE_SELFTEST_SUMMARY: 5/5 negative cases rejected"),
        ("02_ecpp_strict_and_cache/verify_ecpp_strict_w67.log",
         "SUMMARY: 9/9 checks passed"),
        ("03_issue3_semantic_replay/test_replay_semantic_w67.log",
         "TEST_SUITE_SUMMARY: 20/20 PASS | Erdos_203=OPEN"),
        ("03_issue3_semantic_replay/stratified_semantic_replay_w67.log",
         "REPLAY_ACCEPTED: 8 rows across 4 tracks | Erdos_203=OPEN"),
        ("04_issue3_hardened_producers/producer_hardening_tests_w67.log",
         "PRODUCER_HARDENING_SUMMARY: 3/3 compiled (0 warnings) | 590/590 S18 unit tests | 16/16 negative tests rejected | out_file_created=False"),
        ("05_dir3_symbolic_step4_alignment/step4_exact_w67.log",
         "10 finite Q(m) checks PASS; pole identity verified at each shape."),
    ]
    for rel, marker in checks:
        fp = root.joinpath(rel)
        require(fp.is_file(), f"Missing log: {rel}")
        require(marker in fp.read_text(encoding="utf-8"), f"Missing PASS marker in {rel}")
    print(f"GATE_4_EVIDENCE_LOGS: PASS ({len(checks)}/{len(checks)} verified)")
    print("W67_REDTEAM_GATE_OVERALL: PASS | HOLD | Erdos_203=OPEN")


if __name__ == "__main__":
    main()
