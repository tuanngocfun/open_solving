#!/usr/bin/env python3
"""Wave 73 self-executing unified gate with honest mode separation.

AST 0/0/0 compliant: zero float literals, zero assert, zero ast.Div.
"""

import argparse
import ast
import subprocess
import sys
from pathlib import Path

TEXT_SUFFIXES = frozenset({".py", ".md", ".json", ".jsonl", ".txt", ".tsv", ".csv"})
FORBIDDEN_TOKENS = (
    "/working_" + "dir/",
    "private_" + "queue_688",
    "w62_private_" + "queue",
    "artifacts/file_" + "generation/ttl=",
)


def check_ast_zero(pkg_dir: Path):
    py_files = sorted(pkg_dir.rglob("*.py"))
    if not py_files:
        return False, "No Python files found"
    for pf in py_files:
        tree = ast.parse(pf.read_text(encoding="utf-8"), filename=str(pf))
        floats = 0
        asserts = 0
        divs = 0
        for node in ast.walk(tree):
            if isinstance(node, ast.Constant) and isinstance(node.value, float):
                floats += 1
            elif isinstance(node, ast.Assert):
                asserts += 1
            elif isinstance(node, ast.Div):
                divs += 1
        if floats != 0 or asserts != 0 or divs != 0:
            return False, f"AST violation in {pf.relative_to(pkg_dir)}: floats={floats} asserts={asserts} divs={divs}"
    return True, f"AST 0/0/0 PASS across {len(py_files)}/{len(py_files)} Python scripts"


def check_hygiene(pkg_dir: Path):
    bytecode = []
    for p in pkg_dir.rglob("*"):
        if p.name == "__pycache__" or p.suffix in (".pyc", ".pyo"):
            bytecode.append(str(p.relative_to(pkg_dir)))
    if bytecode:
        return False, f"Bytecode artifacts found: {bytecode[0]}"

    scanned = 0
    for p in sorted(pkg_dir.rglob("*")):
        if not p.is_file():
            continue
        if p.suffix.lower() in TEXT_SUFFIXES:
            raw = p.read_bytes()
            if b"\r\n" in raw or b"\r" in raw:
                return False, f"CRLF detected in {p.relative_to(pkg_dir)}"
            text = raw.decode("utf-8")
            for tok in FORBIDDEN_TOKENS:
                if tok in text:
                    return False, f"Forbidden token in {p.relative_to(pkg_dir)}"
            scanned += 1
    return True, f"Hygiene PASS: 0 bytecode, 0 CRLF, 0 forbidden tokens across {scanned} text files"


def run_cmd(cmd):
    proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    return proc.returncode == 0, proc.stdout.strip()


def main() -> int:
    parser = argparse.ArgumentParser(description="Wave 73 unified self-executing audit gate")
    parser.add_argument("--pkg-dir", required=True, help="Path to Wave 73 package root")
    parser.add_argument("--repo-dir", required=True, help="Path to pinned PR #2 repo checkout")
    parser.add_argument("--zip-path", default="", help="Path to release ZIP (required with --release)")
    parser.add_argument("--release", action="store_true", help="Require all 8/8 checks with 0 skipped")
    args = parser.parse_args()

    pkg_dir = Path(args.pkg_dir)
    repo_dir = Path(args.repo_dir)
    zip_path = Path(args.zip_path) if args.zip_path else None

    if args.release and zip_path is None:
        print("FAIL: --release mode requires --zip-path (0 skipped allowed)")
        return 2

    py = [sys.executable, "-B", "-O"]
    executed = 0
    passed = 0
    skipped = 0

    def record(step_name: str, ok: bool, detail: str) -> bool:
        nonlocal executed, passed
        executed += 1
        if ok:
            passed += 1
            print(f"[PASS] {step_name}: {detail}")
            return True
        print(f"[FAIL] {step_name}: {detail}")
        return False

    # Step 1: AST 0/0/0
    ok, msg = check_ast_zero(pkg_dir)
    if not record("STEP_01_AST_0_0_0", ok, msg):
        return 1

    # Step 2: Bytecode + CRLF + Token Hygiene
    ok, msg = check_hygiene(pkg_dir)
    if not record("STEP_02_HYGIENE", ok, msg):
        return 1

    # Step 3: Live H3 48-row support ledger & primality audit
    s3 = pkg_dir.joinpath("01_h3_full_48_support_ledger", "run_w73_h3_full48_audit.py")
    ok, out = run_cmd(py + [str(s3), "--pkg-dir", str(pkg_dir), "--repo-dir", str(repo_dir)])
    if not record("STEP_03_H3_FULL48_AUDIT", ok, out.splitlines()[-1] if out else "empty"):
        print(out)
        return 1

    # Step 4: Live independent H3 48-row root-completeness verifier
    s4 = pkg_dir.joinpath("01_h3_full_48_support_ledger", "verify_h3_all48_root_completeness.py")
    jsonl4 = pkg_dir.joinpath("01_h3_full_48_support_ledger", "h3_support_all48.jsonl")
    ok, out = run_cmd(py + [str(s4), "--verify-ast", str(jsonl4)])
    if not record("STEP_04_H3_ROOT_COMPLETENESS", ok, out.splitlines()[-1] if out else "empty"):
        print(out)
        return 1

    # Step 5: Live exact projective log-normal & mixed-depth cofactor peeling check
    s5 = pkg_dir.joinpath("02_cofactor_peeling_and_mixed_depth", "run_w73_peeling_check.py")
    ok, out = run_cmd(py + [str(s5), "--pkg-dir", str(pkg_dir)])
    if not record("STEP_05_COFACTOR_PEELING", ok, out.splitlines()[-1] if out else "empty"):
        print(out)
        return 1

    # Step 6: Live 192-order exact GCD cert + remediated fiber/Farkas dual check
    s6 = pkg_dir.joinpath("03_low_order_192_and_fiber_dual", "run_w73_192_and_fiber_check.py")
    ok, out = run_cmd(py + [str(s6), "--pkg-dir", str(pkg_dir), "--repo-dir", str(repo_dir)])
    if not record("STEP_06_192_CERT_AND_FIBER_DUAL", ok, out.splitlines()[-1] if out else "empty"):
        print(out)
        return 1

    # Step 7: Live scoped upstream pins
    s7 = pkg_dir.joinpath("04_locked_upstream_tracks", "run_w73_upstream_scoped_checks.py")
    ok, out = run_cmd(py + [str(s7), "--repo-dir", str(repo_dir)])
    if not record("STEP_07_UPSTREAM_SCOPED_PINS", ok, out.splitlines()[-1] if out else "empty"):
        print(out)
        return 1

    # Step 8: Hardened bijective ZIP archive + 13/13 negative tamper suite
    if zip_path is None:
        skipped += 1
        print("[SKIP] STEP_08_ARCHIVE_AND_13_NEG_TESTS: --zip-path not supplied (dev mode)")
    else:
        s8 = pkg_dir.joinpath("05_unified_gate_and_synthesis", "check_archive_completeness_w73.py")
        ok, out = run_cmd(py + [str(s8), "--zip-path", str(zip_path)])
        if not record("STEP_08_ARCHIVE_AND_13_NEG_TESTS", ok, out.splitlines()[-1] if out else "empty"):
            print(out)
            return 1

    mode_label = "RELEASE" if args.release else "DEV"
    if args.release and skipped != 0:
        print(f"FAIL: {mode_label} mode forbids skipped steps (executed={executed}, passed={passed}, skipped={skipped})")
        return 1

    print(f"SUMMARY [{mode_label}]: executed={executed} passed={passed} skipped={skipped}")
    if skipped == 0 and executed == 8 and passed == 8:
        print("PASS: W73_UNIFIED_GATE_RELEASE_8_OF_8")
    else:
        print(f"PASS_PARTIAL [{mode_label}]: {passed}/{executed} executed passed ({skipped} skipped)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
