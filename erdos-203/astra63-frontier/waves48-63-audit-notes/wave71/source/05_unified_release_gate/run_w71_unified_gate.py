#!/usr/bin/env python3
"""Wave 71 mandatory release gate (AST 0/0/0, zero bytecode, selected-token scan,
mandatory bijective ZIP check + 7/7 negative tamper tests + byte-for-byte disk match).
"""
import argparse
import ast
import os
import subprocess
import sys
from pathlib import Path

FORBIDDEN_TOKENS = [
    "/working_dir",
    "/root/",
    "api_key",
    "ghp_",
    "xoxb-",
]


def check_bytecode_and_ast(pkg_dir: Path) -> tuple:
    py_files = []
    for root, dirs, files in os.walk(pkg_dir):
        if "__pycache__" in dirs:
            raise RuntimeError(f"PYCACHE_DIR_FOUND: {Path(root).joinpath('__pycache__')}")
        for fn in files:
            if fn.endswith(".pyc") or fn.endswith(".pyo"):
                raise RuntimeError(f"BYTECODE_FILE_FOUND: {Path(root).joinpath(fn)}")
            if fn.endswith(".py"):
                py_files.append(Path(root).joinpath(fn))

    checked = 0
    for pf in sorted(py_files):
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
            raise RuntimeError(f"AST_HYGIENE_FAIL {pf.name}: floats={floats} asserts={asserts} divs={divs}")
        checked += 1
    return checked, 0


def check_selected_tokens(pkg_dir: Path) -> int:
    text_exts = {".py", ".md", ".txt", ".tsv", ".json", ".log", ".cpp"}
    scanned = 0
    self_name = Path(__file__).name
    for root, _, files in os.walk(pkg_dir):
        for fn in sorted(files):
            fp = Path(root).joinpath(fn)
            if fp.suffix not in text_exts or fn == self_name:
                continue
            text = fp.read_text(encoding="utf-8", errors="replace")
            for tok in FORBIDDEN_TOKENS:
                if tok in text:
                    raise RuntimeError(f"FORBIDDEN_TOKEN_HIT '{tok}' in {fp.relative_to(pkg_dir).as_posix()}")
            scanned += 1
    return scanned


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pkg-dir", required=True)
    ap.add_argument("--zip-path", default="")
    ap.add_argument("--release", action="store_true")
    args = ap.parse_args()

    pkg_dir = Path(args.pkg_dir).resolve()
    py_count, bc_count = check_bytecode_and_ast(pkg_dir)
    print(f"[1] BYTECODE_AND_AST: {py_count}/{py_count} Python files AST 0/0/0; bytecode={bc_count}")

    tok_count = check_selected_tokens(pkg_dir)
    print(f"[2] SELECTED_TOKEN_SCAN: {tok_count}/{tok_count} text files clean of selected forbidden tokens (not universal portability)")

    if args.release and not args.zip_path:
        raise RuntimeError("RELEASE_MODE_REQUIRES_ZIP_PATH")

    if args.zip_path:
        checker = pkg_dir.joinpath("05_unified_release_gate", "check_archive_completeness_w71.py")
        cmd = [sys.executable, "-B", "-O", str(checker), "--zip-path", args.zip_path, "--pkg-dir", str(pkg_dir), "--run-neg"]
        res = subprocess.run(cmd, capture_output=True, text=True, check=False)
        sys.stdout.write(res.stdout)
        sys.stderr.write(res.stderr)
        if res.returncode != 0:
            raise RuntimeError(f"INTEGRATED_ARCHIVE_COMPLETENESS_FAILED rc={res.returncode}")
        print("[3] INTEGRATED_ARCHIVE_COMPLETENESS: MANDATORY RELEASE CHECK PASS")
    else:
        print("[3] INTEGRATED_ARCHIVE_COMPLETENESS: SKIPPED (non-release pre-pack check)")

    print("PASS: W71_UNIFIED_RELEASE_GATE_VERIFIED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
