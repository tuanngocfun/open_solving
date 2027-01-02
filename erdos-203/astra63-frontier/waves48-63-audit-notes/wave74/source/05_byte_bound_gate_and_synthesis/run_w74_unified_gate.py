#!/usr/bin/env python3
"""Wave 74 Hardened Byte-Bound Unified Release Gate.

Closes all Wave 73 Council gate defects:
- Step 0 (in --release mode) authenticates --zip-path against --expected-zip-sha256,
  runs 13/13 exact-code negative tamper tests, and byte-binds --pkg-dir to --zip-path
  BEFORE executing Steps 1..7.
- Strict DEV vs RELEASE mode labeling: never emits RELEASE or 8_OF_8 unless
  --release is passed with skipped == 0 and archive_bound == True.
- AST 0/0/0 (zero float literals, zero assert, zero ast.Div), zero bytecode, zero CRLF.
"""
import argparse
import ast
import json
import subprocess
import sys
import tempfile
from pathlib import Path

TEXT_EXTS = {".py", ".md", ".json", ".cpp", ".txt"}
FORBIDDEN_TOKENS = (
    "w62_" + "private_queue",
    "private_688_" + "queue",
    "688_period_" + "private",
)


def fail(msg: str) -> int:
    print(f"FAIL: {msg}", file=sys.stderr)
    return 1


def run_cmd(cmd):
    proc = subprocess.run(cmd, capture_output=True, text=True)
    out = proc.stdout.strip() if proc.returncode == 0 else (proc.stdout + "\n" + proc.stderr).strip()
    return proc.returncode == 0, out


def check_ast_and_hygiene(pkg_dir: Path):
    py_count = 0
    for p in sorted(pkg_dir.rglob("*")):
        if "__pycache__" in p.parts or p.suffix in {".pyc", ".pyo"}:
            return False, f"Bytecode forbidden: {p}"
        if not p.is_file():
            continue
        raw = p.read_bytes()
        if p.suffix.lower() in TEXT_EXTS:
            if b"\r\n" in raw:
                return False, f"CRLF line ending found in {p}"
            low = raw.decode("utf-8", errors="replace").lower()
            for tok in FORBIDDEN_TOKENS:
                if tok in low:
                    return False, f"Forbidden private-queue token {tok} in {p}"
        if p.suffix == ".py":
            py_count += 1
            tree = ast.parse(raw.decode("utf-8"), filename=str(p))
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
            if floats or asserts or divs:
                return (
                    False,
                    f"AST policy violation in {p.name}: floats={floats} asserts={asserts} divs={divs}",
                )
    return True, f"AST 0/0/0 + hygiene PASS across {py_count} Python scripts (0 bytecode, 0 CRLF, 0 forbidden tokens)"


def check_empty_ledger_rejection(repo_dir: Path):
    verify_scope = repo_dir.joinpath(
        "erdos-203", "astra63-frontier", "waves48-63-audit-notes", "wave73",
        "review", "h3", "verify_all48_scope.py"
    )
    if not verify_scope.is_file():
        return False, f"Missing verify_all48_scope.py: {verify_scope}"
    with tempfile.TemporaryDirectory(prefix="w74_empty_") as td:
        empty_jsonl = Path(td).joinpath("empty.jsonl")
        empty_jsonl.write_text("", encoding="utf-8")
        ok, _ = run_cmd([sys.executable, "-B", "-O", str(verify_scope), str(empty_jsonl)])
        if ok:
            return False, "verify_all48_scope.py unexpectedly accepted an empty JSONL ledger!"
    return True, "Empty-ledger root-checker negative test PASS (rejected non-zero)"


def check_ledger_guardrails(pkg_dir: Path):
    lp = pkg_dir.joinpath("05_byte_bound_gate_and_synthesis", "WAVES_48_TO_74_DELTA_LEDGER.json")
    if not lp.is_file():
        return False, f"Missing delta ledger: {lp}"
    data = json.loads(lp.read_text(encoding="utf-8"))
    if data.get("wave") != 74:
        return False, f"Unexpected wave: {data.get('wave')}"
    if data.get("pr2", {}).get("status") != "HOLD":
        return False, "PR #2 must remain HOLD"
    if data.get("pr2", {}).get("head_sha") != "be0d85bf9246c50c3a071b29ce710a47349868df":
        return False, "PR #2 HEAD SHA mismatch"
    if data.get("default_branch", {}).get("head_sha") != "b4437020f3761252f5f7538008176fa3496f2009":
        return False, "Default branch HEAD SHA mismatch"
    if data.get("issue_3_status") != "OPEN" or data.get("issue_4_status") != "OPEN":
        return False, "Issues #3 and #4 must remain OPEN"
    if data.get("erdos_203_status") != "OPEN":
        return False, "Erdos #203 must remain OPEN"
    if data.get("no_private_queue_published") is not True:
        return False, "no_private_queue_published must be True"
    return True, "Ledger guardrails PASS (PR#2 HOLD, Issues #3/#4 OPEN, Erdos #203 OPEN, private queue excluded)"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pkg-dir", required=True)
    ap.add_argument("--repo-dir", required=True)
    ap.add_argument("--release", action="store_true")
    ap.add_argument("--zip-path", default="")
    ap.add_argument("--expected-zip-sha256", default="")
    args = ap.parse_args()

    pkg_dir = Path(args.pkg_dir).resolve()
    repo_dir = Path(args.repo_dir).resolve()
    py = [sys.executable, "-B", "-O"]

    archive_bound = False
    skipped = 0

    # Step 0: Bind-First in --release mode
    if args.release:
        if not args.zip_path or not args.expected_zip_sha256:
            return fail("--release requires both --zip-path and --expected-zip-sha256")
        arch_script = pkg_dir.joinpath(
            "05_byte_bound_gate_and_synthesis", "check_archive_completeness_w74.py"
        )
        ok, out = run_cmd(
            py
            + [
                str(arch_script),
                "--zip-path",
                str(Path(args.zip_path).resolve()),
                "--pkg-dir",
                str(pkg_dir),
                "--expected-zip-sha256",
                args.expected_zip_sha256,
                "--run-neg-tests",
            ]
        )
        if not ok:
            return fail(f"STEP 0 ARCHIVE_BIND_FIRST failed:\n{out}")
        archive_bound = True
        print(f"STEP 0 PASS [BIND_FIRST]: {out.splitlines()[-1]}")
    else:
        skipped += 1
        print("STEP 0 SKIPPED [DEV_MODE_UNBOUND]: no --release archive binding")

    # Step 1: AST 0/0/0 + Hygiene
    ok, msg = check_ast_and_hygiene(pkg_dir)
    if not ok:
        return fail(f"STEP 1 AST_HYGIENE failed: {msg}")
    print(f"STEP 1 PASS [AST_HYGIENE]: {msg}")

    # Step 2: Track 01 H3 Algebraic Completeness + 511-Root Local Cover Partition
    t01 = pkg_dir.joinpath(
        "01_h3_algebraic_completeness", "verify_w74_h3_algebraic_and_local.py"
    )
    ok, out = run_cmd(py + [str(t01), "--repo-dir", str(repo_dir)])
    if not ok:
        return fail(f"STEP 2 TRACK_01 failed:\n{out}")
    print(f"STEP 2 PASS [TRACK_01]: {out.splitlines()[-1]}")

    # Step 3: Empty-ledger negative check
    ok, msg = check_empty_ledger_rejection(repo_dir)
    if not ok:
        return fail(f"STEP 3 EMPTY_LEDGER_NEG failed: {msg}")
    print(f"STEP 3 PASS [EMPTY_LEDGER_NEG]: {msg}")

    # Step 4: Track 02 Incidence Peeling + Escape Set + Live 50M C++ Census
    t02 = pkg_dir.joinpath(
        "02_incidence_peeling_and_escape", "verify_w74_incidence_and_escape.py"
    )
    ok, out = run_cmd(py + [str(t02)])
    if not ok:
        return fail(f"STEP 4 TRACK_02 failed:\n{out}")
    print(f"STEP 4 PASS [TRACK_02]: {out.splitlines()[-1]}")

    # Step 5: Track 03 Cutoff-Free 192-Order Exact GCD + q=17 670 + 5/5 CRT Gains
    t03 = pkg_dir.joinpath(
        "03_cutoff_free_192_and_crt", "verify_w74_cutoff_free_192_and_crt.py"
    )
    ok, out = run_cmd(py + [str(t03), "--repo-dir", str(repo_dir)])
    if not ok:
        return fail(f"STEP 5 TRACK_03 failed:\n{out}")
    print(f"STEP 5 PASS [TRACK_03]: {out.splitlines()[-1]}")

    # Step 6: Track 04 Global Lifting Models + [PIN_ONLY] Upstream Pins
    t04 = pkg_dir.joinpath(
        "04_global_lifting_and_upstream", "verify_w74_global_lifting_and_pins.py"
    )
    ok, out = run_cmd(py + [str(t04), "--repo-dir", str(repo_dir)])
    if not ok:
        return fail(f"STEP 6 TRACK_04 failed:\n{out}")
    print(f"STEP 6 PASS [TRACK_04]: {out.splitlines()[-1]}")

    # Step 7: Ledger Guardrails
    ok, msg = check_ledger_guardrails(pkg_dir)
    if not ok:
        return fail(f"STEP 7 LEDGER_GUARDRAILS failed: {msg}")
    print(f"STEP 7 PASS [LEDGER_GUARDRAILS]: {msg}")

    if args.release:
        if skipped != 0 or not archive_bound:
            return fail("Internal invariant violation: release mode with unbound archive")
        print("PASS: W74_UNIFIED_GATE_RELEASE_8_OF_8 (skipped=0, archive_bound=True)")
    else:
        print("PASS: W74_UNIFIED_GATE_DEV_7_OF_7_UNBOUND (skipped=1, archive_bound=False)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
