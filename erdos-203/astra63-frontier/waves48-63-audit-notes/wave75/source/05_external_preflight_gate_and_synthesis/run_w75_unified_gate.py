#!/usr/bin/env python3
"""Wave 75 Hardened Unified Release Gate (Inline Step 0 Bind-First + Live Tracks).

Zero-float, AST 0/0/0 (no float literals, no assert, no ast.Div).
"""
import argparse
import ast
import json
import os
import subprocess
import sys
from pathlib import Path

TEXT_EXTS = {".py", ".md", ".json", ".cpp", ".txt", ".tsv", ".jsonl"}
FORBIDDEN_TOKENS = (
    "w62_" + "private_queue",
    "private_688_" + "queue",
    "688_period_" + "private",
)


def fail(msg: str) -> int:
    print(f"FAIL: {msg}", file=sys.stderr)
    return 1


def run_cmd(cmd, env=None):
    proc = subprocess.run(cmd, capture_output=True, text=True, env=env)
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
            if b"\r" in raw:
                return False, f"Bare CR found in {p}"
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
    return True, f"AST 0/0/0 + hygiene PASS across {py_count} package Python scripts (0 bytecode, 0 CRLF, 0 bare CR)"


def check_ledger_guardrails(pkg_dir: Path):
    lp = pkg_dir.joinpath("05_external_preflight_gate_and_synthesis", "WAVES_48_TO_75_DELTA_LEDGER.json")
    if not lp.is_file():
        return False, f"Missing delta ledger: {lp}"
    data = json.loads(lp.read_text(encoding="utf-8"))
    if data.get("wave") != 75:
        return False, f"Unexpected wave: {data.get('wave')}"
    if data.get("pr2", {}).get("status") != "HOLD":
        return False, "PR #2 must remain HOLD"
    if data.get("pr2", {}).get("head_sha") != "d2f356e74a7061ca528047696392e9efad368655":
        return False, "PR #2 HEAD SHA mismatch"
    if data.get("default_branch", {}).get("head_sha") != "b4437020f3761252f5f7538008176fa3496f2009":
        return False, "Default branch HEAD SHA mismatch"
    if data.get("issue_3_status") != "OPEN" or data.get("issue_4_status") != "OPEN":
        return False, "Issues #3 and #4 must remain OPEN"
    if data.get("erdos_203_status") != "OPEN":
        return False, "Erdos #203 must remain OPEN"
    if data.get("no_private_queue_published") is not True:
        return False, "no_private_queue_published must be True"
    return True, "Ledger guardrails PASS (PR#2 HOLD @ d2f356e, Issues #3/#4 OPEN, Erdos #203 OPEN)"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pkg-dir", required=True)
    ap.add_argument("--repo-dir", required=True)
    ap.add_argument("--release", action="store_true")
    ap.add_argument("--zip-path", default="")
    ap.add_argument("--expected-zip-sha256", default="")
    ap.add_argument("--full-heavy", action="store_true", help="Also run 4-min all-61 M1..M6 & 2.5-min 66-row 50M C++ live")
    args = ap.parse_args()

    pkg_dir = Path(args.pkg_dir).resolve()
    repo_dir = Path(args.repo_dir).resolve()
    py = [sys.executable, "-B", "-O"]
    env = dict(os.environ)
    env["ERDOS_REPO_DIR"] = str(repo_dir)

    archive_bound = False
    skipped = 0

    # Step 0: Bind-First + Live Git HEAD/Clean + 42 Transitive Pins + 17/17 Neg Tamper
    if args.release:
        if not args.zip_path or not args.expected_zip_sha256:
            return fail("--release requires both --zip-path and --expected-zip-sha256")
        preflight = pkg_dir.joinpath("05_external_preflight_gate_and_synthesis", "external_preflight_w75.py")
        ok, out = run_cmd(
            py
            + [
                str(preflight),
                "--zip-path",
                str(Path(args.zip_path).resolve()),
                "--pkg-dir",
                str(pkg_dir),
                "--repo-dir",
                str(repo_dir),
                "--expected-zip-sha256",
                args.expected_zip_sha256,
                "--run-neg-tests",
            ],
            env=env,
        )
        if not ok:
            return fail(f"STEP 0 PREFLIGHT_BIND_FIRST failed:\n{out}")
        archive_bound = True
        print(f"STEP 0 PASS [BIND_FIRST_42PINS_17NEG]: {out.splitlines()[-1]}")
    else:
        skipped += 1
        print("STEP 0 SKIPPED [DEV_MODE_UNBOUND]: no --release archive binding")

    # Step 1: AST 0/0/0 + Hygiene across package
    ok, msg = check_ast_and_hygiene(pkg_dir)
    if not ok:
        return fail(f"STEP 1 AST_HYGIENE failed: {msg}")
    print(f"STEP 1 PASS [AST_HYGIENE]: {msg}")

    # Step 2: Live H3 Symbolic Identities (144/768/39) + 7/7 Reciprocal-Moment Branches
    t03 = pkg_dir.joinpath("01_h3_all61_v2zero_and_algebra", "w75_t03_symbolic_and_reciprocal.py")
    audit_base = repo_dir.joinpath("erdos-203", "astra63-frontier", "waves48-63-audit-notes")
    w65_gen = audit_base.joinpath("wave65", "review", "derived-h3", "certify_beta11_h3_all_minors.py")
    w73_led = audit_base.joinpath("wave73", "source", "01_h3_full_48_support_ledger", "h3_support_all48.jsonl")
    ok, out = run_cmd(py + [str(t03), str(w65_gen), str(w73_led)], env=env)
    if not ok:
        return fail(f"STEP 2 H3_SYMBOLIC_RECIP failed:\n{out}")
    print(f"STEP 2 PASS [H3_SYMBOLIC_RECIP]: {out.splitlines()[-1]}")

    # Step 3: Live H3 Centering Necessity & M1_CD Audit Across All 61 Shapes
    t04 = pkg_dir.joinpath("01_h3_all61_v2zero_and_algebra", "w75_t04_centering_necessity.py")
    ok, out = run_cmd(py + [str(t04)], env=env)
    if not ok:
        return fail(f"STEP 3 H3_CENTERING_61 failed:\n{out}")
    print(f"STEP 3 PASS [H3_CENTERING_61]: {out.splitlines()[-1]}")

    # Step 4: Live Reconciled 529-Root + 43 Orbits / 22 Families + 0/552 Mod-q^2 Hensel Lifting
    t05 = pkg_dir.joinpath("01_h3_all61_v2zero_and_algebra", "w75_t05_local_equivalence.py")
    ok, out = run_cmd(py + [str(t05)], env=env)
    if not ok:
        return fail(f"STEP 4 LOCAL_EQUIV_HENSEL failed:\n{out}")
    print(f"STEP 4 PASS [LOCAL_EQUIV_HENSEL]: {out.splitlines()[-1]}")

    # Step 5: Live Corrected Escape Geometry + New t1=2=>t2=1 Theorem + Q|(L/r) Fiber Lemma
    t06 = pkg_dir.joinpath("02_corrected_escape_and_strict_66_census", "w75_t06_corrected_escape.py")
    ok, out = run_cmd(py + [str(t06)], env=env)
    if not ok:
        return fail(f"STEP 5 CORRECTED_ESCAPE_GEOM failed:\n{out}")
    print(f"STEP 5 PASS [CORRECTED_ESCAPE_GEOM]: {out.splitlines()[-1]}")

    # Step 6: Live 100% Dynamically Derived Cutoff-Free 192-Order & 5/5 CRT Gains
    t07 = pkg_dir.joinpath("03_dynamic_cutoff_free_192_and_crt", "w75_t07_dynamic_cutoff_and_crt.py")
    ok, out = run_cmd(py + [str(t07)], env=env)
    if not ok:
        return fail(f"STEP 6 DYNAMIC_CUTOFF_192_CRT failed:\n{out}")
    print(f"STEP 6 PASS [DYNAMIC_CUTOFF_192_CRT]: {out.splitlines()[-1]}")

    # Step 7: Live Corrected 5/5 Zero-Float Global Lifting Models & Formal B1-B5 Specs
    t09 = pkg_dir.joinpath("04_global_lifting_models_and_bridges", "w75_t09_lifting_models_and_bridges.py")
    ok, out = run_cmd(py + [str(t09)], env=env)
    if not ok:
        return fail(f"STEP 7 LIFTING_MODELS_5_OF_5 failed:\n{out}")
    print(f"STEP 7 PASS [LIFTING_MODELS_5_OF_5]: {out.splitlines()[-1]}")

    # Step 8: Ledger Guardrails + Optional Heavy 66-Row 50M C++ & All-61 M1..M6
    ok, msg = check_ledger_guardrails(pkg_dir)
    if not ok:
        return fail(f"STEP 8 LEDGER_GUARDRAILS failed: {msg}")
    print(f"STEP 8 PASS [LEDGER_GUARDRAILS]: {msg}")

    if args.full_heavy:
        t08 = pkg_dir.joinpath("02_corrected_escape_and_strict_66_census", "w75_t08_strict_census.py")
        ok, out = run_cmd(py + [str(t08)], env=env)
        if not ok:
            return fail(f"HEAVY_66_CENSUS failed:\n{out}")
        print(f"STEP 9 PASS [HEAVY_66_CENSUS_50M]: {out.splitlines()[-1]}")

    if args.release:
        if skipped != 0 or not archive_bound:
            return fail("Internal invariant violation: release mode with unbound archive")
        tag = "W75_UNIFIED_GATE_RELEASE_10_OF_10_FULL" if args.full_heavy else "W75_UNIFIED_GATE_RELEASE_9_OF_9"
        print(f"PASS: {tag} (skipped=0, archive_bound=True, repo_clean=True, transitive_pins=42)")
    else:
        print("PASS: W75_UNIFIED_GATE_DEV_UNBOUND (skipped=1, archive_bound=False)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
