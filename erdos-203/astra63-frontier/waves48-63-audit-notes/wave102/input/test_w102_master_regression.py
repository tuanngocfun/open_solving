#!/usr/bin/env python3
"""
Wave 102 Master Regression Suite (Zero-Assert, -B & -BO Parity).
Verifies all four Wave 102 pillars, AST hygiene, portable paths,
C++17+GMP zero-warning builds, Codex Wave 101 counterexample rejection,
and SHA-256 manifest integrity.
"""
import ast
import copy
import hashlib
import json
import os
import subprocess
import sys
import tempfile
import warnings

PKG_DIR = os.path.dirname(os.path.abspath(__file__))


def fail(msg):
    sys.stderr.write(f"[FAIL] {msg}\n")
    sys.exit(1)


def check(cond, msg):
    if not cond:
        fail(msg)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            chunk = f.read(65536)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def test_hygiene_and_ast():
    forbidden = [
        "miller" + "_rabin",
        "is_probable" + "_prime",
        "probab" + "_prime",
        "mpz_probab" + "_prime_p",
        "random." + "randrange",
    ]
    for root, dirs, files in os.walk(PKG_DIR):
        check("__pycache__" not in dirs, f"Forbidden __pycache__ found in {root}")
        for fn in sorted(files):
            fp = os.path.join(root, fn)
            raw = open(fp, "rb").read()
            if fn.endswith((".py", ".cpp", ".lean", ".md", ".json")):
                check(not raw.startswith(b"\xef\xbb\xbf"), f"UTF-8 BOM in {fn}")
                check(b"\r\n" not in raw, f"CRLF line ending in {fn}")
                text = raw.decode("utf-8")
                if fn.endswith((".py", ".cpp")):
                    low = text.lower()
                    for tok in forbidden:
                        check(tok not in low, f"Forbidden token {tok} in {fn}")
            if fn.endswith(".py"):
                with warnings.catch_warnings(record=True) as wlist:
                    warnings.simplefilter("always", SyntaxWarning)
                    tree = ast.parse(text, filename=fn)
                syn_w = [w for w in wlist if issubclass(w.category, SyntaxWarning)]
                check(len(syn_w) == 0, f"SyntaxWarning in {fn}: {syn_w}")
                asserts = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert))
                bare_exc = sum(
                    1
                    for n in ast.walk(tree)
                    if isinstance(n, ast.ExceptHandler) and n.type is None
                )
                check(asserts == 0, f"AST assert count={asserts} in {fn}")
                check(bare_exc == 0, f"AST bare except count={bare_exc} in {fn}")
    print("[PASS] AST hygiene (0 asserts, 0 bare excepts, 0 SyntaxWarnings, 0 forbidden tokens, LF-only, no BOM, no __pycache__)")


def test_lean_blueprint():
    lean_path = os.path.join(PKG_DIR, "W102FanBound.lean")
    text = open(lean_path, "r", encoding="utf-8").read()
    lines = [ln.strip() for ln in text.splitlines() if not ln.strip().startswith("--")]
    body = "\n".join(lines)
    check("import Mathlib" not in body, "W102FanBound.lean must not import Mathlib")
    check("sorry" not in body, "W102FanBound.lean contains sorry")
    check("axiom " not in body, "W102FanBound.lean contains axiom")
    check("theorem erdos203_no_covering_m" in body, "Missing erdos203_no_covering_m theorem")
    print("[PASS] Lean 4 blueprint structural check (0 sorry, 0 axiom, 0 Mathlib)")


def test_cpp_builds_and_gate_v2():
    with tempfile.TemporaryDirectory(prefix="w102_reg_") as td:
        gcd_bin = os.path.join(td, "w102_exact_gcd_verifier")
        fan_bin = os.path.join(td, "w102_fast_fan_engine")
        for src_name, out_bin in [
            ("w102_exact_gcd_verifier.cpp", gcd_bin),
            ("w102_fast_fan_engine.cpp", fan_bin),
        ]:
            cmd = [
                "g++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-Werror",
                os.path.join(PKG_DIR, src_name), "-o", out_bin, "-lgmp",
            ]
            p = subprocess.run(cmd, capture_output=True, text=True, check=False)
            check(p.returncode == 0, f"C++ build failed for {src_name}: {p.stderr}")

        # Positive check on 2-row Beyond-GE100 subset (fast < 4s)
        cert_path = os.path.join(PKG_DIR, "w102_beyond_ge100_hard_certificates.json")
        full_doc = json.load(open(cert_path, "r", encoding="utf-8"))
        check(full_doc["governance"]["status"] == "CANDIDATE_WAVE102_PENDING_CODEX_AUDIT", "Bad governance status")
        check(full_doc["governance"]["ratified_ge100_count"] == 557, "Bad ratified GE100 count")
        check(full_doc["summary"]["row_count"] == 32, "Expected 32 Beyond-GE100 rows")
        for row in full_doc["certificates"]:
            check(row["L"] > 11000000, f"Row L={row['L']} not strictly > 11M")
            check(row["B_direct"] < row["n"], f"Row L={row['L']} not certified")

        sub_rows = full_doc["certificates"][:2]
        sub_primes = sorted({it["p"] for r in sub_rows for it in r["factors"]})
        sub_doc = {
            "summary": {
                "row_count": len(sub_rows),
                "unique_prime_count": len(sub_primes),
                "total_valuation_count": sum(len(r["factors"]) for r in sub_rows),
                "min_prime": min(sub_primes),
                "max_prime": max(sub_primes),
                "width_2_count": sum(1 for r in sub_rows if r["width"] == 2),
                "width_3_count": sum(1 for r in sub_rows if r["width"] == 3),
                "min_margin": min(r["margin"] for r in sub_rows),
                "max_margin": max(r["margin"] for r in sub_rows),
            },
            "certificates": sub_rows,
            "pocklington_proofs": {},
        }
        pos_path = os.path.join(td, "pos2.json")
        json.dump(sub_doc, open(pos_path, "w", encoding="utf-8"))
        verifier_py = os.path.join(PKG_DIR, "w102_hardened_verifier_v2.py")
        p_pos = subprocess.run(
            [sys.executable, "-B", verifier_py, "--gcd-bin", gcd_bin, "--fan-bin", fan_bin, pos_path],
            capture_output=True, text=True, check=False,
        )
        check(p_pos.returncode == 0, f"Gate v2 positive check failed: {p_pos.stdout} {p_pos.stderr}")

        # Negative checks reproducing Codex's 4-part Wave 101 counterexample
        # 1) Omit largest prime + relabel gcd_bit_length
        m1 = copy.deepcopy(sub_doc)
        removed = m1["certificates"][0]["factors"].pop()
        m1["certificates"][0]["gcd_bit_length"] -= removed["p"].bit_length()
        m1["summary"]["total_valuation_count"] -= 1
        m1_primes = sorted({it["p"] for r in m1["certificates"] for it in r["factors"]})
        m1["summary"]["unique_prime_count"] = len(m1_primes)
        m1["summary"]["max_prime"] = max(m1_primes)

        # 2) Zero a non-selected row's B_direct
        m2 = copy.deepcopy(sub_doc)
        m2["certificates"][1]["B_direct"] = 0
        m2["certificates"][1]["margin"] = m2["certificates"][1]["n"]
        m2["summary"]["max_margin"] = max(r["margin"] for r in m2["certificates"])

        # 3) bool-as-int type alias
        m3 = copy.deepcopy(sub_doc)
        m3["certificates"][0]["factors"][0]["v"] = True

        # 4) Contradictory summary row_count
        m4 = copy.deepcopy(sub_doc)
        m4["summary"]["row_count"] = 999

        codes = set()
        for idx, mdoc in enumerate([m1, m2, m3, m4], 1):
            mp = os.path.join(td, f"mut{idx}.json")
            json.dump(mdoc, open(mp, "w", encoding="utf-8"))
            pm = subprocess.run(
                [sys.executable, "-B", verifier_py, "--gcd-bin", gcd_bin, "--fan-bin", fan_bin, mp],
                capture_output=True, text=True, check=False,
            )
            check(pm.returncode != 0, f"Codex counterexample part {idx} was NOT rejected!")
            out_j = json.loads(pm.stdout.strip())
            codes.add(out_j["code"])
        check(len(codes) == 4, f"Expected 4 distinct error codes, got {codes}")
    print(f"[PASS] C++17+GMP zero-warning builds + Hardened Gate v2 positive + 4/4 Codex counterexample rejections ({sorted(codes)})")


def test_python_pillars():
    py_flags = ["-BO"] if not __debug__ else ["-B"]
    for script in [
        "w102_h3_local_algebra_repaired.py",
        "w102_h3_allk_step2_derivation.py",
        "w102_provenance_manifest_v6.py",
        "w102_redteam_gate_v2.py",
    ]:
        sp = os.path.join(PKG_DIR, script)
        p = subprocess.run(
            [sys.executable] + py_flags + [sp],
            cwd=PKG_DIR, capture_output=True, text=True, check=False,
        )
        check(p.returncode == 0, f"Pillar script {script} failed ({py_flags}): {p.stdout}\n{p.stderr}")
    print(f"[PASS] All 4 Python pillar self-tests passed under {py_flags}")


def test_json_registers_and_manifest():
    n17 = json.load(open(os.path.join(PKG_DIR, "w102_n17_n19_factorization_register.json"), encoding="utf-8"))
    check(len(n17["records"]) == 16, "Expected 16 Track-1 records")
    hyb = json.load(open(os.path.join(PKG_DIR, "w102_hybrid_obstruction_summary.json"), encoding="utf-8"))
    check(len(hyb["periods"]) == 7 and "theorem" in hyb, "Expected 7 hybrid obstruction periods with theorem")
    sc = json.load(open(os.path.join(PKG_DIR, "w102_scaling_stress_summary.json"), encoding="utf-8"))
    check(sc["v9_threshold_1200_broken"] is True, "Expected v9_threshold_1200_broken=True")

    man_path = os.path.join(PKG_DIR, "MANIFEST_SHA256.json")
    check(os.path.isfile(man_path), "MANIFEST_SHA256.json missing")
    man = json.load(open(man_path, "r", encoding="utf-8"))
    for rel, expected_hash in man["files"].items():
        check(not os.path.isabs(rel), f"Non-portable path in manifest: {rel}")
        actual = sha256_file(os.path.join(PKG_DIR, rel))
        check(actual == expected_hash, f"SHA-256 mismatch for {rel}")
    print(f"[PASS] JSON registers & MANIFEST_SHA256.json ({len(man['files'])} files verified)")


def main():
    mode = "-BO (optimized)" if not __debug__ else "-B (standard)"
    print(f"=== Wave 102 Master Regression Suite [{mode}] ===")
    test_hygiene_and_ast()
    test_lean_blueprint()
    test_cpp_builds_and_gate_v2()
    test_python_pillars()
    test_json_registers_and_manifest()
    print(f"=== ALL WAVE 102 REGRESSION CHECKS PASSED [{mode}] ===")


if __name__ == "__main__":
    main()
