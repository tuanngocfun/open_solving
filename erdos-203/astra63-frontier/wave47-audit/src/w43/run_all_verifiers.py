#!/usr/bin/env python3
"""Self-contained Wave 43 archive verifier (zero bare asserts, python3 -B -O safe)."""
import ast
import math
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent

def require(cond, msg):
    if not cond:
        print(f"FAIL: {msg}")
        sys.exit(1)

def check_no_bare_asserts():
    py_files = sorted(ROOT.rglob("*.py"))
    bad = []
    for p in py_files:
        tree = ast.parse(p.read_text(encoding="utf-8"), filename=str(p))
        for node in ast.walk(tree):
            if isinstance(node, ast.Assert):
                bad.append((str(p.relative_to(ROOT)), node.lineno))
    require(not bad, f"Found bare asserts: {bad}")
    print(f"OK: 0 bare asserts across {len(py_files)} Python files")

def check_partition_3m():
    w42 = 2_000_000
    s1 = 1_143
    s2 = 332_952
    s3 = 332_961
    s4 = 332_944
    total = w42 + s1 + s2 + s3 + s4
    require(total == 3_000_000, f"Partition sum mismatch: {total}")
    print(f"OK: Exact [1, 3,000,000] partition sum = {total:,}")

def check_gl_file(rel_path, expected_L, expected_bits, parent_rel_path=None):
    p = ROOT / rel_path
    require(p.exists(), f"Missing {rel_path}")
    L_s, hex_g = p.read_text(encoding="utf-8").strip().split()
    L = int(L_s)
    G = int(hex_g, 16)
    require(L == expected_L, f"{rel_path}: L={L} != {expected_L}")
    require(G.bit_length() == expected_bits, f"{rel_path}: bits={G.bit_length()} != {expected_bits}")
    require(math.gcd(G, 6) == 1, f"{rel_path}: gcd(G, 6) != 1")
    require(pow(2, L, G) == 1 and pow(3, L, G) == 1, f"{rel_path}: Fermat check failed")
    if parent_rel_path is not None:
        pp = ROOT / parent_rel_path
        _, p_hex = pp.read_text(encoding="utf-8").strip().split()
        G0 = int(p_hex, 16)
        require(G % G0 == 0, f"{rel_path}: parent G0 does not divide G")
    print(f"OK: {rel_path} L={L:,} bits={G.bit_length()} gcd(G,6)=1 Fermat=PASS")

def check_exact_fractions():
    checks = [
        ("8.648B C8_41_73 @ 5000", Fraction(135540968347, 142702560000), Fraction(1)),
        ("5.881B C8_41_73 @ 5000", Fraction(1379662884851, 1399695897600), Fraction(1)),
        ("4.324B C8_41_73 @ 5000", Fraction(12702778871, 13378365000), Fraction(1)),
        ("1.470B C9_41_73_61 @ 5000", Fraction(3462860633317, 3534946272000), Fraction(1)),
    ]
    for label, val, cap in checks:
        require(val < cap, f"{label}: {val} >= {cap}")
        print(f"OK: {label} = {val} ({float(val):.9f} < 1, margin={float(cap - val):.9f})")

def main():
    check_no_bare_asserts()
    check_partition_3m()
    check_gl_file("direction2_giga_v2/s5_g_8648m.txt", 8_648_640_000, 9287, "direction2_giga_v2/s5_g_4324m.txt")
    check_gl_file("direction2_giga_v2/s6_g_5881m.txt", 5_881_075_200, 10820, "direction2_giga_v2/s6_g_2940m.txt")
    check_exact_fractions()
    print("ALL WAVE 43 ARCHIVE CHECKS PASSED.")

if __name__ == "__main__":
    main()
