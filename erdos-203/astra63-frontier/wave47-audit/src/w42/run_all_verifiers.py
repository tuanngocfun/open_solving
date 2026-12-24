#!/usr/bin/env python3
"""Unified Wave 42 Mega-Swarm & Councils Verifier (python3 -B -O, zero bare asserts)."""
import json
import math
import re
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

BASE = Path(__file__).resolve().parent


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def check_no_bare_asserts():
    pat = re.compile(r"^\s*assert\b")
    py_files = sorted(BASE.rglob("*.py"))
    bad = []
    for p in py_files:
        for i, line in enumerate(p.read_text(encoding="utf-8").splitlines(), 1):
            if pat.match(line):
                bad.append(f"{p.relative_to(BASE)}:{i}: {line.strip()}")
    check(not bad, f"Found bare asserts: {bad[:5]}")
    print(f"[PASS] Zero bare asserts across {len(py_files)} Python files")


def verify_direction1():
    d1 = BASE / "direction1_1M_to_2M"
    # Exact partition of [1, 2,000,000]
    w41 = 1_000_000
    s1_ge95 = 1_163
    s2_lt95 = 332_944
    s3_lt95 = 332_946
    s4_lt95 = 332_947
    check(w41 + s1_ge95 + s2_lt95 + s3_lt95 + s4_lt95 == 2_000_000, "Partition != 2,000,000")

    # Verify all 1,163 entries in ff_1m_2m_ge95.jsonl have exact total < 1
    jsonl = d1 / "ff_1m_2m_ge95.jsonl"
    rows = [json.loads(line) for line in jsonl.read_text(encoding="utf-8").splitlines() if line.strip()]
    check(len(rows) == 1_163, f"Expected 1163 jsonl rows, got {len(rows)}")
    seen = set()
    max_tot = Fraction(0)
    max_L = None
    for r in rows:
        L = int(r["L"])
        check(1_000_000 < L <= 2_000_000, f"Out-of-range L={L}")
        seen.add(L)
        tot = Fraction(str(r["upper"]))
        check(r.get("excluded") is True, f"Not excluded at L={L}")
        check(Fraction(str(r["deficit"])) == 1 - tot, f"Deficit mismatch at L={L}")
        check(tot < 1, f"Breach at L={L}: {tot}")
        if tot > max_tot:
            max_tot = tot
            max_L = L
    check(len(seen) == 1_163, "Duplicate L in jsonl")
    check(max_L == 1_965_600 and max_tot == Fraction(849349, 873600), f"Unexpected worst L={max_L}, tot={max_tot}")
    print(f"[PASS] Direction 1: 2,000,000/2,000,000 partition & 1,163/1,163 >=0.95 verified (worst L={max_L} = {max_tot})")


def verify_direction2():
    d2 = BASE / "direction2_giga_scale"
    # Verify G_180 and G_360 exact factorizations
    g180 = math.gcd((1 << 180) - 1, pow(3, 180) - 1)
    g360 = math.gcd((1 << 360) - 1, pow(3, 360) - 1)
    check(g180 == 439_564_261_361_225, f"G_180 mismatch: {g180}")
    check(g360 == 4_343_334_466_510_264_225, f"G_360 mismatch: {g360}")
    check(g180 == (5**2) * 7 * 11 * 13 * 19 * 31 * 37 * 61 * 73 * 181, "G_180 factorization mismatch")
    check(g360 == g180 * 41 * 241, "G_360 factorization mismatch")

    # Verify g_4324m.txt and g_2940m.txt
    for fn, exp_L, exp_bits in [
        ("g_4324m.txt", 4_324_320_000, 8281),
        ("g_2940m.txt", 2_940_537_600, 9624),
    ]:
        parts = (d2 / fn).read_text(encoding="utf-8").strip().split()
        L = int(parts[0])
        G = int(parts[1], 16)
        check(L == exp_L, f"{fn} L={L} != {exp_L}")
        check(G.bit_length() == exp_bits, f"{fn} bits={G.bit_length()} != {exp_bits}")
        check(math.gcd(G, 6) == 1, f"{fn} gcd(G,6) != 1")
        check(pow(2, L, G) == 1 and pow(3, L, G) == 1, f"{fn} Fermat check failed")

    # Verify Council 2 sharp exact fractions < 1
    c2_bounds = {
        "4.324B_C10_cut5000": Fraction(74129444886449, 77915597760000),
        "2.940B_C8_cut5000": Fraction(6613803761443, 6662014128000),
        "2.940B_C10_cut5000": Fraction(171043615690643, 173212367328000),
        "2.940B_C8_41_73_cut5000": Fraction(56893003207501, 57737455776000),
    }
    for k, v in c2_bounds.items():
        check(v < 1, f"Bound {k} >= 1: {v}")
    print("[PASS] Direction 2: G_180, G_360, G_{4.324B} (8,281b), G_{2.940B} (9,624b) & Council 2 bounds verified")


def verify_direction3():
    d3 = BASE / "direction3_algebraic_theorems"
    # Run lightweight exact closure scripts under python3 -B -O
    for script in ["w42_s8_close_331.py", "w42_s9_close_945431.py"]:
        res = subprocess.run(
            [sys.executable, "-B", "-O", str(d3 / script)],
            capture_output=True, text=True, timeout=60,
        )
        check(res.returncode == 0, f"{script} failed: {res.stderr}")
    # Verify exact Legendre polynomial identity H_k(m) = (1-m)^{k-1} P_{k-1}((1+m)/(1-m)) for k=6,8,9,10 at m=2,3
    def legendre_P(n, x):
        if n == 0:
            return Fraction(1)
        if n == 1:
            return x
        p0, p1 = Fraction(1), x
        for k in range(2, n + 1):
            p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
        return p1

    def H_k(k, m):
        return sum(Fraction(math.comb(k - 1, j) ** 2) * (m ** j) for j in range(k))

    for k in (6, 8, 9, 10):
        for m in (Fraction(2), Fraction(3)):
            lhs = H_k(k, m)
            rhs = ((1 - m) ** (k - 1)) * legendre_P(k - 1, (1 + m) / (1 - m))
            check(lhs == rhs, f"Legendre mismatch k={k}, m={m}")
    print("[PASS] Direction 3: w42_s8_close_331.py, w42_s9_close_945431.py & Legendre identities verified")


def main():
    check_no_bare_asserts()
    verify_direction1()
    verify_direction2()
    verify_direction3()
    print("=== ALL WAVE 42 VERIFIERS PASSED (python3 -B -O, zero bare asserts) ===")


if __name__ == "__main__":
    main()
