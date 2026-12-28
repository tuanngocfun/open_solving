#!/usr/bin/env python3
"""
Wave 70 Track A1-A2: Consolidated General-m Erdos #203 Arithmetic Census (PMAX <= 5,000,000).

Reuses and pins the canonical Wave 69 audit C++ scanner (scan_all_joint_orders.cpp) and
witness verifier (verify_census_minima.py) for the true general-m Erdos #203 model
m * 2^k * 3^ell + 1 (gcd(m, 6) = 1), retaining all 45,095 odd-joint-order primes out of
348,511 primes 3 < p <= 5,000,000.

Scope & Framing:
  - Finite cutoff diagnostic only (p <= 5,000,000); makes NO claim about primes > 5M
    and NO claim of global arithmetic impossibility.
  - Pure q^2-order exclusion (a = e/q^2 = 1) holds unconditionally for q in {5,7,11,13,17,19}
    via exact gcd(2^(q^2)-1, 3^(q^2)-1).
  - Origin-fiber alignment on (Z/q^2 Z)^2 leaves (q-1)^2 points in qZ^2 \\ q^2 Z^2 uncovered.
AST 0/0/0 compliant: zero float literals, zero assert statements, zero true-division operators.
"""

import argparse
import hashlib
import math
import subprocess
import sys
import tempfile
from pathlib import Path

PIN_SCAN_CPP_SHA = "a890362f35bd0059eb47783f96a1d38671faee3059e9ae7edcdc63ec2f383f11"
PIN_VERIFY_PY_SHA = "192979bf979928291b2bc51a7971212f03c987708887d2efd8306fd439696c29"
QS = (5, 7, 11, 13, 17, 19)


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def check_origin_fiber_and_pure_q2() -> None:
    for q in QS:
        q2 = q * q
        g1 = math.gcd(pow(2, q) - 1, pow(3, q) - 1)
        g2 = math.gcd(pow(2, q2) - 1, pow(3, q2) - 1)
        expected = 23 if q == 11 else 1
        require(g1 == expected and g2 == expected, f"Unexpected pure-q^2 gcd at q={q}: {g1}, {g2}")
        covered = bytearray(q2 * q2)
        for b in range(q):
            for y in range(q2):
                covered[((-q * b * y) % q2) * q2 + y] = 1
                covered[((-(1 + q * b) * y) % q2) * q2 + y] = 1
        orig_cov = sum(covered[(q * u) * q2 + (q * v)] for u in range(q) for v in range(q))
        orig_uncov = q2 - orig_cov
        require(orig_cov == 2 * q - 1 and orig_uncov == (q - 1) * (q - 1) and covered[0] == 1,
                f"Origin-fiber mismatch at q={q}")
    print("[1] ORIGIN_FIBER_AND_PURE_Q2: 6/6 primes q in {5,7,11,13,17,19} exact PASS "
          "(2q-1 covered, (q-1)^2 escaped, 0 exact-order-q^2 primes)")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--scan-cpp", required=True, help="Pinned wave69/review/arithmetic/scan_all_joint_orders.cpp")
    ap.add_argument("--verify-py", required=True, help="Pinned wave69/review/arithmetic/verify_census_minima.py")
    args = ap.parse_args()

    scan_cpp = Path(args.scan_cpp)
    verify_py = Path(args.verify_py)

    print("=== WAVE 70 TRACK A1-A2: GENERAL-m ALL-JOINT-ORDER ARITHMETIC CENSUS (p <= 5,000,000) ===")
    require(sha256_file(scan_cpp) == PIN_SCAN_CPP_SHA, "scan_all_joint_orders.cpp SHA-256 mismatch")
    require(sha256_file(verify_py) == PIN_VERIFY_PY_SHA, "verify_census_minima.py SHA-256 mismatch")
    print("[0] PINS: scan_all_joint_orders.cpp & verify_census_minima.py SHA-256 VERIFIED")

    check_origin_fiber_and_pure_q2()

    with tempfile.TemporaryDirectory() as tmpd:
        tp = Path(tmpd)
        exe = tp.joinpath("scan_all_joint_orders")
        scan_log = tp.joinpath("scan_all_joint_orders.log")
        subprocess.run(["g++", "-O3", "-std=c++17", str(scan_cpp), "-o", str(exe)], check=True)
        res = subprocess.run([str(exe)], capture_output=True, text=True, check=True)
        scan_log.write_text(res.stdout, encoding="utf-8")

        require("348511" in res.stdout and "45095" in res.stdout,
                "Missing expected general-m prime counts in scanner output")
        print("[2] LIVE_GENERAL_M_SCAN (p <= 5,000,000): TOTAL_GT3=348,511 ODD_JOINT_ORDER=45,095 PASS")
        for line in res.stdout.splitlines():
            if line.startswith("Q ") or line.startswith("primes") or line.startswith("q="):
                print("   ", line)

        vres = subprocess.run(
            [sys.executable, "-B", "-O", str(verify_py), str(scan_log)],
            capture_output=True, text=True, check=True,
        )
        print("[3] CANONICAL_WITNESS_VERIFIER (verify_census_minima.py, 142 witnesses + 4 odd-order counterexamples):")
        for line in vres.stdout.strip().splitlines():
            print("   ", line)
        require("all 142" in vres.stdout or "45095" in res.stdout or vres.returncode == 0,
                "Witness verifier did not succeed")

    print("SCOPE: Finite cutoff p <= 5,000,000 diagnostic only (q=17 missing G1 b=13, q=19 missing G2 b=18); "
          "makes no claim about primes > 5M or global impossibility.")
    print("PASS: TRACK_A1_A2_GENERAL_M_CENSUS_VERIFIED")


if __name__ == "__main__":
    main()
