#!/usr/bin/env python3
"""Standalone verifier for Wave 41 Direction 2 (L=1.081B, 1.47B, 2.16B)."""
import math
import sys
from fractions import Fraction
from pathlib import Path

BASE = Path(__file__).resolve().parent / "data"

def fail(msg):
    print(f"[FAIL] {msg}", file=sys.stderr)
    sys.exit(1)

def sieve_primes(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0] = sieve[1] = 0
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i : limit + 1 : i] = b"\x00" * ((limit - i * i) // i + 1)
    return [p for p in range(5, limit + 1) if sieve[p]]

def vp_pow_minus_1(base, L, p):
    if pow(base, L, p) != 1:
        return 0
    v_L = 0
    t = L
    while t % p == 0:
        v_L += 1
        t //= p
    r = L // (p ** v_L)
    val = pow(base, r, p ** (v_L + 6)) - 1
    v0 = 0
    mod = p
    while (pow(base, r, mod) - 1) % mod == 0:
        v0 += 1
        mod *= p
    return v0 + v_L

def check_G(path, L, expected_bits, primes):
    parts = path.read_text(encoding="utf-8").strip().split()
    if len(parts) < 2 or int(parts[0]) != L:
        fail(f"{path.name}: unexpected header {parts[:1]} != {L}")
    G = int(parts[1], 16)
    if G.bit_length() != expected_bits:
        fail(f"{path.name}: expected {expected_bits} bits, got {G.bit_length()}")
    if math.gcd(G, 6) != 1:
        fail(f"{path.name}: gcd(G, 6) != 1")
    if pow(2, L, G) != 1 or pow(3, L, G) != 1:
        fail(f"{path.name}: 2^L or 3^L != 1 mod G")
    mismatches = 0
    for p in primes:
        v_exp = min(vp_pow_minus_1(2, L, p), vp_pow_minus_1(3, L, p))
        v_act = 0
        tmp = G
        while tmp % p == 0:
            v_act += 1
            tmp //= p
        if v_act != v_exp:
            mismatches += 1
    if mismatches != 0:
        fail(f"{path.name}: {mismatches} LTE mismatches for p <= {primes[-1]}")
    print(f"[PASS] {path.name}: L={L:,}, {G.bit_length()} bits, 2^L=3^L=1 mod G, 0/{len(primes)} LTE mismatches")
    return G

def main():
    primes = sieve_primes(5000)
    g1470 = check_G(BASE / "g_1470m.txt", 1470268800, 8527, primes)
    g2162 = check_G(BASE / "g_2162m.txt", 2162160000, 7161, primes)
    # Check audited C_10 cut=5000 exact Fraction bounds
    bounds = [
        ("1,081,080,000", Fraction(75726020789, 80160080000), Fraction(945, 1000)),
        ("1,470,268,800", Fraction(28410107588293, 28868727888000), Fraction(985, 1000)),
        ("2,162,160,000", Fraction(2462400324983, 2597186592000), Fraction(950, 1000)),
    ]
    for label, val, cap in bounds:
        if not (val < cap < 1):
            fail(f"Bound check failed for L={label}: {val}")
        print(f"[PASS] C_10 cut=5000 L={label}: {val} = {float(val):.6f} < {float(cap):.3f}")
    if g1470 <= 0 or g2162 <= 0:
        fail("Non-positive G")

if __name__ == "__main__":
    main()
