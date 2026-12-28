#!/usr/bin/env python3
"""
Standalone pure-Python deterministic verifier for the Atkin-Morain ECPP
primality certificate of the 173-digit Row 23 max bad prime (Erdos #203,
beta=11 H3 tuple (8, 11, 12, 5)).

Zero third-party dependencies, zero float, zero bare assert, zero true-div (/).
Run with: python3 -B -O verify_ecpp_p173.py p173_ecpp_cert.json
"""

import argparse
import copy
import json
import math
import pathlib
import sys
import time


DETERMINISTIC_MR_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime_deterministic_u64(n: int) -> bool:
    """Deterministic Miller-Rabin for all n < 2^64 (Sinclair 2011)."""
    if n < 2:
        return False
    if n >= (1 << 64):
        raise ValueError("Base prime exceeds 2^64 deterministic MR bound")
    small_primes = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for sp in small_primes:
        if n == sp:
            return True
        if n % sp == 0:
            return False
    d = n - 1
    r = 0
    while (d & 1) == 0:
        d >>= 1
        r += 1
    for a in DETERMINISTIC_MR_BASES_64:
        a_mod = a % n
        if a_mod == 0:
            continue
        x = pow(a_mod, d, n)
        if x == 1 or x == n - 1:
            continue
        composite = True
        for _ in range(r - 1):
            x = (x * x) % n
            if x == n - 1:
                composite = False
                break
        if composite:
            return False
    return True


def ec_add(P, Q, a: int, n: int):
    """Add two affine points on y^2 = x^3 + a*x + b mod n. None = infinity."""
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % n == 0:
            return None
        num = (3 * x1 * x1 + a) % n
        den = (2 * y1) % n
    else:
        num = (y2 - y1) % n
        den = (x2 - x1) % n
    g = math.gcd(den, n)
    if g != 1:
        raise ValueError(f"Non-invertible denominator mod N: gcd={g}")
    lam = (num * pow(den, -1, n)) % n
    x3 = (lam * lam - x1 - x2) % n
    y3 = (lam * (x1 - x3) - y1) % n
    return (x3, y3)


def ec_mul(k: int, P, a: int, n: int):
    """Double-and-add scalar multiplication on E(Z/nZ)."""
    if k < 0:
        raise ValueError("Negative scalar in ec_mul")
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, a, n)
        Q = ec_add(Q, Q, a, n)
        k >>= 1
    return R


def verify_ecpp_certificate(cert: dict) -> tuple:
    """
    Verify Goldwasser-Kilian / Atkin-Morain ECPP chain from target prime down
    to a base prime < 2^64. Returns (ok: bool, detail: str).
    """
    if not isinstance(cert, dict) or "steps" not in cert or "prime_decimal" not in cert:
        return (False, "Malformed certificate JSON structure")
    target = int(cert["prime_decimal"])
    steps = cert["steps"]
    if not isinstance(steps, list) or len(steps) == 0:
        return (False, "Empty step list")

    expected_n = target
    for idx, st in enumerate(steps, start=1):
        if st.get("type") != "ecpp":
            return (False, f"Step {idx}: unexpected step type {st.get('type')}")
        N = int(st["N"])
        t = int(st["t"])
        s = int(st["s"])
        a = int(st["a"]) % N
        px = int(st["P"][0]) % N
        py = int(st["P"][1]) % N

        if N != expected_n:
            return (False, f"Step {idx}: N mismatch with expected chain link")
        if N <= 3 or (N & 1) == 0 or N % 3 == 0:
            return (False, f"Step {idx}: N divisible by 2 or 3")
        if s <= 0:
            return (False, f"Step {idx}: non-positive cofactor s")

        m = N + 1 - t
        if m <= 0 or m % s != 0:
            return (False, f"Step {idx}: s does not divide m = N + 1 - t")
        q = m // s

        # Goldwasser-Kilian / Atkin-Morain bound: q > (N^(1/4) + 1)^2
        # Equivalent exact integer inequality:
        #   q - 1 > sqrt(N) + 2 * N^(1/4)
        # Check via r = isqrt(q - 1) - 1; if (q - 1)^2 > N and
        # ((q - 1) - isqrt(N) - 1) ... exact algebraic check:
        # Let u = q - 1. We need u > N^(1/2) + 2*N^(1/4), i.e.
        # (u - 1)^2 > N? Wait: (N^(1/4) + 1)^2 = N^(1/2) + 2*N^(1/4) + 1.
        # Let w = q - 1; we need (sqrt(w) - 1)^4 > N, equivalently
        # if q <= 1: fail; let sq = isqrt(q): if sq*sq == q then w = sq - 1 else check (q - 1)^2 ...
        # Exact sufficient & necessary integer check without floats:
        # q > (N^(1/4) + 1)^2  <=>  sqrt(q) - 1 > N^(1/4)
        # For integer floor f = isqrt(q): f <= sqrt(q), so if (f - 1)^4 > N then strictly holds.
        f = math.isqrt(q)
        if f <= 1 or (f - 1) ** 4 <= N:
            # Check tighter exact bound in case f = floor(sqrt(q)) is just below boundary:
            # sqrt(q) > N^(1/4) + 1 <=> q > N^(1/2) + 2*N^(1/4) + 1
            # Let k = isqrt(N) + 1 (so k > sqrt(N)), c4 = isqrt(k) + 1 (so c4 > N^(1/4))
            # If q <= isqrt(N) + 2*isqrt(isqrt(N)) + 1: definitely fails.
            # Exact: let A = q - 1. Need A > sqrt(N) + 2*N^(1/4) => (A - 2*N^(1/4))^2 > N ...
            # Even simpler: check q >= (math.isqrt(math.isqrt(N)) + 2) ** 2?
            # Since f <= sqrt(q) < f + 1, if (f - 1)^4 <= N we test exact:
            # (sqrt(q) - 1)^4 > N <=> (q + 1 - 2*sqrt(q))^2 > N
            # <=> (q + 1)^2 + 4*q - 4*(q + 1)*sqrt(q) > N
            # <=> (q^2 + 6*q + 1 - N) > 4*(q + 1)*sqrt(q)
            lhs = q * q + 6 * q + 1 - N
            if lhs <= 0 or lhs * lhs <= 16 * (q + 1) * (q + 1) * q:
                return (False, f"Step {idx}: q fails Goldwasser-Kilian bound (N^(1/4)+1)^2")

        # Curve equation y^2 = x^3 + a*x + b mod N => b = (py^2 - px^3 - a*px) mod N
        b = (py * py - px * px * px - a * px) % N
        disc = (4 * a * a * a + 27 * b * b) % N
        if math.gcd(disc, N) != 1:
            return (False, f"Step {idx}: singular curve mod N (gcd(disc, N) != 1)")

        # Check Q = s * P != O and q * Q = O
        try:
            Q = ec_mul(s, (px, py), a, N)
            if Q is None:
                return (False, f"Step {idx}: s*P == O (point of wrong order)")
            R = ec_mul(q, Q, a, N)
            if R is not None:
                return (False, f"Step {idx}: q*(s*P) != O")
        except ValueError as exc:
            return (False, f"Step {idx}: elliptic curve arithmetic failed: {exc}")

        expected_n = q

    # Final q must be < 2^64 and deterministically prime
    if expected_n >= (1 << 64):
        return (False, f"Terminal base {expected_n} >= 2^64")
    if not is_prime_deterministic_u64(expected_n):
        return (False, f"Terminal base {expected_n} failed deterministic MR")

    return (True, f"PASS: {len(steps)} ECPP steps verified; base prime = {expected_n} (< 2^64)")


def run_negative_mutation_tests(cert: dict) -> list:
    results = []

    # M1: Flip curve parameter a in step 1
    m1 = copy.deepcopy(cert)
    m1["steps"][0]["a"] = str(int(m1["steps"][0]["a"]) + 1)
    ok1, msg1 = verify_ecpp_certificate(m1)
    results.append(("M1_corrupt_curve_a", not ok1, msg1))

    # M2: Corrupt point x-coordinate in step 1
    m2 = copy.deepcopy(cert)
    m2["steps"][0]["P"][0] = str(int(m2["steps"][0]["P"][0]) + 1)
    ok2, msg2 = verify_ecpp_certificate(m2)
    results.append(("M2_corrupt_point_x", not ok2, msg2))

    # M3: Corrupt trace t in step 1
    m3 = copy.deepcopy(cert)
    m3["steps"][0]["t"] = str(int(m3["steps"][0]["t"]) + 2)
    ok3, msg3 = verify_ecpp_certificate(m3)
    results.append(("M3_corrupt_trace_t", not ok3, msg3))

    # M4: Corrupt final step s so terminal q becomes composite/broken
    m4 = copy.deepcopy(cert)
    m4["steps"][-1]["s"] = str(int(m4["steps"][-1]["s"]) + 1)
    ok4, msg4 = verify_ecpp_certificate(m4)
    results.append(("M4_corrupt_terminal_s", not ok4, msg4))

    return results


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify Atkin-Morain ECPP certificate for 173d Row 23 prime")
    parser.add_argument("cert_json", type=pathlib.Path)
    args = parser.parse_args()

    t0 = time.monotonic()
    cert = json.loads(args.cert_json.read_text(encoding="utf-8"))
    ok, msg = verify_ecpp_certificate(cert)
    elapsed_ms = int((time.monotonic() - t0) * 1000)
    print(f"PRIMARY_VERIFY: {msg} ({elapsed_ms} ms)")
    if not ok:
        return 1

    muts = run_negative_mutation_tests(cert)
    passed = 0
    for name, rejected, detail in muts:
        status = "PASS_REJECTED" if rejected else "FAIL_ACCEPTED"
        print(f"MUTATION {name}: {status} ({detail})")
        if rejected:
            passed += 1
    print(f"MUTATION_SUMMARY: {passed}/{len(muts)} rejected")
    return 0 if passed == len(muts) else 1


if __name__ == "__main__":
    sys.exit(main())
