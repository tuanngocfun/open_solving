#!/usr/bin/env python3
"""Wave 68 Track A4: 100% Deterministic Primality Certification of all 155 distinct
moduli q in the pinned 48-row / 511-pair H3 census (historical_cache_w66.json).
AST 0/0/0: zero floats, zero bare asserts, zero true-division operators.
"""
import ast
import hashlib
import json
import subprocess
import sys
from pathlib import Path

# Sinclair (2011) deterministic 7-base Miller-Rabin for all n < 2^64
MR_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
PIN_ECPP_SHA256 = "d91701512bcea764d73354a96bf83516817b93f6be6a50cfa0650c1736b7b65e"


def is_prime_det_lt_2_64(n):
    if n < 2 or n >= (1 << 64):
        raise ValueError("Out of deterministic 2^64 domain")
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in MR_BASES_64:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        witness = True
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                witness = False
                break
        if witness:
            return False
    return True


def gp_aprcl_isprime(primes_ge_64):
    expr = "; ".join(f"print({q}, \"=\", isprime({q}, 2))" for q in primes_ge_64)
    proc = subprocess.run(
        ["gp", "-q", "-f"],
        input=expr + "\nquit\n",
        text=True,
        capture_output=True,
        check=True,
    )
    results = {}
    for line in proc.stdout.splitlines():
        line = line.strip()
        if "=" in line:
            k, v = line.split("=", 1)
            results[int(k.strip())] = int(v.strip())
    return results


def main():
    if len(sys.argv) < 3:
        raise SystemExit("Usage: verify_w68_155_primality.py <historical_cache_w66.json> <p173_ecpp_cert.json>")
    cache_path = Path(sys.argv[1])
    ecpp_path = Path(sys.argv[2])

    src = Path(__file__).read_text(encoding="utf-8")
    tree = ast.parse(src)
    n_float = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, float))
    n_assert = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert))
    n_div = sum(1 for n in ast.walk(tree) if isinstance(n, ast.BinOp) and isinstance(n.op, ast.Div))
    if n_float or n_assert or n_div:
        raise RuntimeError(f"AST hygiene failed: {n_float}/{n_assert}/{n_div}")

    cache = json.loads(cache_path.read_text(encoding="utf-8"))
    by_row = {}
    all_q = set()
    for entry in cache["tested"]:
        row_id, shp, q, m, status, dets = entry
        all_q.add(q)
        by_row.setdefault(row_id, set()).add(q)

    row_maxima = {max(qs) for qs in by_row.values()}
    lt64 = sorted(q for q in all_q if q < (1 << 64))
    ge64 = sorted(q for q in all_q if q >= (1 << 64))
    nonmax_lt64 = [q for q in lt64 if q not in row_maxima]
    max_lt64 = [q for q in lt64 if q in row_maxima]
    nonmax_ge64 = [q for q in ge64 if q not in row_maxima]
    max_ge64 = [q for q in ge64 if q in row_maxima]

    lt64_prime = sum(1 for q in lt64 if is_prime_det_lt_2_64(q))
    if lt64_prime != len(lt64):
        raise RuntimeError("Composite found below 2^64")

    aprcl = gp_aprcl_isprime(ge64)
    ge64_prime = sum(1 for q in ge64 if aprcl.get(q) == 1)
    if ge64_prime != len(ge64):
        raise RuntimeError("APR-CL failed for q >= 2^64")

    ecpp_sha = hashlib.sha256(ecpp_path.read_bytes()).hexdigest()
    if ecpp_sha != PIN_ECPP_SHA256:
        raise RuntimeError(f"ECPP cert SHA-256 mismatch: {ecpp_sha}")

    print("AST_HYGIENE: 0/0/0 PASS")
    print(f"DISTINCT_MODULI: {len(all_q)} (rows={len(by_row)}, pairs={len(cache['tested'])})")
    print(f"LT_2_64_DET_MR7: {lt64_prime}/{len(lt64)} PRIME (nonmax={len(nonmax_lt64)}, row_max={len(max_lt64)}, largest_nonmax={max(nonmax_lt64)})")
    print(f"GE_2_64_APRCL: {ge64_prime}/{len(ge64)} PRIME (nonmax={len(nonmax_ge64)}, row_max={len(max_ge64)}, max_digits={len(str(max(ge64)))})")
    print(f"ECPP_P173_PIN: OK ({ecpp_sha})")
    print(f"PRIMALITY_155_SUMMARY: {lt64_prime + ge64_prime}/{len(all_q)} DETERMINISTICALLY PROVED PRIME | Erdos_203=OPEN")


if __name__ == "__main__":
    main()
