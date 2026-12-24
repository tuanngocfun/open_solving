#!/usr/bin/env python3
"""Wave 42 Specialist W42-S6:
Assemble, verify, and certify L = 2,940,537,600 = 2 * 1,470,268,800
= 2^8 * 3^3 * 5^2 * 7 * 11 * 13 * 17 (d(L) = 1,728).
Exact integers / fractions.Fraction, safe under python3 -B -O, zero bare asserts.
"""
import json
import math
import sys
import time
from fractions import Fraction as F
from pathlib import Path

BASE = Path("/working_dir/c_2e4e004295f7472d")
sys.path.insert(0, "/working_dir/c_39460fd2459116fe")
sys.path.insert(0, "/working_dir/c_ee61fbcc1949cd77")
sys.path.insert(0, "/working_dir/c_ee61fbcc1949cd77/w38_ref/w38audit/out/factorfree")

import w41_s4_joint as w41j
# Override binary path to locally compiled copy (sandbox policy requires local binary)
w41j.CPP_BIN = str(BASE / "core8_180_joint_local")

L0 = 1_470_268_800
L2 = 2_940_537_600
M_ODD = 105
M_ODD_DIVS = [1, 3, 5, 7, 15, 21, 35, 105]
OUT_GCD = BASE / "g_2940m.txt"


def need(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def strip_210(n):
    for p in (2, 3, 5, 7):
        while n % p == 0:
            n //= p
    return n


def sieve_primes(lo, hi):
    a = bytearray(b"\1") * (hi + 1)
    a[:2] = b"\0\0"
    for p in range(2, math.isqrt(hi) + 1):
        if a[p]:
            a[p * p :: p] = b"\0" * (((hi - p * p) // p) + 1)
    return [p for p in range(max(2, lo), hi + 1) if a[p]]


def vp_pow_minus_1(p, base, L):
    if base % p == 0 or p == 2:
        return 0
    ord_p = 1
    cur = base % p
    while cur != 1:
        cur = (cur * base) % p
        ord_p += 1
    if L % ord_p != 0:
        return 0
    x = pow(base, ord_p) - 1
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    q = L // ord_p
    while q % p == 0:
        q //= p
        v += 1
    return v


def vp_int(n, p):
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def load_split_factors(files, expected_mode, expected_a_vals):
    expected = {(a, m) for a in expected_a_vals for m in M_ODD_DIVS}
    got = {}
    cpu_tot = 0.0
    for fp in files:
        p = Path(fp)
        need(p.exists(), f"Missing factor file: {fp}")
        for line in p.read_text().splitlines():
            line = line.strip()
            if not line:
                continue
            left, _, comment = line.partition("#")
            parts = left.split()
            need(len(parts) == 6, f"Bad line: {line}")
            L_i, M_i, mode_i, a_i, m_i = map(int, parts[:5])
            g_hex = parts[5]
            need(L_i == L2 and M_i == M_ODD and mode_i == expected_mode,
                 f"Header mismatch in {line}")
            key = (a_i, m_i)
            need(key in expected and key not in got, f"Unexpected/dup key {key}")
            got[key] = int(g_hex, 16)
            for tok in comment.split():
                if tok.startswith("t_tot="):
                    cpu_tot += float(tok.split("=")[1])
    need(set(got.keys()) == expected,
         f"Incomplete keys: got {len(got)} vs expected {len(expected)}")
    prod = 1
    for v in got.values():
        prod *= v
    return prod, got, cpu_tot


def d_count(n):
    c = 1
    d = 2
    while d * d <= n:
        if n % d == 0:
            e = 0
            while n % d == 0:
                n //= d
                e += 1
            c *= (e + 1)
        d += 1
    if n > 1:
        c *= 2
    return c


def main():
    t0 = time.monotonic()
    # 1. Load G_{L0}
    line0 = (BASE / "g_1470m.txt").read_text().strip().split()
    need(int(line0[0]) == L0, "g_1470m.txt L mismatch")
    G0 = int(line0[1], 16)
    G0_stripped = strip_210(G0)

    # 2. Load F_1 (mode=1, a=0..7) and F_23 (mode=2, a=8)
    F1, f1_map, f1_cpu = load_split_factors(
        [BASE / "f1_a7.txt", BASE / "f1_a6.txt", BASE / "f1_a50.txt"],
        expected_mode=1,
        expected_a_vals=range(0, 8),
    )
    F23, f23_map, f23_cpu = load_split_factors(
        [BASE / "f23_105.txt", BASE / "f23_rest.txt"],
        expected_mode=2,
        expected_a_vals=[8],
    )

    # Verify pairwise coprimality of stripped parts
    need(math.gcd(G0_stripped, F1) == 1, "gcd(G0_stripped, F1) != 1")
    need(math.gcd(G0_stripped, F23) == 1, "gcd(G0_stripped, F23) != 1")
    need(math.gcd(F1, F23) == 1, "gcd(F1, F23) != 1")

    # LTE part for p | 210 at L2
    lte_210 = {}
    lte_prod = 1
    for p in (2, 3, 5, 7):
        v2 = vp_pow_minus_1(p, 2, L2)
        v3 = vp_pow_minus_1(p, 3, L2)
        vmin = min(v2, v3)
        lte_210[p] = (v2, v3, vmin)
        lte_prod *= p ** vmin

    G2 = G0_stripped * F1 * F23 * lte_prod
    d_L2 = d_count(L2)
    OUT_GCD.write_text(f"{L2} {G2:x}\n")
    print(
        f"ASSEMBLED L={L2} d(L)={d_L2} G_bits={G2.bit_length()} "
        f"G0_bits={G0.bit_length()} F1_bits={F1.bit_length()} F23_bits={F23.bit_length()} "
        f"f1_cpu={f1_cpu:.2f}s f23_cpu={f23_cpu:.2f}s lte={lte_210}",
        flush=True,
    )

    # 3. Thorough Verification
    tv0 = time.monotonic()
    need(math.gcd(G2, 6) == 1, "gcd(G2, 6) != 1")
    need(pow(2, L2, G2) == 1, "pow(2, L2, G2) != 1")
    need(pow(3, L2, G2) == 1, "pow(3, L2, G2) != 1")
    need(G2 % G0 == 0, "G0 does not divide G2")
    t_fermat = time.monotonic() - tv0

    tv1 = time.monotonic()
    primes = sieve_primes(5, 50_000)
    mismatches = []
    div_primes = 0
    for p in primes:
        exp_v = min(vp_pow_minus_1(p, 2, L2), vp_pow_minus_1(p, 3, L2))
        act_v = vp_int(G2, p)
        if exp_v != act_v:
            mismatches.append((p, exp_v, act_v))
        if act_v > 0:
            div_primes += 1
    t_lte = time.monotonic() - tv1
    need(len(mismatches) == 0, f"LTE mismatches: {mismatches[:10]}")

    ver = {
        "gcd_6": math.gcd(G2, 6),
        "pow2_mod_G": 1,
        "pow3_mod_G": 1,
        "G0_divides_G2": True,
        "fermat_s": round(t_fermat, 4),
        "primes_checked": len(primes),
        "lte_mismatches": len(mismatches),
        "div_primes_le_50k": div_primes,
        "lte_s": round(t_lte, 4),
    }
    print("VERIFY_GL:", json.dumps(ver), flush=True)

    # 4. Certify using W41-S4's C_10 (core8_180_joint C++ engine) at cut=1000 and cut=5000
    core8 = {5, 7, 11, 13, 19, 23, 31, 37}
    cert_results = {}
    for cut in (1000, 5000):
        print(f"\n--- W41-S4 C_10 (8-core M1=180 C++ Joint) cut={cut} ---", flush=True)
        rows, prim = w41j.extract_factorfree_state(L2, G2, cut)
        res = w41j.run_joint_core(L2, G2, rows, prim, core8, cut, label=f"L=2.94B C10 cut={cut}")
        cert_results[f"c10_cut{cut}"] = res
        print(json.dumps(res, default=str), flush=True)

    summary = {
        "L": L2,
        "L0": L0,
        "d_L": d_L2,
        "G_bits": G2.bit_length(),
        "G0_bits": G0.bit_length(),
        "F1_bits": F1.bit_length(),
        "F23_bits": F23.bit_length(),
        "f1_cpu_s": round(f1_cpu, 3),
        "f23_cpu_s": round(f23_cpu, 3),
        "total_split_cpu_s": round(f1_cpu + f23_cpu, 3),
        "lte_210": {str(k): list(v) for k, v in lte_210.items()},
        "verify": ver,
        "certifications": cert_results,
        "wall_verify_cert_s": round(time.monotonic() - t0, 3),
    }
    out_json = BASE / "results_2940m.json"
    out_json.write_text(json.dumps(summary, indent=2, default=str))
    print(f"\nSAVED {out_json}", flush=True)


if __name__ == "__main__":
    main()
