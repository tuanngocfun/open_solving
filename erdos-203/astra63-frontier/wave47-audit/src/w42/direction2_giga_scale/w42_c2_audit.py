#!/usr/bin/env python3
"""
Wave 42 Phase-2 Independent Cross-Domain Adversarial Council W42-C2
Direction 2 Auditor: W42-S5 (4.324B), W42-S6 (2.940B), W42-S7 (G_180, G_360, C10/C8_41_73).
Exact integers & fractions.Fraction, python3 -B -O, zero bare asserts.
"""
import math
import sys
import time
from fractions import Fraction as F
from pathlib import Path
import sympy as sp

sys.path.insert(0, "/working_dir/c_39460fd2459116fe")
import w41_s4_joint as w41j

def need(cond, msg):
    if not cond:
        raise ValueError(msg)

def load_hex_gcd(path, L_exp=None):
    return w41j.load_gcd(str(path), L_exp) if L_exp is not None else int(Path(path).read_text().strip().split()[-1], 16)

def strip_210(n):
    for p in (2, 3, 5, 7):
        while n % p == 0:
            n //= p
    return n

def vp_int(n, p):
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v

def vp_pow_minus_1_lte(p, base, L):
    if base % p == 0 or p == 2:
        return 0
    ord_p = 1
    cur = base % p
    while cur != 1:
        cur = (cur * base) % p
        ord_p += 1
    if L % ord_p != 0:
        return 0
    v = vp_int(pow(base, ord_p) - 1, p)
    v += vp_int(L // ord_p, p)
    return v

def check_lte_range(G, L, hi=50000):
    primes = list(sp.primerange(5, hi + 1))
    mismatches = []
    for p in primes:
        exp_v = min(vp_pow_minus_1_lte(p, 2, L), vp_pow_minus_1_lte(p, 3, L))
        got_v = vp_int(G, p)
        if exp_v != got_v:
            mismatches.append((p, exp_v, got_v))
    return len(primes), mismatches

def load_split_product(files, L_exp, M_odd=105):
    got = {}
    for fp in files:
        p = Path(fp)
        need(p.exists(), f"Missing split file: {fp}")
        for line in p.read_text().splitlines():
            line = line.strip()
            if not line:
                continue
            left = line.partition("#")[0].strip()
            parts = left.split()
            need(len(parts) == 6, f"Bad line in {fp}: {line}")
            L_i, M_i, mode_i, a_i, m_i = map(int, parts[:5])
            need(L_i == L_exp and M_i == M_odd, f"Header mismatch in {fp}: {line}")
            key = (mode_i, a_i, m_i)
            need(key not in got, f"Duplicate key {key} in {fp}")
            got[key] = int(parts[5], 16)
    prod = 1
    for v in got.values():
        prod *= v
    return len(got), prod

def exact_lte_210_part(L):
    res = 1
    for p in (2, 3, 5, 7):
        v = min(vp_pow_minus_1_lte(p, 2, L), vp_pow_minus_1_lte(p, 3, L))
        res *= (p ** v)
    return res

def run_cert(L, G, core, cut, label):
    rows, prim = w41j.extract_factorfree_state(L, G, cut)
    return w41j.run_joint_core(L, G, rows, prim, core, cut, label=label)

print("==========================================================================")
print("W42-C2 AUDIT 3: G_180, G_360 EXACT FACTORIZATIONS")
print("==========================================================================")
G180 = math.gcd(2**180 - 1, 3**180 - 1)
G360 = math.gcd(2**360 - 1, 3**360 - 1)
f180 = sp.factorint(G180)
f360 = sp.factorint(G360)
print(f"G_180 ({G180.bit_length()} bits) = {G180}")
print(f"  {len(f180)} distinct primes: {dict(sorted(f180.items()))}")
print(f"G_360 ({G360.bit_length()} bits) = {G360}")
print(f"  {len(f360)} distinct primes: {dict(sorted(f360.items()))}")

print("\n==========================================================================")
print("W42-C2 AUDIT 1: W42-S5 (L = 4,324,320,000)")
print("==========================================================================")
L4 = 4_324_320_000
L2 = 2_162_160_000
s5_dir = Path("/working_dir/c_60c2779fa0afe659")
G4 = load_hex_gcd(s5_dir / "g_4324m.txt", L4)
G2 = load_hex_gcd(s5_dir / "g_2162m.txt", L2)
print(f"L4 = {L4:,} | d(L4) = {sp.divisor_count(L4)} | bits(G4) = {G4.bit_length()} | bits(G2) = {G2.bit_length()}")
need(math.gcd(G4, 6) == 1, "gcd(G4, 6) != 1")
need(pow(2, L4, G4) == 1, "2^L4 != 1 mod G4")
need(pow(3, L4, G4) == 1, "3^L4 != 1 mod G4")
need(G4 % G2 == 0, "G2 does not divide G4")
n_pr, mm4 = check_lte_range(G4, L4, 50000)
print(f"  Basic checks: gcd(G4,6)=1, 2^L4==1, 3^L4==1, G2|G4 => ALL OK")
print(f"  LTE valuations 5<=p<=50,000 ({n_pr} primes): mismatches = {len(mm4)} {mm4[:5]}")

s5_files = [
    s5_dir / "p_4324_m2_105.txt",
    s5_dir / "p_4324_m2_35.txt",
    s5_dir / "p_4324_m2_rest.txt",
    s5_dir / "p_4324_m1_7_105.txt",
    s5_dir / "p_4324_m1_rest.txt",
]
n_keys_s5, prod_s5 = load_split_product(s5_files, L4, 105)
lte210_L4 = exact_lte_210_part(L4)
reconstructed_G4 = G2 * (lte210_L4 // exact_lte_210_part(L2)) * prod_s5
# Also check stripped equality
exact_eq_s5 = (strip_210(G4) == strip_210(G2) * strip_210(prod_s5)) and (G4 == reconstructed_G4)
print(f"  Split factor reconstruction ({n_keys_s5} keys): exact G4 == reconstructed? {exact_eq_s5}")
if not exact_eq_s5:
    print(f"    strip_210 match: {strip_210(G4) == strip_210(G2) * strip_210(prod_s5)}")
    print(f"    G4 // recon = {G4 // reconstructed_G4 if G4 % reconstructed_G4 == 0 else 'N/A'}, recon // G4 = {reconstructed_G4 // G4 if reconstructed_G4 % G4 == 0 else 'N/A'}")

print("\n==========================================================================")
print("W42-C2 AUDIT 2: W42-S6 (L = 2,940,537,600)")
print("==========================================================================")
L2940 = 2_940_537_600
L1470 = 1_470_268_800
s6_dir = Path("/working_dir/c_2e4e004295f7472d")
G2940 = load_hex_gcd(s6_dir / "g_2940m.txt", L2940)
G1470 = load_hex_gcd(s6_dir / "g_1470m.txt", L1470)
print(f"L2940 = {L2940:,} | d(L2940) = {sp.divisor_count(L2940)} | bits(G2940) = {G2940.bit_length()} | bits(G1470) = {G1470.bit_length()}")
need(math.gcd(G2940, 6) == 1, "gcd(G2940, 6) != 1")
need(pow(2, L2940, G2940) == 1, "2^L2940 != 1 mod G2940")
need(pow(3, L2940, G2940) == 1, "3^L2940 != 1 mod G2940")
need(G2940 % G1470 == 0, "G1470 does not divide G2940")
n_pr6, mm6 = check_lte_range(G2940, L2940, 50000)
print(f"  Basic checks: gcd(G2940,6)=1, 2^L2940==1, 3^L2940==1, G1470|G2940 => ALL OK")
print(f"  LTE valuations 5<=p<=50,000 ({n_pr6} primes): mismatches = {len(mm6)} {mm6[:5]}")

s6_files = [
    s6_dir / "f1_a7.txt",
    s6_dir / "f1_a6.txt",
    s6_dir / "f1_a50.txt",
    s6_dir / "f23_105.txt",
    s6_dir / "f23_rest.txt",
]
n_keys_s6, prod_s6 = load_split_product(s6_files, L2940, 105)
lte210_L2940 = exact_lte_210_part(L2940)
reconstructed_G2940 = G1470 * (lte210_L2940 // exact_lte_210_part(L1470)) * prod_s6
exact_eq_s6 = (strip_210(G2940) == strip_210(G1470) * strip_210(prod_s6)) and (G2940 == reconstructed_G2940)
print(f"  Split factor reconstruction ({n_keys_s6} keys): exact G2940 == reconstructed? {exact_eq_s6}")

print("\n==========================================================================")
print("W42-C2 CERTIFICATION REPLAY (W42-S5, W42-S6, W42-S7)")
print("==========================================================================")
C8 = {5, 7, 11, 13, 19, 23, 31, 37}
C10 = {5, 7, 11, 13, 19, 23, 31, 37, 61, 73}
C8_41_73 = {5, 7, 11, 13, 19, 23, 31, 37, 41, 73}

import subprocess as _sp
def _safe_resolve(self, queries):
    missing = []
    seen = set()
    for mode, s1, s2 in queries:
        if s2 < s1:
            s1, s2 = s2, s1
        key = (mode, s1, s2)
        if key not in self.cache and key not in seen:
            seen.add(key)
            missing.append(key)
    if not missing:
        return 0.0
    lines = [f"{self.M} {len(self.norms)}"]
    for p, e, a, b in self.norms:
        lines.append(f"{p} {e} {a} {b}")
    lines.append(str(len(missing)))
    for mode, s1, s2 in missing:
        lines.append(f"{mode} {s1[0]} {s1[1]} {s1[2]} {s2[0]} {s2[1]} {s2[2]}")
    payload = "\n".join(lines).encode()
    t0 = time.monotonic()
    proc = _sp.run([w41j.CPP_BIN], input=payload, capture_output=True, check=True)
    dt = time.monotonic() - t0
    out_lines = [ln.strip() for ln in proc.stdout.decode().splitlines() if ln.strip()]
    need(len(out_lines) == len(missing), f"Output count mismatch: {len(out_lines)} vs {len(missing)}")
    for key, ln in zip(missing, out_lines):
        parts = ln.split()
        if len(parts) == 4:
            num_s, den_s, _, to_s = parts
            need(int(to_s) == 0, f"TIMEOUT on query {key}")
        elif len(parts) == 3:
            num_s, den_s, _ = parts
        else:
            raise ValueError(f"Bad oracle line: {ln}")
        self.cache[key] = F(int(num_s), int(den_s))
    return dt
w41j.CppCoreOracle.resolve = _safe_resolve
w41j.CPP_BIN = "/working_dir/c_39460fd2459116fe/core_cmax_joint"

for label, L, G, core, cut, expected in [
    ("W42-S5 C10 cut=1000", L4, G4, C10, 1000, F(271394429027, 285405120000)),
    ("W42-S5 C10 cut=5000", L4, G4, C10, 5000, F(1764000244313, 1855133280000)),
    ("W42-S6 C8  cut=1000", L2940, G2940, C8, 1000, F(20232934067833, 20377925568000)),
    ("W42-S6 C8  cut=5000", L2940, G2940, C8, 5000, F(6613803761443, 6662014128000)),
]:
    res = run_cert(L, G, core, cut, label)
    got = res["tot_joint_full"]
    ok = (got == expected)
    print(f"  {label}: got={got} ({float(got):.12f}) | match={ok} | cv_min={res['cv_min']} | cv_max={res['cv_max']} | t={res['total_s']}s")

# BONUS sharpening on L = 2,940,537,600 at cut=5000
for label, core in [("BONUS L2940 C10 cut=5000", C10), ("BONUS L2940 C8_41_73 cut=5000", C8_41_73)]:
    res = run_cert(L2940, G2940, core, 5000, label)
    got = res["tot_joint_full"]
    print(f"  {label}: got={got} ({float(got):.12f}) | margin={float(F(1)-got):.9f} | cv_min={res['cv_min']} | cv_max={res['cv_max']} | t={res['total_s']}s")

# Check W42-S7 1.081B and 1.470B C8_41_73 bounds
for L_b, p_b in [(1_081_080_000, "/working_dir/c_0e8738e55bd2767e/g_1081m.txt"), (1_470_268_800, "/working_dir/c_2e4e004295f7472d/g_1470m.txt")]:
    G_b = load_hex_gcd(p_b, L_b)
    res = run_cert(L_b, G_b, C8_41_73, 5000, f"W42-S7 {L_b} C8_41_73")
    got = res["tot_joint_full"]
    print(f"  W42-S7 L={L_b:,} C8_41_73 cut=5000: got={got} ({float(got):.12f}) | cv_min={res['cv_min']} | cv_max={res['cv_max']} | t={res['total_s']}s")
