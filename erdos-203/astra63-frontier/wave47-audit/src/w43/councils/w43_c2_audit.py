#!/usr/bin/env python3
"""
Wave 43 Phase-2 Independent Cross-Domain Adversarial Council W43-C2
Direction 2 Auditor: W43-S5 (8.648B), W43-S6 (5.881B), W43-S7 (G_540/720/1080 + core_cmax_joint_v2).
Exact integers & fractions.Fraction, python3 -B -O, zero bare asserts.
"""
import math
import random
import subprocess
import sys
import time
from fractions import Fraction as F
from pathlib import Path
import sympy as sp

sys.path.insert(0, "/working_dir/c_39460fd2459116fe")
import w41_s4_joint as w41j

CPP_V2 = "/working_dir/c_39460fd2459116fe/core_cmax_joint_v2"


def need(cond, msg):
    if not cond:
        raise ValueError(msg)


def load_hex_gcd(path, L_exp=None):
    if L_exp is not None:
        return w41j.load_gcd(str(path), L_exp)
    return int(Path(path).read_text().strip().split()[-1], 16)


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


def exact_lte_210_part(L):
    res = 1
    for p in (2, 3, 5, 7):
        v = min(vp_pow_minus_1_lte(p, 2, L), vp_pow_minus_1_lte(p, 3, L))
        res *= (p ** v)
    return res


def check_lte_range(G, L, hi=50000):
    primes = list(sp.primerange(5, hi + 1))
    mismatches = []
    for p in primes:
        exp_v = min(vp_pow_minus_1_lte(p, 2, L), vp_pow_minus_1_lte(p, 3, L))
        got_v = vp_int(G, p)
        if exp_v != got_v:
            mismatches.append((p, exp_v, got_v))
    return len(primes), mismatches


def load_split_factors(files, L_exp, M_odd=105):
    got = {}
    for fp in files:
        p = Path(fp)
        need(p.exists(), f"Missing split file: {fp}")
        for line in p.read_text().splitlines():
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            left = line.partition("#")[0].strip()
            parts = left.split()
            need(len(parts) == 6, f"Bad line in {fp}: {line}")
            L_i, M_i, mode_i, a_i, m_i = map(int, parts[:5])
            need(L_i == L_exp and M_i == M_odd, f"Header mismatch in {fp}: {line}")
            key = (mode_i, a_i, m_i)
            need(key not in got, f"Duplicate key {key} in {fp}")
            got[key] = int(parts[5], 16)
    return got


def check_pairwise_coprime(factors_dict):
    items = list(factors_dict.items())
    bad = []
    for i in range(len(items)):
        k1, v1 = items[i]
        for j in range(i + 1, len(items)):
            k2, v2 = items[j]
            g = math.gcd(v1, v2)
            if g != 1:
                bad.append((k1, k2, g))
    return bad


# Monkeypatch CppCoreOracle.resolve to safely parse 3 or 4 columns & enforce timed_out == 0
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
    proc = subprocess.run([w41j.CPP_BIN], input=payload, capture_output=True, check=True)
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
w41j.CPP_BIN = CPP_V2


def run_cert(L, G, core, cut, label):
    rows, prim = w41j.extract_factorfree_state(L, G, cut)
    return w41j.run_joint_core(L, G, rows, prim, core, cut, label=label)


def fuzz_core_cmax_v2(num_trials=12):
    rng = random.Random(20261223)
    mismatches = 0
    total_queries = 0
    for t in range(num_trials):
        M = rng.choice([6, 10, 12, 15, 20])
        n_anchors = rng.randint(3, 5)
        anchors = []
        for i in range(n_anchors):
            p = 100 + i
            e = rng.choice([M, M // 2 if M % 2 == 0 else M, M])
            a = rng.randint(0, e - 1)
            b = rng.randint(0, e - 1)
            if a == 0 and b == 0:
                a = 1
            anchors.append((p, e, a, b))
        queries = []
        for _ in range(4):
            mode = rng.choice([0, 1])
            g1 = rng.choice([1, 2, 3, 5])
            if M % g1 != 0:
                g1 = 1
            a1 = rng.randint(0, g1 - 1)
            b1 = rng.randint(0, g1 - 1)
            if g1 > 1 and a1 == 0 and b1 == 0:
                a1 = 1
            if mode == 1:
                g2 = rng.choice([1, 2, 3, 5])
                if M % g2 != 0:
                    g2 = 1
                a2 = rng.randint(0, g2 - 1)
                b2 = rng.randint(0, g2 - 1)
                if g2 > 1 and a2 == 0 and b2 == 0:
                    a2 = 1
            else:
                g2, a2, b2 = 1, 0, 0
            queries.append((mode, g1, a1, b1, g2, a2, b2))
        lines = [f"{M} {len(anchors)}"]
        for p, e, a, b in anchors:
            lines.append(f"{p} {e} {a} {b}")
        lines.append(str(len(queries)))
        for q in queries:
            lines.append(" ".join(map(str, q)))
        payload = "\n".join(lines).encode()

        p_fast = subprocess.run([CPP_V2, "0", "0"], input=payload, capture_output=True, check=True)
        p_brute = subprocess.run([CPP_V2, "0", "1"], input=payload, capture_output=True, check=True)
        o_fast = [ln.strip().split() for ln in p_fast.stdout.decode().splitlines() if ln.strip()]
        o_brute = [ln.strip().split() for ln in p_brute.stdout.decode().splitlines() if ln.strip()]
        need(len(o_fast) == len(o_brute) == len(queries), f"Fuzz trial {t} line count mismatch")
        for qi, (rf, rb) in enumerate(zip(o_fast, o_brute)):
            nf, df, vf, tf = map(int, rf)
            nb, db, vb, tb = map(int, rb)
            need(tf == 0 and tb == 0, f"Fuzz trial {t} q={qi} timed out")
            total_queries += 1
            if F(nf, df) != F(nb, db):
                print(f"  MISMATCH trial={t} q={qi}: fast={nf}/{df} vs brute={nb}/{db}")
                mismatches += 1
    return num_trials, total_queries, mismatches


print("==========================================================================")
print("W43-C2 AUDIT 3A: G_540, G_720, G_1080 PRIME DECOMPOSITIONS")
print("==========================================================================")
G360 = math.gcd(2**360 - 1, 3**360 - 1)
f360 = dict(sorted(sp.factorint(G360).items()))
for L_s in (540, 720, 1080):
    Gs = math.gcd(2**L_s - 1, 3**L_s - 1)
    fs = dict(sorted(sp.factorint(Gs).items()))
    added = {p: e for p, e in fs.items() if p not in f360}
    print(f"G_{L_s} ({Gs.bit_length()} bits, {len(fs)} primes) = {fs}")
    if L_s == 720:
        print(f"  Added primes over G_360: {added}")
        need(set(added.keys()) == {17, 97, 577}, f"Unexpected primes added in G_720: {added}")

print("\n==========================================================================")
print("W43-C2 AUDIT 3B: DIFFERENTIAL FUZZ TEST OF core_cmax_joint_v2 vs brute=1")
print("==========================================================================")
n_tr, n_q, n_mm = fuzz_core_cmax_v2(12)
print(f"  Fuzz trials={n_tr}, total_queries={n_q}, mismatches={n_mm}")
need(n_mm == 0, f"core_cmax_joint_v2 fuzz test had {n_mm} mismatches!")

print("\n==========================================================================")
print("W43-C2 AUDIT 1: W43-S5 (L = 8,648,640,000)")
print("==========================================================================")
L8 = 8_648_640_000
L4 = 4_324_320_000
s5_dir = Path("/working_dir/c_60c2779fa0afe659")
G8 = load_hex_gcd(s5_dir / "g_8648m.txt", L8)
G4 = load_hex_gcd(s5_dir / "g_4324m.txt", L4)
print(f"L8 = {L8:,} | d(L8) = {sp.divisor_count(L8)} | bits(G8) = {G8.bit_length()} | bits(G4) = {G4.bit_length()}")
need(math.gcd(G8, 6) == 1, "gcd(G8, 6) != 1")
need(pow(2, L8, G8) == 1, "2^L8 != 1 mod G8")
need(pow(3, L8, G8) == 1, "3^L8 != 1 mod G8")
need(G8 % G4 == 0, "G4 does not divide G8")
n_pr8, mm8 = check_lte_range(G8, L8, 50000)
print(f"  Basic checks OK | LTE 5<=p<=50,000: {n_pr8} primes, {len(mm8)} mismatches")
need(len(mm8) == 0, f"LTE mismatches on G8: {mm8[:5]}")

s5_files = [
    s5_dir / "p_8648_m2_105.txt",
    s5_dir / "p_8648_m2_35.txt",
    s5_dir / "p_8648_m2_21_15.txt",
    s5_dir / "p_8648_m2_small.txt",
    s5_dir / "p_8648_m1_8_105.txt",
    s5_dir / "p_8648_m1_8rest.txt",
    s5_dir / "p_8648_m1_a7_to_0.txt",
]
f8_dict = load_split_factors(s5_files, L8, 105)
bad_cp8 = check_pairwise_coprime(f8_dict)
prod8 = 1
for v in f8_dict.values():
    prod8 *= v
lte210_8 = exact_lte_210_part(L8)
reassembled8 = strip_210(G4) * prod8 * lte210_8
exact_match8 = (reassembled8 == G8)
print(f"  80-factor split: count={len(f8_dict)} | pairwise_coprime_bad={len(bad_cp8)} | lte210={lte210_8} | reassembled==G8: {exact_match8}")
need(len(f8_dict) == 80 and len(bad_cp8) == 0 and exact_match8, "W43-S5 reassembly failed!")

print("\n==========================================================================")
print("W43-C2 AUDIT 2: W43-S6 (L = 5,881,075,200)")
print("==========================================================================")
L58 = 5_881_075_200
L29 = 2_940_537_600
s6_dir = Path("/working_dir/c_2e4e004295f7472d")
G58 = load_hex_gcd(s6_dir / "g_5881m.txt", L58)
G29 = load_hex_gcd(s6_dir / "g_2940m.txt", L29)
print(f"L58 = {L58:,} | d(L58) = {sp.divisor_count(L58)} | bits(G58) = {G58.bit_length()} | bits(G29) = {G29.bit_length()}")
need(math.gcd(G58, 6) == 1, "gcd(G58, 6) != 1")
need(pow(2, L58, G58) == 1, "2^L58 != 1 mod G58")
need(pow(3, L58, G58) == 1, "3^L58 != 1 mod G58")
need(G58 % G29 == 0, "G29 does not divide G58")
n_pr58, mm58 = check_lte_range(G58, L58, 50000)
print(f"  Basic checks OK | LTE 5<=p<=50,000: {n_pr58} primes, {len(mm58)} mismatches")
need(len(mm58) == 0, f"LTE mismatches on G58: {mm58[:5]}")

s6_files = [
    s6_dir / "f1_5881_a8.txt",
    s6_dir / "f1_5881_a7.txt",
    s6_dir / "f1_5881_a60.txt",
    s6_dir / "f23_5881_105.txt",
    s6_dir / "f23_5881_rest.txt",
]
f58_dict = load_split_factors(s6_files, L58, 105)
bad_cp58 = check_pairwise_coprime(f58_dict)
prod58 = 1
for v in f58_dict.values():
    prod58 *= v
lte210_58 = exact_lte_210_part(L58)
reassembled58 = strip_210(G29) * prod58 * lte210_58
exact_match58 = (reassembled58 == G58)
print(f"  80-factor split: count={len(f58_dict)} | pairwise_coprime_bad={len(bad_cp58)} | lte210={lte210_58} | reassembled==G58: {exact_match58}")
need(len(f58_dict) == 80 and len(bad_cp58) == 0 and exact_match58, "W43-S6 reassembly failed!")

print("\n==========================================================================")
print("W43-C2 CERTIFICATION RE-VERIFICATION (via core_cmax_joint_v2, cut=5000)")
print("==========================================================================")
C8_41_73 = {5, 7, 11, 13, 19, 23, 31, 37, 41, 73}
C9_41_73_61 = {5, 7, 11, 13, 19, 23, 31, 37, 41, 61, 73}
L1470 = 1_470_268_800
G1470 = load_hex_gcd(s6_dir / "g_1470m.txt", L1470)

cert_jobs = [
    ("W43-S5 8.648B C8_41_73 cut=5000", L8, G8, C8_41_73, 5000, F(135540968347, 142702560000)),
    ("W43-S6 5.881B C8_41_73 cut=5000", L58, G58, C8_41_73, 5000, F(1379662884851, 1399695897600)),
    ("W43-S7 4.324B C8_41_73 cut=5000", L4, G4, C8_41_73, 5000, F(12702778871, 13378365000)),
    ("W43-S7 1.470B C9_41_73_61 cut=5000", L1470, G1470, C9_41_73_61, 5000, F(3462860633317, 3534946272000)),
]
for label, L, G, core, cut, expected in cert_jobs:
    res = run_cert(L, G, core, cut, label)
    got = res["tot_joint_full"]
    to_cnt = res.get("timed_out", 0)
    ok = (got == expected) and (to_cnt == 0)
    print(
        f"  {label}: got={got} ({float(got):.12f}) | exp={expected} | "
        f"match={ok} | timed_out={to_cnt} | cv_min={res['cv_min']} | cv_max={res['cv_max']} | t={res['total_s']}s"
    )

print("\nALL W43-C2 SCRIPT CHECKS FINISHED.")
