#!/usr/bin/env python3
"""
Wave 45 Phase-1 Specialist W45-S7:
Full exact LTE <= 50k audit + core_cmax_joint_v3 certification of
L = 8,648,640,000 = 4 * 2,162,160,000 (d(L) = 1,600) from verified g_8648m.txt / g_2162m.txt.
Uses exact integers and fractions.Fraction only; safe under python3 -B -O; zero bare asserts.
"""
import json
import math
import sys
import time
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, "/working_dir/c_39460fd2459116fe")
import w41_s4_joint as w41

import subprocess
w41.CPP_BIN = "/working_dir/c_b76d92dfc7923259/core_cmax_joint_v3"
TIMEOUT_COUNT = 0


def _resolve_v3(self, queries):
    global TIMEOUT_COUNT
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
    proc = subprocess.run([w41.CPP_BIN], input=payload, capture_output=True, check=True)
    dt = time.monotonic() - t0
    out_lines = proc.stdout.decode().strip().splitlines()
    need(len(out_lines) == len(missing), f"C++ output count mismatch: {len(out_lines)} vs {len(missing)}")
    for key, line in zip(missing, out_lines):
        parts = line.split()
        if len(parts) == 4:
            num_s, den_s, _, to_s = parts
            if int(to_s) != 0:
                TIMEOUT_COUNT += 1
        elif len(parts) == 3:
            num_s, den_s, _ = parts
        else:
            raise RuntimeError(f"Unexpected C++ line: {line!r}")
        self.cache[key] = F(int(num_s), int(den_s))
    return dt


w41.CppCoreOracle.resolve = _resolve_v3

L0 = 2162160000
L = 8648640000
G2162_PATH = Path("/working_dir/c_60c2779fa0afe659/g_2162m.txt")
G8648_PATH = Path("/working_dir/c_60c2779fa0afe659/g_8648m.txt")

CORES = {
    "C8_41_73": {5, 7, 11, 13, 19, 23, 31, 37, 41, 73},
    "C9_41_73_61": {5, 7, 11, 13, 19, 23, 31, 37, 41, 61, 73},
}


def need(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def primes_up_to(n):
    sieve = bytearray(b"\x01") * (n + 1)
    sieve[0:2] = b"\x00\x00"
    for p in range(2, int(n ** 0.5) + 1):
        if sieve[p]:
            sieve[p * p:n + 1:p] = b"\x00" * ((n - p * p) // p + 1)
    return [p for p in range(2, n + 1) if sieve[p]]


def factor_int(n):
    res = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            res[d] = res.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        res[n] = res.get(n, 0) + 1
    return res


def mult_order(a, p, phi_facs):
    if a % p == 0:
        return None
    o = p - 1
    for q in phi_facs:
        while o % q == 0 and pow(a, o // q, p) == 1:
            o //= q
    return o


def v_p_pow_minus_1(a, L_val, p, o):
    if L_val % o != 0:
        return 0
    # LTE for odd p: v_p(a^L - 1) = v_p(a^o - 1) + v_p(L)
    if p == 2:
        if a % 2 == 0:
            return 0
        if L_val % 2 == 0:
            v1 = 0
            x = a * a - 1
            while x % 2 == 0:
                v1 += 1
                x //= 2
            vL = 0
            t = L_val
            while t % 2 == 0:
                vL += 1
                t //= 2
            return v1 + vL - 1
        x = a - 1
        v = 0
        while x % 2 == 0:
            v += 1
            x //= 2
        return v
    # Find v_p(a^o - 1) mod p^k by growing modulus
    mod = p * p
    v = 1
    while pow(a, o, mod) == 1:
        v += 1
        mod *= p
    t = L_val
    vL = 0
    while t % p == 0:
        vL += 1
        t //= p
    return v + vL


def main():
    G0 = w41.load_gcd(G2162_PATH, L0)
    G = w41.load_gcd(G8648_PATH, L)
    need(math.gcd(G, 6) == 1, "gcd(G,6) != 1")
    need(pow(2, L, G) == 1 and pow(3, L, G) == 1, "2^L or 3^L != 1 mod G")
    need(G % G0 == 0, "G_2.162B does not divide G_8.648B")

    # LTE <= 50k audit
    t0 = time.monotonic()
    ps = primes_up_to(50000)
    mismatches = 0
    n_div = 0
    checked = 0
    for p in ps:
        if p in (2, 3):
            continue
        checked += 1
        phi_facs = factor_int(p - 1)
        o2 = mult_order(2, p, phi_facs)
        o3 = mult_order(3, p, phi_facs)
        v2 = v_p_pow_minus_1(2, L, p, o2)
        v3 = v_p_pow_minus_1(3, L, p, o3)
        exp_lte = min(v2, v3)
        # Actual valuation in G
        exp_g = 0
        t = G
        while t % p == 0:
            exp_g += 1
            t //= p
        if exp_lte != exp_g:
            mismatches += 1
            print(f"MISMATCH p={p}: lte={exp_lte}, g={exp_g}", flush=True)
        if exp_lte > 0:
            n_div += 1
    dt_lte = time.monotonic() - t0
    print(
        f"LTE <= 50k audit for L={L:,}: checked={checked}, dividing={n_div}, "
        f"mismatches={mismatches}, time={dt_lte:.2f}s",
        flush=True,
    )

    out = {
        "L": L,
        "L0_base": L0,
        "G_bits": G.bit_length(),
        "G0_bits": G0.bit_length(),
        "gcd_G_6": math.gcd(G, 6),
        "pow2_eq_1": pow(2, L, G) == 1,
        "pow3_eq_1": pow(3, L, G) == 1,
        "G0_divides_G": (G % G0 == 0),
        "engine": w41.CPP_BIN,
        "lte_50k": {
            "checked": checked,
            "dividing": n_div,
            "mismatches": mismatches,
            "time_s": round(dt_lte, 2),
        },
        "certifications": {},
    }

    for cut in (1000, 5000):
        t_ex = time.monotonic()
        rows, prim = w41.extract_factorfree_state(L, G, cut)
        dt_ex = time.monotonic() - t_ex
        print(f"\n=== L={L:,} | cut={cut} | known={len(rows)} | extract={dt_ex:.2f}s ===", flush=True)
        for cname, cset in CORES.items():
            global TIMEOUT_COUNT
            TIMEOUT_COUNT = 0
            res = w41.run_joint_core(L, G, rows, prim, cset, cut, label=cname)
            to_cnt = TIMEOUT_COUNT
            tot = res["tot_joint_full"]
            margin = F(1) - tot
            rec = {
                "M_parts": res["M_parts"],
                "timed_out": to_cnt,
                "cv_min": str(res["cv_min"]),
                "cv_max": str(res["cv_max"]),
                "n_single_q": res["n_single_q"],
                "n_pair_q": res["n_pair_q"],
                "cpp_s": res["cpp_s"],
                "buckets_s": res["buckets_s"],
                "total_s": res["total_s"],
                "tot_joint_full": str(tot),
                "tot_joint_float": float(tot),
                "margin": str(margin),
                "margin_float": float(margin),
                "excluded": bool(tot < F(1) and to_cnt == 0),
            }
            out["certifications"][f"{cname}_cut{cut}"] = rec
            print(
                f"  [{cname} M={res['M_parts']}] timed_out={to_cnt} | "
                f"total={float(tot):.9f} | margin={float(margin):.9f} | "
                f"EXCLUDED={rec['excluded']} | cpp={res['cpp_s']}s total={res['total_s']}s",
                flush=True,
            )

    Path("/working_dir/c_3a06cc978971b511/cert_8648m_v3.json").write_text(json.dumps(out, indent=2))
    print("\nSaved cert_8648m_v3.json", flush=True)


if __name__ == "__main__":
    main()
