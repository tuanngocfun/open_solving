#!/usr/bin/env python3
"""
Wave 70 Track B1: Consolidated Strict D1 Verifier (Exact 1/e_p Weighting + Exact Stripped-GCD).

Unifies Wave 67's exact joint-order 1/e_p weighting with Wave 69's exact stripped-GCD
and n_stripped equality at P_cutoff = 5,000,000, and restores the genuine archived
7-column legacy D1 schema (ending in decimal G_L_free, NOT G_hex).

AST 0/0/0 compliant: zero float literals, zero assert statements, zero true-division operators.
"""

import argparse
import csv
import hashlib
import math
import os
import subprocess
import tempfile
from fractions import Fraction
from pathlib import Path
from typing import Dict, List, Optional, Tuple

PIN_D1_CORRECTED_SHA = "af115f8341cbb0c9097883f286fecd8fe0db6913ade2c67e1659186a2f96f22e"
PIN_D1_RAW_LEGACY_SHA = "2bf30c797151dde559f3b5e443c15c01ed1d5fe3e249b9f18ed0ba33b9830111"
PIN_CHUNK_250_SHA = "52d6329063129985f45be42b182a0f49281ec727be385189f0fda51e5aac0e2c"
D1_P_CUTOFF = 5_000_000

D1_14_HEADER = [
    "L", "known_sum_ceil", "saving", "ksum_exact", "status",
    "n_stripped", "gfree_bits", "G_L_free", "gt1_factors",
    "gt1_prime_count", "free_sum_frac", "full_bound_frac",
    "margin_frac", "closed_verdict",
]
D1_7_LEGACY_HEADER = [
    "L", "known_sum_ceil", "saving", "status", "n_stripped", "gfree_bits", "G_L_free",
]

CPP_D1_STRIPPER = r"""
#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;
using u64 = uint64_t;
using u128 = __uint128_t;

static inline u64 powmod(u64 a, u64 e, u64 m) {
    u64 r = 1 % m;
    a %= m;
    while (e) {
        if (e & 1) r = (u64)((u128)r * a % m);
        a = (u64)((u128)a * a % m);
        e >>= 1;
    }
    return r;
}

int main(int argc, char** argv) {
    if (argc < 3) return 2;
    int PMAX = stoi(argv[1]);
    vector<int> L_list;
    for (int i = 2; i < argc; ++i) L_list.push_back(stoi(argv[i]));

    vector<bool> is_comp(PMAX + 1, false);
    vector<int> primes;
    primes.reserve(350000);
    for (int i = 2; i <= PMAX; ++i) {
        if (!is_comp[i]) {
            primes.push_back(i);
            if (1LL * i * i <= PMAX) {
                for (long long j = 1LL * i * i; j <= PMAX; j += i) is_comp[j] = true;
            }
        }
    }

    for (int L : L_list) {
        mpz_class a = 1;
        a <<= L;
        a -= 1;
        mpz_class b;
        mpz_ui_pow_ui(b.get_mpz_t(), 3, L);
        b -= 1;
        mpz_class g;
        mpz_gcd(g.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());

        int n_stripped = 0;
        for (int p : primes) {
            if (p <= 3) continue;
            if (powmod(2, L, p) == 1 && powmod(3, L, p) == 1) {
                if (mpz_divisible_ui_p(g.get_mpz_t(), p)) {
                    n_stripped++;
                    while (mpz_divisible_ui_p(g.get_mpz_t(), p)) {
                        mpz_divexact_ui(g.get_mpz_t(), g.get_mpz_t(), p);
                    }
                }
            }
        }
        size_t bits = mpz_sizeinbase(g.get_mpz_t(), 2);
        cout << L << "\t" << n_stripped << "\t" << bits << "\t" << g.get_str(10) << "\n";
    }
    return 0;
}
"""


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_frac(s: str) -> Fraction:
    s = s.strip()
    require(bool(s) and " " not in s, f"Malformed fraction: {s!r}")
    if "/" in s:
        parts = s.split("/")
        require(len(parts) == 2, f"Malformed fraction: {s!r}")
        num, den = int(parts[0]), int(parts[1])
        require(den > 0, f"Non-positive denominator: {s!r}")
        return Fraction(num, den)
    return Fraction(int(s), 1)


def is_prime_mr64(n: int) -> bool:
    if n < 2:
        return False
    require(n < (1 << 64), f"MR64 domain violation: {n}")
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        am = a % n
        if am == 0:
            continue
        x = pow(am, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def pollard_rho(n: int) -> int:
    if n % 2 == 0:
        return 2
    for c in range(1, 100):
        x = 2
        y = 2
        d = 1
        while d == 1:
            x = (x * x + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            d = math.gcd(abs(x - y), n)
        if d != n:
            return d
    raise ValueError(f"Pollard rho failed for {n}")


def prime_factors(n: int) -> List[int]:
    """Return sorted distinct prime factors of positive integer n < 2^64."""
    facs = set()
    stack = [n]
    while stack:
        m = stack.pop()
        if m <= 1:
            continue
        if is_prime_mr64(m):
            facs.add(m)
            continue
        d = pollard_rho(m)
        stack.append(d)
        stack.append(m // d)
    return sorted(facs)


def exact_joint_order(p: int) -> int:
    """Compute exact e_p = lcm(ord_p(2), ord_p(3)) for prime p > 3."""
    require(p > 3 and is_prime_mr64(p), f"Invalid prime for joint order: {p}")
    pfs = prime_factors(p - 1)
    o2 = p - 1
    o3 = p - 1
    for q in pfs:
        while o2 % q == 0 and pow(2, o2 // q, p) == 1:
            o2 //= q
        while o3 % q == 0 and pow(3, o3 // q, p) == 1:
            o3 //= q
    return (o2 // math.gcd(o2, o3)) * o3


def compile_d1_stripper(tmpd: str) -> str:
    src = os.path.join(tmpd, "d1_stripper.cpp")
    exe = os.path.join(tmpd, "d1_stripper")
    with open(src, "w", encoding="utf-8") as f:
        f.write(CPP_D1_STRIPPER)
    subprocess.run(["g++", "-O3", "-std=c++17", src, "-o", exe, "-lgmpxx", "-lgmp"], check=True)
    return exe


def run_exact_d1_strip(exe: str, l_values: List[int], p_cutoff: int = D1_P_CUTOFF) -> Dict[int, Tuple[int, int, int]]:
    if not l_values:
        return {}
    cmd = [exe, str(p_cutoff)] + [str(x) for x in l_values]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    out = {}
    for line in res.stdout.strip().splitlines():
        parts = line.split("\t")
        require(len(parts) == 4, f"Unexpected stripper output: {line!r}")
        out[int(parts[0])] = (int(parts[1]), int(parts[2]), int(parts[3]))
    return out


def verify_d1_strict(
    tsv_path: Path,
    chunk_in_path: Optional[Path] = None,
    p_cutoff: int = D1_P_CUTOFF,
    sample_l: Optional[List[int]] = None,
    exe_path: Optional[str] = None,
) -> dict:
    """Strict D1 verifier enforcing exact 1/e_p weighting AND exact stripped-GCD equality."""
    with tsv_path.open("r", encoding="utf-8") as f:
        rows = list(csv.reader(f, delimiter="\t"))
    require(bool(rows), "Empty D1 TSV")
    header = rows[0]
    if header == D1_14_HEADER:
        schema = "d1_14"
    elif header == D1_7_LEGACY_HEADER:
        schema = "d1_7_legacy_decimal"
    else:
        raise ValueError(f"Invalid D1 header schema: {header}")

    data_rows = rows[1:]
    require(bool(data_rows), "D1 TSV has zero data rows")

    pinned_input: Dict[int, Tuple[int, int]] = {}
    if chunk_in_path is not None:
        require(sha256_file(chunk_in_path) == PIN_CHUNK_250_SHA, "Pinned chunk_2m_w66_250_in.tsv SHA mismatch")
        with chunk_in_path.open("r", encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                pinned_input[int(r["L"])] = (int(r["known_sum_ceil"]), int(r["saving"]))

    parsed = []
    seen_l = set()
    worst_charge = Fraction(0)
    worst_l = 0
    for idx, r in enumerate(data_rows, start=2):
        require(len(r) == len(header), f"Row {idx} column count mismatch")
        rec = dict(zip(header, r))
        l_val = int(rec["L"])
        require(l_val > 0 and l_val not in seen_l, f"Invalid/duplicate L={l_val}")
        seen_l.add(l_val)

        kceil = int(rec["known_sum_ceil"])
        saving = int(rec["saving"])
        require(0 <= saving <= kceil, f"Invalid known_sum_ceil/saving at L={l_val}")
        if pinned_input:
            require(l_val in pinned_input and (kceil, saving) == pinned_input[l_val],
                    f"L={l_val} mismatch vs pinned chunk")

        status = rec["status"]
        n_stripped = int(rec["n_stripped"])
        gfree_bits = int(rec["gfree_bits"])
        require(n_stripped >= 0 and gfree_bits >= 1, f"Invalid n_stripped/gfree_bits at L={l_val}")

        # Both d1_14 and genuine archived d1_7 store decimal G_L_free!
        g_raw = rec["G_L_free"].strip()
        require(g_raw.isdigit(), f"Non-decimal G_L_free at L={l_val}: {g_raw!r}")
        g_int = int(g_raw)
        require(g_int >= 1 and g_int.bit_length() == gfree_bits, f"G_L_free bit_length mismatch at L={l_val}")
        require(status in ("FREE_EQ_1", "FREE_GT_1"), f"Unknown status {status!r} at L={l_val}")
        if status == "FREE_EQ_1":
            require(g_int == 1, f"FREE_EQ_1 with G_L_free={g_int} at L={l_val}")
        else:
            require(g_int > 1, f"FREE_GT_1 with G_L_free={g_int} at L={l_val}")

        if schema == "d1_14":
            ksum_exact = parse_frac(rec["ksum_exact"])
            require(ksum_exact == Fraction(kceil - saving, 10**12), f"ksum_exact mismatch at L={l_val}")
            free_sum = parse_frac(rec["free_sum_frac"])
            full_bound = parse_frac(rec["full_bound_frac"])
            margin = parse_frac(rec["margin_frac"])
            verdict = rec["closed_verdict"]
            gt1_str = rec["gt1_factors"].strip()
            gt1_cnt = int(rec["gt1_prime_count"])

            if g_int == 1:
                require(gt1_str == "1" and gt1_cnt == 0 and free_sum == 0 and verdict == "CLOSED_FREE_EQ_1",
                        f"Inconsistent FREE_EQ_1 row at L={l_val}")
            else:
                facs = [int(x) for x in gt1_str.split("*")]
                require(len(facs) == gt1_cnt and len(facs) == len(set(facs)),
                        f"gt1_factors count/uniqueness mismatch at L={l_val}")
                prod = 1
                expected_free_sum = Fraction(0)
                for p in facs:
                    require(p > p_cutoff, f"Factor {p} <= P_cutoff={p_cutoff} not stripped at L={l_val}")
                    require(is_prime_mr64(p), f"Non-prime factor {p} in gt1_factors at L={l_val}")
                    e_p = exact_joint_order(p)
                    require(l_val % e_p == 0, f"Joint order e_p={e_p} does not divide L={l_val} for p={p}")
                    prod *= p
                    expected_free_sum += Fraction(1, e_p)
                require(prod == g_int, f"gt1_factors product {prod} != G_L_free {g_int} at L={l_val}")
                require(
                    free_sum == expected_free_sum,
                    f"EXACT_1_OVER_EP_WEIGHT_MISMATCH at L={l_val}: claimed {free_sum}, exact sum(1/e_p)={expected_free_sum}",
                )
                require(verdict == "CLOSED_GT1_FACTORED", f"Bad verdict {verdict} at L={l_val}")

            require(full_bound == ksum_exact + free_sum, f"full_bound_frac mismatch at L={l_val}")
            require(margin == Fraction(1) - full_bound, f"margin_frac mismatch at L={l_val}")
            require(full_bound < 1 and margin > 0, f"Not closed (full_bound >= 1) at L={l_val}")
            if full_bound > worst_charge:
                worst_charge = full_bound
                worst_l = l_val

        parsed.append((l_val, n_stripped, gfree_bits, g_int))

    if pinned_input:
        require(seen_l == set(pinned_input.keys()),
                f"Period-set mismatch vs pinned 250-row chunk: {len(seen_l)} vs {len(pinned_input)}")

    target_l = [r[0] for r in parsed] if sample_l is None else [x for x in sample_l if x in seen_l]
    row_map = {r[0]: (r[1], r[2], r[3]) for r in parsed}
    if target_l:
        if exe_path is not None:
            exact_map = run_exact_d1_strip(exe_path, target_l, p_cutoff=p_cutoff)
        else:
            with tempfile.TemporaryDirectory() as tmpd:
                exe = compile_d1_stripper(tmpd)
                exact_map = run_exact_d1_strip(exe, target_l, p_cutoff=p_cutoff)
        for l_val in target_l:
            c_ns, c_bits, c_g = row_map[l_val]
            e_ns, e_bits, e_g = exact_map[l_val]
            require(c_g == e_g, f"EXACT_STRIPPED_GCD_MISMATCH at L={l_val}: claimed={c_g}, exact={e_g}")
            require(c_ns == e_ns, f"EXACT_N_STRIPPED_MISMATCH at L={l_val}: claimed={c_ns}, exact={e_ns}")
            require(c_bits == e_bits, f"EXACT_GFREE_BITS_MISMATCH at L={l_val}: claimed={c_bits}, exact={e_bits}")

    return {
        "schema": schema,
        "rows_verified": len(parsed),
        "exact_gmp_stripped_verified": len(target_l),
        "worst_charge": f"{worst_charge.numerator}/{worst_charge.denominator}" if schema == "d1_14" else "N/A",
        "worst_L": worst_l,
        "p_cutoff": p_cutoff,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--d1-corrected", required=True)
    ap.add_argument("--d1-chunk", required=True)
    ap.add_argument("--p-cutoff", type=int, default=D1_P_CUTOFF)
    args = ap.parse_args()

    res = verify_d1_strict(Path(args.d1_corrected), chunk_in_path=Path(args.d1_chunk), p_cutoff=args.p_cutoff)
    print(f"PASS: REPLAY_D1_STRICT_W70 {res}")


if __name__ == "__main__":
    main()
