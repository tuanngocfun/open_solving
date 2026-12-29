#!/usr/bin/env python3
"""Wave 79 Track 6: Independent Live GMP Audit & Replay of ALL 85/85 Public S19 Gap Periods.

Scope:
- Strictly public W64 s19_in95_100.txt (191) minus public W62 s19_in95_100.txt (106)
  = 85 periods in [10668000, 10813680].
- Strictly NEVER accesses, reconstructs, or publishes any private W62 688-period queue.
- Compiles a self-contained C++17/GMP helper on the fly in a temp directory,
  computes exact full-power G = gcd(2^L - 1, 3^L - 1) for all 85 periods,
  sieves all odd primes 5 <= p <= 22,000,000, strips known prime support globally,
  and computes exact simultaneous-order charges using GMP mpq_class.
- Independently partitions residual H in Python using exact integer arithmetic
  and Fraction, certifies all residual bin products prime by exhaustive trial
  division and exact simultaneous order, and verifies all 85/85 periods < 1.
- Honors ERDOS_REPO_DIR (default /tmp/repo_w79), fail-closed, AST 0/0/0
  (0 float literals, 0 assert statements, 0 ast.Div operators).
"""

import ast
import hashlib
import json
import math
import os
import subprocess
import sys
import tempfile
import time
from fractions import Fraction
from pathlib import Path

W64_S19_SHA256 = "89a72e2e837fc82d1ff2f928858cea6fe4754475e568479a2c1a9bbb74b9f77d"
W62_S19_SHA256 = "668b1e51489f8ddb5521cf6abeb621d38b511b3afc4ed3e3f26a3d53cb4243b8"
PRIME_CUTOFF = 22_000_000
EXPECTED_W64_COUNT = 191
EXPECTED_W62_COUNT = 106
EXPECTED_GAP_COUNT = 85
EXPECTED_FIRST_L = 10_668_000
EXPECTED_LAST_L = 10_813_680
EXPECTED_TOTAL_DIVISOR_BINS = 16_548
EXPECTED_KNOWN_PRIME_OCCURRENCES = 6_045
EXPECTED_RESIDUAL_BINS = 36
EXPECTED_WORST_L = 10_713_780
EXPECTED_WORST_QTOT = Fraction(194_447, 194_796)
EXPECTED_WORST_MARGIN = Fraction(349, 194_796)

CPP_SOURCE = r"""
#include <gmpxx.h>
#include <algorithm>
#include <atomic>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

using U = unsigned long;
constexpr U CUTOFF = 22000000;

static std::vector<U> build_primes() {
  std::vector<bool> sieve(CUTOFF + 1, true);
  sieve[0] = false;
  sieve[1] = false;
  for (U d = 2; d * d <= CUTOFF; ++d) {
    if (sieve[d]) {
      for (U k = d * d; k <= CUTOFF; k += d) sieve[k] = false;
    }
  }
  std::vector<U> ps;
  for (U d = 5; d <= CUTOFF; d += 2) {
    if (sieve[d]) ps.push_back(d);
  }
  return ps;
}

static std::vector<U> prime_factors(U n) {
  std::vector<U> pf;
  for (U d = 2; d <= n / d; ++d) {
    if (n % d == 0) {
      pf.push_back(d);
      while (n % d == 0) n /= d;
    }
  }
  if (n > 1) pf.push_back(n);
  return pf;
}

static U powm(U a, U n, U p) {
  U r = 1;
  a %= p;
  while (n > 0) {
    if (n & 1UL) r = (static_cast<unsigned __int128>(r) * a) % p;
    a = (static_cast<unsigned __int128>(a) * a) % p;
    n >>= 1;
  }
  return r;
}

static U joint_order(U p, U L) {
  U e = std::gcd(p - 1, L);
  if (powm(2, e, p) != 1 || powm(3, e, p) != 1) {
    throw std::runtime_error("joint order does not divide gcd(p-1, L)");
  }
  for (U d : prime_factors(e)) {
    while (e % d == 0 && powm(2, e / d, p) == 1 && powm(3, e / d, p) == 1) {
      e /= d;
    }
  }
  if (L % e != 0) throw std::runtime_error("joint order does not divide L");
  return e;
}

static mpz_class full_gcd(U L) {
  mpz_class a, b, g;
  mpz_ui_pow_ui(a.get_mpz_t(), 2, L);
  mpz_ui_pow_ui(b.get_mpz_t(), 3, L);
  --a;
  --b;
  mpz_gcd(g.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());
  return g;
}

static U count_divisors(U L) {
  U cnt = 0;
  for (U d = 1; d <= L / d; ++d) {
    if (L % d == 0) cnt += (d * d == L) ? 1 : 2;
  }
  return cnt;
}

int main(int argc, char** argv) {
  if (argc < 2) return 2;
  std::vector<U> Ls;
  Ls.reserve(static_cast<size_t>(argc - 1));
  for (int i = 1; i < argc; ++i) Ls.push_back(std::stoul(argv[i]));

  const auto ps = build_primes();
  std::vector<std::string> out(Ls.size());
  std::atomic<size_t> next_idx{0};
  std::atomic<bool> failed{false};
  std::string err_msg;

  unsigned nthreads = std::thread::hardware_concurrency();
  if (nthreads == 0) nthreads = 1;
  if (nthreads > Ls.size()) nthreads = static_cast<unsigned>(Ls.size());

  auto worker = [&]() {
    try {
      while (!failed.load()) {
        size_t i = next_idx.fetch_add(1);
        if (i >= Ls.size()) break;
        U L = Ls[i];
        mpz_class G = full_gcd(L);
        mpz_class H = G;
        U count = 0;
        mpq_class qS(0);
        for (U p : ps) {
          if (H == 1) break;
          if (!mpz_divisible_ui_p(H.get_mpz_t(), p)) continue;
          U e = joint_order(p, L);
          qS += mpq_class(1, e);
          ++count;
          do {
            H /= p;
          } while (mpz_divisible_ui_p(H.get_mpz_t(), p));
        }
        qS.canonicalize();
        U bins = count_divisors(L);
        std::ostringstream oss;
        oss << L << "\t"
            << mpz_sizeinbase(G.get_mpz_t(), 2) << "\t"
            << bins << "\t"
            << count << "\t"
            << H.get_str() << "\t"
            << qS.get_str();
        out[i] = oss.str();
      }
    } catch (const std::exception& ex) {
      if (!failed.exchange(true)) err_msg = ex.what();
    }
  };

  std::vector<std::thread> pool;
  pool.reserve(nthreads);
  for (unsigned t = 0; t < nthreads; ++t) pool.emplace_back(worker);
  for (auto& th : pool) th.join();

  if (failed.load()) {
    std::cerr << err_msg << "\n";
    return 1;
  }
  for (const auto& line : out) std::cout << line << "\n";
  return 0;
}
"""


def need(ok, msg):
    if not ok:
        raise RuntimeError(msg)


def check_self_ast_0_0_0():
    src = Path(__file__).read_text(encoding="utf-8")
    tree = ast.parse(src, filename=__file__)
    floats = 0
    asserts = 0
    divs = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            floats += 1
        elif isinstance(node, ast.Assert):
            asserts += 1
        elif isinstance(node, ast.Div):
            divs += 1
    return floats == 0 and asserts == 0 and divs == 0, floats, asserts, divs


def divisors(n):
    small = [d for d in range(1, math.isqrt(n) + 1) if n % d == 0]
    return sorted(set(small + [n // d for d in small]))


def prime_factors_py(n):
    out = []
    r = n
    d = 2
    while d * d <= r:
        if r % d == 0:
            out.append(d)
            while r % d == 0:
                r //= d
        d = 3 if d == 2 else d + 2
    if r > 1:
        out.append(r)
    return out


def parse_fraction(s):
    if "/" in s:
        parts = s.split("/", 1)
        return Fraction(int(parts[0]), int(parts[1]))
    return Fraction(int(s), 1)


def audit_residual_and_order(L, H, prime_cutoff):
    remaining = H
    residual_bins = []
    for e in divisors(L):
        if remaining == 1:
            break
        common = math.gcd(remaining, pow(2, e, remaining) - 1, pow(3, e, remaining) - 1)
        if common == 1:
            continue
        bin_prod = 1
        while True:
            g = math.gcd(remaining, common)
            if g == 1:
                break
            remaining //= g
            bin_prod *= g
        step = math.lcm(e, 2)
        p_min = step * ((prime_cutoff - 1) // step + 1) + 1
        cap = 0
        prod = 1
        while prod * p_min <= bin_prod:
            prod *= p_min
            p_min += step
            cap += 1
        need(cap > 0, f"L={L} e={e}: zero cap for residual {bin_prod}")

        # Exhaustive trial division prime certification when small enough
        is_prime = (
            bin_prod < 10_000_000_000
            and bin_prod > 1
            and not any(bin_prod % d == 0 for d in range(2, math.isqrt(bin_prod) + 1))
        )
        if is_prime:
            need(
                pow(2, e, bin_prod) == 1 and pow(3, e, bin_prod) == 1,
                f"L={L} e={e} p={bin_prod}: failed order check",
            )
            for pf in prime_factors_py(e):
                sub_e = e // pf
                need(
                    not (pow(2, sub_e, bin_prod) == 1 and pow(3, sub_e, bin_prod) == 1),
                    f"L={L} e={e} p={bin_prod}: order divides {sub_e}",
                )
            need(
                cap == 1 and bin_prod > prime_cutoff and L % e == 0,
                f"L={L} e={e} p={bin_prod}: residual bound mismatch",
            )
        residual_bins.append(
            {
                "L": L,
                "e": e,
                "prime_power_product": str(bin_prod),
                "cap": cap,
                "trial_prime_verified": is_prime,
            }
        )
    need(remaining == 1, f"L={L}: residual not fully partitioned")
    prod_check = 1
    for rb in residual_bins:
        prod_check *= int(rb["prime_power_product"])
    need(prod_check == H, f"L={L}: residual product mismatch")
    q_r = sum((Fraction(rb["cap"], rb["e"]) for rb in residual_bins), Fraction(0, 1))
    return residual_bins, q_r


def main():
    t0 = time.monotonic_ns()
    ast_ok, ast_floats, ast_asserts, ast_divs = check_self_ast_0_0_0()
    need(ast_ok, f"AST check failed: {ast_floats}, {ast_asserts}, {ast_divs}")

    repo_dir = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w79"))
    need(repo_dir.is_dir(), f"ERDOS_REPO_DIR missing: {repo_dir}")

    base = repo_dir.joinpath(
        "erdos-203",
        "astra63-frontier",
        "waves48-63-audit-notes",
        "wave67",
        "provenance-w64",
        "selected",
    )
    w64_path = base.joinpath("wave_64", "w64_s3", "replay_inputs", "s19_in95_100.txt")
    w62_path = base.joinpath("wave_62", "w62_s5_dir2_s19", "s19_in95_100.txt")
    need(w64_path.is_file(), f"missing public W64 file: {w64_path}")
    need(w62_path.is_file(), f"missing public W62 file: {w62_path}")

    w64_raw = w64_path.read_bytes()
    w62_raw = w62_path.read_bytes()
    w64_sha = hashlib.sha256(w64_raw).hexdigest()
    w62_sha = hashlib.sha256(w62_raw).hexdigest()
    need(w64_sha == W64_S19_SHA256, f"W64 SHA mismatch: {w64_sha}")
    need(w62_sha == W62_S19_SHA256, f"W62 SHA mismatch: {w62_sha}")

    w64_list = [int(tok) for tok in w64_raw.decode("utf-8").split()]
    w62_list = [int(tok) for tok in w62_raw.decode("utf-8").split()]
    need(len(w64_list) == EXPECTED_W64_COUNT, f"W64 raw count {len(w64_list)}")
    need(len(set(w64_list)) == EXPECTED_W64_COUNT, "W64 duplicate tokens")
    need(len(w62_list) == EXPECTED_W62_COUNT, f"W62 raw count {len(w62_list)}")
    need(len(set(w62_list)) == EXPECTED_W62_COUNT, "W62 duplicate tokens")

    w64_set = set(w64_list)
    w62_set = set(w62_list)
    need(w62_set <= w64_set, "W62 is not a subset of W64")
    gap_keys = sorted(w64_set - w62_set)
    need(len(gap_keys) == EXPECTED_GAP_COUNT, f"gap count {len(gap_keys)}")
    need(gap_keys[0] == EXPECTED_FIRST_L, f"gap start {gap_keys[0]}")
    need(gap_keys[-1] == EXPECTED_LAST_L, f"gap end {gap_keys[-1]}")

    with tempfile.TemporaryDirectory(prefix="w79_t06_") as td:
        cpp_file = Path(td).joinpath("s19_all85_gmp.cpp")
        bin_file = Path(td).joinpath("s19_all85_gmp")
        cpp_file.write_text(CPP_SOURCE, encoding="utf-8")
        subprocess.run(
            [
                "g++",
                "-std=c++17",
                "-O3",
                "-march=native",
                "-pthread",
                str(cpp_file),
                "-lgmpxx",
                "-lgmp",
                "-o",
                str(bin_file),
            ],
            check=True,
        )
        proc = subprocess.run(
            [str(bin_file)] + [str(L) for L in gap_keys],
            check=True,
            capture_output=True,
            text=True,
        )

    lines = [ln for ln in proc.stdout.splitlines() if ln.strip()]
    need(len(lines) == EXPECTED_GAP_COUNT, f"GMP output line count {len(lines)}")

    total_divisor_bins = 0
    total_known_primes = 0
    total_residual_bins = 0
    total_residual_cap = 0
    total_residual_prime_certified = 0
    worst_L = -1
    worst_qtot = Fraction(-1, 1)
    seen_keys = []
    boundary_rec = None

    for ln in lines:
        L_s, bits_s, bins_s, count_s, H_s, qS_s = ln.split("\t")
        L = int(L_s)
        g_bits = int(bits_s)
        bins = int(bins_s)
        count = int(count_s)
        H = int(H_s)
        q_s = parse_fraction(qS_s)
        seen_keys.append(L)
        need(bins == len(divisors(L)), f"L={L}: divisor bin mismatch")

        r_bins, q_r = audit_residual_and_order(L, H, PRIME_CUTOFF)
        q_tot = q_s + q_r
        margin = Fraction(1, 1) - q_tot
        need(q_tot < Fraction(1, 1), f"L={L}: qTot {q_tot} not < 1")
        need(margin > Fraction(0, 1), f"L={L}: margin {margin} not > 0")

        total_divisor_bins += bins
        total_known_primes += count
        total_residual_bins += len(r_bins)
        total_residual_cap += sum(rb["cap"] for rb in r_bins)
        total_residual_prime_certified += sum(
            1 for rb in r_bins if rb["trial_prime_verified"]
        )
        if q_tot > worst_qtot:
            worst_qtot = q_tot
            worst_L = L
        if L == EXPECTED_FIRST_L:
            boundary_rec = {
                "L": L,
                "G_bits": g_bits,
                "divisor_bins": bins,
                "known_primes": count,
                "qS": str(q_s),
                "qR": str(q_r),
                "qTot": str(q_tot),
                "margin": str(margin),
            }

    need(seen_keys == gap_keys, "output keys do not match pinned public gap keys")
    need(total_divisor_bins == EXPECTED_TOTAL_DIVISOR_BINS, f"bins {total_divisor_bins}")
    need(
        total_known_primes == EXPECTED_KNOWN_PRIME_OCCURRENCES,
        f"known primes {total_known_primes}",
    )
    need(total_residual_bins == EXPECTED_RESIDUAL_BINS, f"res bins {total_residual_bins}")
    need(total_residual_cap == EXPECTED_RESIDUAL_BINS, f"res cap {total_residual_cap}")
    need(
        total_residual_prime_certified == EXPECTED_RESIDUAL_BINS,
        f"res primes certified {total_residual_prime_certified}",
    )
    worst_margin = Fraction(1, 1) - worst_qtot
    need(worst_L == EXPECTED_WORST_L, f"worst L {worst_L}")
    need(worst_qtot == EXPECTED_WORST_QTOT, f"worst qTot {worst_qtot}")
    need(worst_margin == EXPECTED_WORST_MARGIN, f"worst margin {worst_margin}")

    elapsed_ms = (time.monotonic_ns() - t0) // 1_000_000
    out = {
        "track": "T06",
        "status": "PASS",
        "skipped": [],
        "errors": [],
        "periods_closed": len(seen_keys),
        "private_w62_688_accessed": False,
        "issue_3": "OPEN",
        "worst_period": worst_L,
        "worst_qtot": str(worst_qtot),
        "worst_margin": str(worst_margin),
        "total_divisor_bins": total_divisor_bins,
        "known_prime_occurrences": total_known_primes,
        "residual_bins": total_residual_bins,
        "residual_cap": total_residual_cap,
        "residual_prime_products_certified": total_residual_prime_certified,
        "boundary_10668000": boundary_rec,
        "public_gap_range": [gap_keys[0], gap_keys[-1]],
        "repo_dir": str(repo_dir),
        "prime_cutoff": PRIME_CUTOFF,
        "elapsed_ms": elapsed_ms,
        "checks": {
            "ast_0_0_0": True,
            "public_w64_pin_verified": True,
            "public_w62_pin_verified": True,
            "all_85_public_s19_strictly_lt_1": True,
            "worst_194447_194796_matched": True,
            "divisor_bins_16548_matched": True,
            "known_prime_occurrences_6045_matched": True,
            "residual_36_prime_products_certified": True,
            "no_private_queue_accessed": True,
            "issue_3_remains_open": True,
        },
    }
    sys.stdout.write(json.dumps(out, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
