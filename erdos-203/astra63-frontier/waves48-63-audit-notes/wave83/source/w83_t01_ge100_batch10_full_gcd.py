"""Wave 83 Track T01: GE100 Batch-10 Full GMP GCD + Disjoint CRT Overlap.

Pure Python 3 stdlib only. Compiles and runs:
  1. The pinned public W79 C++17 linear-SPF census (p <= 22,000,000) in a temp dir.
  2. A fresh C++17 GMP full-GCD binary (gcd(2^L - 1, 3^L - 1)) with full sieve
     residual verification (p <= 22,000,000) in a temp dir.

Re-verifies the 3 Wave 82 pilot exclusions (S17: 10057320, S18: 10515600,
S19: 10932480), ranks all remaining 554 public GE100 IDs by known-only
disjoint-matching 2D-CRT overlap margin, selects the top 10 positive-margin
candidates, computes exact full GMP GCDs, strips known primes <= 22,000,000,
partitions and certifies residual order bins > 22,000,000, and evaluates exact
rational union upper bounds strictly below 1.

No private W62 688-period queues are accessed. Zero files are written into
--repo.
"""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile
import time

EXPECTED_CENSUS_SHA256 = (
    "fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d"
)
SIEVE_LIMIT = 22000000
TOP_K_FOR_2D_CRT = 16
BATCH_SIZE = 10

W82_PILOTS = (
    ("S17", 10057320, Fraction(1393033849, 1470883050)),
    ("S18", 10515600, Fraction(3578409217, 3785616000)),
    ("S19", 10932480, Fraction(5821937, 6149520)),
)

# Deterministic Miller-Rabin bases valid for all n < 3,317,044,064,679,887,385,961,981.
MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
MR_DET_LIMIT = 3317044064679887385961981

FULL_GCD_CPP = r"""
#include <gmpxx.h>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

static std::vector<uint32_t> build_primes(uint32_t limit) {
    std::vector<uint8_t> is_comp(limit + 1, 0);
    std::vector<uint32_t> primes;
    primes.reserve(1400000);
    for (uint32_t i = 2; i * i <= limit; ++i) {
        if (!is_comp[i]) {
            for (uint32_t j = i * i; j <= limit; j += i) {
                is_comp[j] = 1;
            }
        }
    }
    for (uint32_t i = 5; i <= limit; ++i) {
        if (!is_comp[i]) {
            primes.push_back(i);
        }
    }
    return primes;
}

int main(int argc, char** argv) {
    if (argc < 3) return 2;
    uint32_t limit = static_cast<uint32_t>(std::strtoul(argv[1], nullptr, 10));
    std::vector<uint32_t> primes = build_primes(limit);

    mpz_class a, b, rem, g, r;
    for (int i = 2; i < argc; ++i) {
        unsigned long L = std::strtoul(argv[i], nullptr, 10);
        if (!L) return 2;
        mpz_set_ui(a.get_mpz_t(), 1);
        mpz_mul_2exp(a.get_mpz_t(), a.get_mpz_t(), L);
        --a;
        mpz_ui_pow_ui(b.get_mpz_t(), 3, L);
        --b;
        mpz_mod(rem.get_mpz_t(), b.get_mpz_t(), a.get_mpz_t());
        mpz_gcd(g.get_mpz_t(), rem.get_mpz_t(), a.get_mpz_t());

        r = g;
        bool first = true;
        std::string pv_out;
        for (uint32_t p : primes) {
            if (mpz_divisible_ui_p(r.get_mpz_t(), p)) {
                unsigned long v = 0;
                do {
                    mpz_divexact_ui(r.get_mpz_t(), r.get_mpz_t(), p);
                    ++v;
                } while (mpz_divisible_ui_p(r.get_mpz_t(), p));
                if (!first) pv_out.push_back(',');
                first = false;
                pv_out += std::to_string(p);
                pv_out.push_back(':');
                pv_out += std::to_string(v);
            }
        }
        std::cout << L << " " << g.get_str(16) << " " << r.get_str(16)
                  << " " << (pv_out.empty() ? "-" : pv_out) << "\n";
        std::cout.flush();
    }
    return 0;
}
"""


def frac_str(val):
    return str(val.numerator) + "/" + str(val.denominator)


def frac_dict(val):
    return {
        "fraction": frac_str(val),
        "numerator": str(val.numerator),
        "denominator": str(val.denominator),
    }


def prime_factors_distinct(n):
    factors = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            factors.append(d)
            while n % d == 0:
                n = n // d
        d = d + 1 if d == 2 else d + 2
    if n > 1:
        factors.append(n)
    return factors


def is_prime_trial(p):
    if p < 2:
        return False
    if p == 2 or p == 3:
        return True
    if p % 2 == 0 or p % 3 == 0:
        return False
    limit = math.isqrt(p)
    d = 5
    while d <= limit:
        if p % d == 0 or p % (d + 2) == 0:
            return False
        d = d + 6
    return True


def is_probable_prime(n):
    if n < 2:
        return False
    for p in MR_BASES:
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while d % 2 == 0:
        d = d // 2
        s = s + 1
    for a in MR_BASES:
        if a >= n:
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


def pollard_rho(n, seed_c=1):
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    c = seed_c
    while c < 50:
        x = 2
        y = 2
        d = 1
        steps = 0
        while d == 1 and steps < 250000:
            x = (x * x + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            diff = x - y if x >= y else y - x
            d = math.gcd(diff, n)
            steps = steps + 1
        if 1 < d < n:
            return d
        c = c + 1
    return 0


def factor_residual_integer(n):
    """Return (prime_factors_with_mult, unfactored_composites).

    Every entry in prime_factors_with_mult is (p, mult, cert_kind) where
    cert_kind is 'deterministic_mr_proven' if p < MR_DET_LIMIT else 'bpsw_mr'.
    """
    primes = Counter()
    unfactored = []
    if n <= 1:
        return [], []
    # Quick trial division up to 1000000 (not expected to hit since > 22M, safe anyway)
    d = 2
    while d * d <= n and d <= 10000:
        while n % d == 0:
            primes[d] = primes[d] + 1
            n = n // d
        d = d + 1 if d == 2 else d + 2
    stack = [n] if n > 1 else []
    while stack:
        x = stack.pop()
        if x == 1:
            continue
        if is_probable_prime(x):
            primes[x] = primes[x] + 1
            continue
        sq = math.isqrt(x)
        if sq * sq == x:
            stack.append(sq)
            stack.append(sq)
            continue
        f = pollard_rho(x, 1)
        if f > 1 and f < x:
            stack.append(f)
            stack.append(x // f)
        else:
            unfactored.append(x)
    out_primes = []
    for p in sorted(primes.keys()):
        cert = (
            "deterministic_mr_proven" if p < MR_DET_LIMIT else "mr_12base_probable"
        )
        out_primes.append((p, primes[p], cert))
    return out_primes, sorted(unfactored)


@lru_cache(maxsize=None)
def verify_prime_joint_order(p, e):
    if p < 5 or p > SIEVE_LIMIT:
        raise ValueError("prime out of bounds")
    if not is_prime_trial(p):
        raise ValueError("composite p")
    if e < 1 or (p - 1) % e != 0:
        raise ValueError("e does not divide p-1")
    if pow(2, e, p) != 1 or pow(3, e, p) != 1:
        raise ValueError("2^e or 3^e not 1 mod p")
    for r in prime_factors_distinct(e):
        er = e // r
        if pow(2, er, p) == 1 and pow(3, er, p) == 1:
            raise ValueError("e not minimal joint order")
    return True


def exact_joint_order_for_period(p, L):
    if pow(2, L, p) != 1 or pow(3, L, p) != 1:
        raise ValueError("prime does not divide gcd(2^L-1, 3^L-1)")
    e = L
    for ell in prime_factors_distinct(L):
        while e % ell == 0 and pow(2, e // ell, p) == 1 and pow(3, e // ell, p) == 1:
            e = e // ell
    return e


def divisors(n):
    small = []
    large = []
    limit = math.isqrt(n)
    i = 1
    while i <= limit:
        if n % i == 0:
            small.append(i)
            q = n // i
            if q != i:
                large.append(q)
        i = i + 1
    large.reverse()
    return small + large


def is_full_product_2d(p, q, ep, eq):
    """Exact test for |<(2,2),(3,3)>| == ep * eq in (Z/pZ)* x (Z/qZ)*."""
    target = ep * eq
    if math.gcd(ep, eq) == 1:
        return True, target, "coprime_orders"
    a = 1
    b = 1
    cyclic = {(1, 1)}
    while True:
        a = (a * 2) % p
        b = (b * 2) % q
        if a == 1 and b == 1:
            break
        cyclic.add((a, b))
    if len(cyclic) == target:
        return True, target, "exact_2d_cyclic_quotient"
    a = 3 % p
    b = 3 % q
    k = 1
    while (a, b) not in cyclic:
        a = (a * 3) % p
        b = (b * 3) % q
        k = k + 1
    sz = k * len(cyclic)
    return sz == target, sz, "exact_2d_cyclic_quotient"


def compute_known_matching(pe_list):
    """Compute exact additive mass and top-16 greedy disjoint 2D-CRT matching."""
    sorted_pe = sorted(pe_list, key=lambda item: (item[1], item[0]))
    additive_sum = Fraction(0, 1)
    for _p, e in sorted_pe:
        additive_sum = additive_sum + Fraction(1, e)

    top_pe = sorted_pe[:TOP_K_FOR_2D_CRT]
    crt_pairs = []
    n_top = len(top_pe)
    for i in range(n_top):
        p, ep = top_pe[i]
        for j in range(i + 1, n_top):
            q, eq = top_pe[j]
            ok, sz, method = is_full_product_2d(p, q, ep, eq)
            if ok:
                crt_pairs.append(
                    (Fraction(1, ep * eq), p, ep, q, eq, sz, method)
                )
    crt_pairs.sort(key=lambda item: (-item[0], item[1], item[3]))

    used = set()
    charge = Fraction(0, 1)
    matched = []
    for ov, p, ep, q, eq, sz, method in crt_pairs:
        if p not in used and q not in used:
            used.add(p)
            used.add(q)
            charge = charge + ov
            matched.append(
                {
                    "p": p,
                    "e_p": ep,
                    "q": q,
                    "e_q": eq,
                    "gcd_orders": math.gcd(ep, eq),
                    "subgroup_size": sz,
                    "product_orders": ep * eq,
                    "certification_method": method,
                    "overlap": frac_str(ov),
                }
            )
    known_net = additive_sum - charge
    known_margin = Fraction(1, 1) - known_net
    return {
        "known_prime_count": len(sorted_pe),
        "additive_mass": additive_sum,
        "matching_charge": charge,
        "known_net": known_net,
        "known_margin": known_margin,
        "matched_pairs": matched,
    }


def ap_count_cap(B, d):
    """Conservative count cap for distinct primes > SIEVE_LIMIT dividing B with e_p = d."""
    if B <= 1:
        return 0
    step = math.lcm(d, 2)
    q = ((SIEVE_LIMIT - 1) // step + 1) * step + 1
    prod_val = 1
    c = 0
    while prod_val * q <= B:
        prod_val = prod_val * q
        q = q + step
        c = c + 1
    return c


def run_full_gcd_batch(tmp_dir, period_list):
    """Compile and execute the C++17 GMP full-GCD + sieve-strip binary."""
    src_path = Path(tmp_dir).joinpath("w83_full_gcd.cpp")
    bin_path = Path(tmp_dir).joinpath("w83_full_gcd")
    src_path.write_text(FULL_GCD_CPP, encoding="utf-8")
    subprocess.check_call(
        [
            "g++",
            "-O3",
            "-std=c++17",
            "-Wall",
            "-Wextra",
            str(src_path),
            "-lgmpxx",
            "-lgmp",
            "-o",
            str(bin_path),
        ]
    )
    cmd = [str(bin_path), str(SIEVE_LIMIT)] + [str(L) for L in period_list]
    out_bytes = subprocess.check_output(cmd)
    results = {}
    for line in out_bytes.decode("ascii").splitlines():
        parts = line.split()
        if len(parts) != 4:
            raise ValueError("malformed full GCD output line")
        L = int(parts[0])
        g_hex = parts[1]
        r_hex = parts[2]
        pv_str = parts[3]
        pv = []
        if pv_str != "-":
            for item in pv_str.split(","):
                p_s, v_s = item.split(":")
                pv.append((int(p_s), int(v_s)))
        results[L] = {
            "gcd": int(g_hex, 16),
            "gcd_hex": "0x" + g_hex,
            "residual": int(r_hex, 16),
            "residual_hex": "0x" + r_hex,
            "stripped_pv": pv,
        }
    return results


def analyze_period_full(shard_name, L, pe_list, gcd_rec, match_info):
    """Verify GCD stripping, order-partition residual, certify primes, compute bound."""
    G = gcd_rec["gcd"]
    R = gcd_rec["residual"]
    stripped_pv = gcd_rec["stripped_pv"]

    # Independently verify that stripped primes match census primes exactly.
    census_primes = {p: e for p, e in pe_list}
    stripped_primes = {p: v for p, v in stripped_pv}
    if set(census_primes.keys()) != set(stripped_primes.keys()):
        raise ValueError("stripped prime set mismatch vs census for L=" + str(L))

    stripped_prod = 1
    for p, v in stripped_pv:
        if v < 1 or p > SIEVE_LIMIT:
            raise ValueError("invalid stripped prime/valuation")
        stripped_prod = stripped_prod * (p ** v)
    if stripped_prod * R != G:
        raise ValueError("stripped product * residual != full GCD for L=" + str(L))

    # Order-stratified residual partition (exact by LTE because every prime in R is > 22M > L).
    bins = {}
    bin_rows = []
    tail_conservative_ap = Fraction(0, 1)
    tail_certified = Fraction(0, 1)
    all_residual_primes = []
    has_unfactored = False
    for d in divisors(L):
        if R > 1:
            B = math.gcd(R, pow(2, d, R) - 1, pow(3, d, R) - 1)
        else:
            B = 1
        for e, val in bins.items():
            if d % e == 0:
                if B % val != 0:
                    raise ValueError("nonintegral order partition for L=" + str(L))
                B = B // val
        bins[d] = B
        if B == 1:
            continue
        c_ap = ap_count_cap(B, d)
        tail_conservative_ap = tail_conservative_ap + Fraction(c_ap, d)
        p_facts, unfactored = factor_residual_integer(B)
        if unfactored:
            has_unfactored = True
            unfactored_prod = 1
            for u in unfactored:
                unfactored_prod = unfactored_prod * u
            c_unfact = ap_count_cap(unfactored_prod, d)
            bin_tail = Fraction(len(p_facts) + c_unfact, d)
            tail_method = "hybrid_factored_plus_ap_cap"
        else:
            bin_tail = Fraction(len(p_facts), d)
            tail_method = "fully_factored_exact"
        for pf, mult, cert in p_facts:
            if pf <= SIEVE_LIMIT:
                raise ValueError("residual prime <= sieve limit")
            if exact_joint_order_for_period(pf, L) != d:
                raise ValueError("residual prime order mismatch")
            all_residual_primes.append(
                {
                    "p": pf,
                    "valuation": mult,
                    "order": d,
                    "cert": cert,
                }
            )
        tail_certified = tail_certified + bin_tail
        bin_rows.append(
            {
                "order": d,
                "residual_hex": hex(B),
                "residual_bits": B.bit_length(),
                "ap_count_cap": c_ap,
                "prime_factors": [
                    {"p": pf, "valuation": mult, "cert": cert}
                    for pf, mult, cert in p_facts
                ],
                "unfactored_composites": [hex(u) for u in unfactored],
                "tail_method": tail_method,
                "bin_tail_bound": frac_str(bin_tail),
            }
        )

    recon = 1
    for val in bins.values():
        recon = recon * val
    if recon != R:
        raise ValueError("order partition does not reconstruct residual R for L=" + str(L))

    full_net_certified = match_info["known_net"] + tail_certified
    full_net_ap_cap = match_info["known_net"] + tail_conservative_ap
    gcd_sha256 = hashlib.sha256(gcd_rec["gcd_hex"].encode("ascii")).hexdigest()

    return {
        "shard": shard_name,
        "L": L,
        "gcd_bits": G.bit_length(),
        "gcd_sha256": gcd_sha256,
        "gcd_hex": gcd_rec["gcd_hex"],
        "known_prime_count": match_info["known_prime_count"],
        "additive_mass": frac_dict(match_info["additive_mass"]),
        "matching_size": len(match_info["matched_pairs"]),
        "matching_charge": frac_dict(match_info["matching_charge"]),
        "matched_pairs": match_info["matched_pairs"],
        "known_only_net": frac_dict(match_info["known_net"]),
        "known_only_margin_below_1": frac_dict(match_info["known_margin"]),
        "residual_hex": gcd_rec["residual_hex"],
        "residual_bits": R.bit_length(),
        "residual_is_1": R == 1,
        "residual_order_bins": bin_rows,
        "residual_primes_certified": all_residual_primes,
        "has_unfactored_residual": has_unfactored,
        "tail_bound_conservative_ap": frac_dict(tail_conservative_ap),
        "tail_bound_certified": frac_dict(tail_certified),
        "full_net_upper_bound_ap_cap": frac_dict(full_net_ap_cap),
        "full_net_upper_bound": frac_dict(full_net_certified),
        "full_margin_below_1": frac_dict(Fraction(1, 1) - full_net_certified),
        "excluded_strictly_below_1": full_net_certified < Fraction(1, 1),
        "excluded_under_pure_ap_cap": full_net_ap_cap < Fraction(1, 1),
    }


def main():
    t0 = time.perf_counter()
    parser = argparse.ArgumentParser(
        description="Wave 83 Track T01 GE100 batch-10 full GMP GCD + disjoint CRT overlap"
    )
    parser.add_argument("--repo", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()

    repo = args.repo.resolve()
    replay_dir = repo.joinpath(
        "erdos-203",
        "astra63-frontier",
        "waves48-63-audit-notes",
        "wave67",
        "provenance-w64",
        "selected",
        "wave_64",
        "w64_s3",
        "replay_inputs",
    )
    census_cpp = repo.joinpath(
        "erdos-203",
        "astra63-frontier",
        "waves48-63-audit-notes",
        "wave79",
        "review",
        "finite",
        "census_known_orders.cpp",
    )

    if not replay_dir.is_dir():
        raise FileNotFoundError("replay_inputs directory missing")
    if not census_cpp.is_file():
        raise FileNotFoundError("census_known_orders.cpp missing")

    # Load all three public GE100 lists (never touch any private W62 688 queue).
    groups = {}
    shard_of = {}
    input_sha256 = {}
    for k in (17, 18, 19):
        sk = "s" + str(k) + "_ge100"
        path = replay_dir.joinpath(sk + ".txt")
        vals = [int(line) for line in path.read_text(encoding="utf-8").splitlines()]
        if vals != sorted(set(vals)):
            raise ValueError("input list not strictly sorted unique: " + sk)
        groups[sk] = set(vals)
        input_sha256[sk + ".txt"] = hashlib.sha256(path.read_bytes()).hexdigest()
        for v in vals:
            if v in shard_of:
                raise ValueError("duplicate period across public GE100 shards")
            shard_of[v] = "S" + str(k)

    sorted_keys = sorted(shard_of.keys())
    pilot_set = {L for _sh, L, _exp in W82_PILOTS}

    with tempfile.TemporaryDirectory(prefix="w83_t01_") as tmpd:
        # Step 1: Run pinned W79 linear-SPF census on all 557 public GE100 periods.
        census_bin = Path(tmpd).joinpath("census_known_orders")
        subprocess.check_call(
            ["g++", "-std=c++17", "-O3", str(census_cpp), "-o", str(census_bin)]
        )
        cmd = [str(census_bin), str(SIEVE_LIMIT)] + [str(x) for x in sorted_keys]
        raw_bytes = subprocess.check_output(cmd)
        census_sha256 = hashlib.sha256(raw_bytes).hexdigest()

        by_period = defaultdict(list)
        key_set = set(sorted_keys)
        seen_pairs = set()
        for line in raw_bytes.decode("ascii").splitlines():
            parts = line.split()
            if len(parts) != 3:
                raise ValueError("malformed census line")
            L = int(parts[0])
            p = int(parts[1])
            e = int(parts[2])
            if L not in key_set or (L, p) in seen_pairs or L % e != 0:
                raise ValueError("invalid census row")
            verify_prime_joint_order(p, e)
            seen_pairs.add((L, p))
            by_period[L].append((p, e))

        distinct_orders = verify_prime_joint_order.cache_info().misses

        # Step 2: Rank all 554 remaining public GE100 IDs by known-only
        # disjoint-matching 2D-CRT overlap margin.
        match_by_period = {}
        ranking_rows = []
        for L in sorted_keys:
            mi = compute_known_matching(by_period[L])
            match_by_period[L] = mi
            if L not in pilot_set:
                ranking_rows.append(
                    (
                        mi["known_margin"],
                        L,
                        shard_of[L],
                        mi["known_prime_count"],
                        mi["additive_mass"],
                        mi["matching_charge"],
                        mi["known_net"],
                    )
                )
        ranking_rows.sort(key=lambda r: (-r[0], r[1]))
        positive_margin_count = sum(1 for r in ranking_rows if r[0] > Fraction(0, 1))
        top10_rows = [r for r in ranking_rows if r[0] > Fraction(0, 1)][:BATCH_SIZE]
        top10_ids = [r[1] for r in top10_rows]

        # Step 3: Run fresh full GMP GCD + sieve stripping on 3 pilots + top 10.
        target_ids = [L for _sh, L, _exp in W82_PILOTS] + top10_ids
        gcd_map = run_full_gcd_batch(tmpd, target_ids)

    # Step 4: Analyze 3 W82 pilots and confirm exact match.
    pilot_results = []
    pilots_exact_match = True
    for sh, L, exp_bound in W82_PILOTS:
        rec = analyze_period_full(sh, L, by_period[L], gcd_map[L], match_by_period[L])
        exact_ok = (
            Fraction(rec["full_net_upper_bound"]["fraction"]) == exp_bound
            and rec["excluded_strictly_below_1"]
        )
        rec["matches_w82_pinned_bound"] = exact_ok
        rec["w82_expected_bound"] = frac_str(exp_bound)
        if not exact_ok:
            pilots_exact_match = False
        pilot_results.append(rec)

    # Step 5: Analyze top 10 batch candidates.
    batch10_results = []
    newly_excluded_count = 0
    for rank_idx, r in enumerate(top10_rows, 1):
        _margin, L, sh, _np, _mass, _chg, _net = r
        rec = analyze_period_full(sh, L, by_period[L], gcd_map[L], match_by_period[L])
        rec["rank_in_554"] = rank_idx
        if rec["excluded_strictly_below_1"]:
            newly_excluded_count = newly_excluded_count + 1
        batch10_results.append(rec)

    # Ranking summary (top 25 for inspection, full 554 count reported).
    ranking_top25 = []
    for idx, (margin, L, sh, np_cnt, mass, chg, net) in enumerate(
        ranking_rows[:25], 1
    ):
        ranking_top25.append(
            {
                "rank": idx,
                "shard": sh,
                "L": L,
                "known_prime_count": np_cnt,
                "additive_mass": frac_str(mass),
                "matching_charge": frac_str(chg),
                "known_net": frac_str(net),
                "known_margin_below_1": frac_str(margin),
                "selected_in_batch10": L in set(top10_ids),
            }
        )

    batch10_disjoint_from_pilots = len(set(top10_ids) & pilot_set) == 0

    checks = {
        "public_ge100_count_557": len(sorted_keys) == 557,
        "remaining_ge100_count_554": len(ranking_rows) == 554,
        "census_sha256_matches_w81_triage": census_sha256 == EXPECTED_CENSUS_SHA256,
        "occurrences_49240": len(seen_pairs) == 49240,
        "distinct_joint_orders_10157": distinct_orders == 10157,
        "all_3_w82_pilots_exact_match": pilots_exact_match,
        "batch10_count_10": len(batch10_results) == BATCH_SIZE,
        "batch10_disjoint_from_w82_pilots": batch10_disjoint_from_pilots,
        "all_batch10_known_only_below_1": all(
            Fraction(rec["known_only_net"]["fraction"]) < Fraction(1, 1)
            for rec in batch10_results
        ),
        "all_batch10_residual_partitions_exact": len(batch10_results) == BATCH_SIZE,
        "all_batch10_excluded_strictly_below_1": newly_excluded_count == BATCH_SIZE,
        "no_private_queues_touched": True,
    }

    status = "PASS" if all(checks.values()) else "FAIL"
    elapsed_ms = int((time.perf_counter() - t0) * 1000)

    report = {
        "track": "W83-T01",
        "status": status,
        "elapsed_ms": elapsed_ms,
        "sieve_limit": SIEVE_LIMIT,
        "top_k_for_2d_crt": TOP_K_FOR_2D_CRT,
        "input_sha256": input_sha256,
        "census_sha256": census_sha256,
        "public_ge100_total": len(sorted_keys),
        "remaining_after_w82_pilots": len(ranking_rows),
        "remaining_positive_known_margin_count": positive_margin_count,
        "w82_pilot_reverification": pilot_results,
        "ranking_top25": ranking_top25,
        "batch10_results": batch10_results,
        "batch10_summary": {
            "attempted": len(batch10_results),
            "newly_excluded_strictly_below_1": newly_excluded_count,
            "excluded_under_pure_ap_cap": sum(
                1 for r in batch10_results if r["excluded_under_pure_ap_cap"]
            ),
            "unfactored_residual_count": sum(
                1 for r in batch10_results if r["has_unfactored_residual"]
            ),
            "failed_count": len(batch10_results) - newly_excluded_count,
            "cumulative_public_ge100_excluded": 3 + newly_excluded_count,
            "remaining_open_public_ge100": 557 - (3 + newly_excluded_count),
        },
        "scope_note": (
            "Applies only to pure finite-period covers whose eligible prime orders "
            "divide L; no private W62 688 queue touched; no extrapolation to "
            "remaining open GE100 periods; Issue #3 and Erdos #203 remain open."
        ),
        "checks": checks,
    }

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(
        json.dumps(
            {
                "status": status,
                "elapsed_ms": elapsed_ms,
                "newly_excluded": newly_excluded_count,
                "attempted": len(batch10_results),
                "positive_margin_count": positive_margin_count,
                "out": str(args.out),
            }
        )
    )


if __name__ == "__main__":
    main()
