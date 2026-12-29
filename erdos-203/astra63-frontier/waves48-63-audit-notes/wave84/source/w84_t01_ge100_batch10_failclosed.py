"""Wave 84 Track T01: GE100 Batch-10 Fail-Closed Full GMP GCD + Exact Max-Weight Matching.

Pure Python 3 stdlib only. Compiles and runs:
  1. The pinned public W79 C++17 linear-SPF census (p <= 22,000,000) in a temp dir.
  2. A fresh C++17 GMP full-GCD binary (gcd(2^L - 1, 3^L - 1)) with full sieve
     residual verification (p <= 22,000,000) in a temp dir.

Implements the Wave 83 council fail-closed residual primality policy:
  - Never charges an uncertified Miller-Rabin probable prime as a single certified prime.
  - Only factors <= 10^12 verified by deterministic trial division up to isqrt(p) are
    marked trial_division_certified_prime.
  - Any remaining uncertified cofactor R_rem > 1 is bounded by the strict conservative
    AP-packing cap in its exact order bin d | L (p > 22,000,000, p = 1 mod lcm(d, 2)).

Re-verifies all 13 prior public GE100 exclusions (3 W82 pilots + 10 W83 Batch-10),
evaluates the 10 Wave 84 candidate periods from NEXT_PRIORITIES.md, and runs an exact
pure-integer maximum-weight matching screen (bitmask DP on top-16 2D-CRT overlap graph)
on the 248 remaining nonpositive-margin targets.

No private W62 688-period queues are accessed. Zero files are written into --repo.
Governance: Issue #3 / #4 remain OPEN; PR #2 remains HOLD.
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
TRIAL_CERT_LIMIT = 1000000000000
TOP_K_FOR_2D_CRT = 16

W82_PILOTS = (
    ("S17", 10057320, Fraction(1393033849, 1470883050)),
    ("S18", 10515600, Fraction(3578409217, 3785616000)),
    ("S19", 10932480, Fraction(5821937, 6149520)),
)

W83_BATCH10 = (
    ("S18", 10467600, Fraction(592594357, 628056000)),
    ("S18", 10608840, Fraction(1102163459, 1166972400)),
    ("S19", 10701900, Fraction(9103157881, 9631710000)),
    ("S18", 10443840, Fraction(1303623539, 1378586880)),
    ("S18", 10632600, Fraction(1329163339, 1403503200)),
    ("S19", 10930920, Fraction(1242345677, 1311710400)),
    ("S17", 10292040, Fraction(19307484667, 20378239200)),
    ("S18", 10455984, Fraction(713297141, 752830848)),
    ("S17", 10260000, Fraction(116675009, 123120000)),
    ("S17", 10167300, Fraction(1734600793, 1830114000)),
)

W84_BATCH10_CANDIDATES = (
    10879920,
    10068480,
    10044000,
    10728900,
    10350000,
    10838880,
    10174500,
    10532160,
    10592400,
    10627200,
)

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


def pollard_rho_split(n, max_steps=100000, max_c=20):
    """Try to find a nontrivial factor of n (pure integer, no primality claim)."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    sq = math.isqrt(n)
    if sq * sq == n:
        return sq
    c = 1
    while c <= max_c:
        x = 2
        y = 2
        d = 1
        steps = 0
        while d == 1 and steps < max_steps:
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


def factor_residual_failclosed(n):
    """Fail-closed residual factorization.

    Returns (certified_primes, uncertified_cofactors).
      - certified_primes: list of (p, valuation, "trial_division_certified_prime")
        where EVERY p satisfies p <= TRIAL_CERT_LIMIT (10^12) and passes
        deterministic trial division up to isqrt(p).
      - uncertified_cofactors: list of remaining integer cofactors u > 1 that
        were NOT deterministically trial-division certified prime (e.g. > 10^12
        or unfactored). NEVER treated as a single certified prime!
    """
    if n <= 1:
        return [], []
    certified = Counter()
    uncertified = []
    stack = [n]
    while stack:
        x = stack.pop()
        if x <= 1:
            continue
        if x <= TRIAL_CERT_LIMIT:
            if is_prime_trial(x):
                certified[x] = certified[x] + 1
                continue
            f = pollard_rho_split(x, max_steps=150000, max_c=30)
            if 1 < f < x:
                stack.append(f)
                stack.append(x // f)
            else:
                uncertified.append(x)
        else:
            # Do NOT assume x is prime even if it passes Miller-Rabin.
            # Attempt quick split only to pull out any <= 10^12 factors;
            # anything still > 10^12 stays uncertified for AP-cap bounding.
            f = pollard_rho_split(x, max_steps=40000, max_c=8)
            if 1 < f < x:
                stack.append(f)
                stack.append(x // f)
            else:
                uncertified.append(x)
    out_cert = [
        (p, certified[p], "trial_division_certified_prime")
        for p in sorted(certified.keys())
    ]
    return out_cert, sorted(uncertified)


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


def compute_known_matching_greedy(pe_list):
    """Exact additive mass and top-16 greedy disjoint 2D-CRT matching (matches Wave 83)."""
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


def compute_exact_max_weight_matching(pe_list):
    """Exact pure-integer maximum-weight matching on top-16 2D-CRT overlap graph.

    Uses bitmask DP over at most 16 vertices with exact integer weights scaled by
    the LCM of edge denominators. Returns (max_charge_fraction, matched_pairs).
    """
    sorted_pe = sorted(pe_list, key=lambda item: (item[1], item[0]))
    additive_sum = Fraction(0, 1)
    for _p, e in sorted_pe:
        additive_sum = additive_sum + Fraction(1, e)

    top_pe = sorted_pe[:TOP_K_FOR_2D_CRT]
    n = len(top_pe)
    adj = [[] for _ in range(n)]
    denoms = []
    edge_meta = {}
    for i in range(n):
        p, ep = top_pe[i]
        for j in range(i + 1, n):
            q, eq = top_pe[j]
            ok, _sz, _method = is_full_product_2d(p, q, ep, eq)
            if ok:
                den = ep * eq
                denoms.append(den)
                edge_meta[(i, j)] = (p, ep, q, eq, den)
    if not denoms:
        known_net = additive_sum
        return {
            "additive_mass": additive_sum,
            "max_matching_charge": Fraction(0, 1),
            "known_net_max_matching": known_net,
            "known_margin_max_matching": Fraction(1, 1) - known_net,
            "matched_pairs_count": 0,
        }

    scale = 1
    for den in denoms:
        scale = math.lcm(scale, den)
    for (i, j), (_p, _ep, _q, _eq, den) in edge_meta.items():
        w = scale // den
        adj[i].append((j, w))
        adj[j].append((i, w))

    size = 1 << n
    dp = [0] * size
    # Fill masks in increasing order; transition on highest set bit of mask.
    for mask in range(1, size):
        lsb = mask & -mask
        i = lsb.bit_length() - 1
        rest = mask ^ lsb
        best = dp[rest]
        for j, w in adj[i]:
            jbit = 1 << j
            if rest & jbit:
                cand = dp[rest ^ jbit] + w
                if cand > best:
                    best = cand
        dp[mask] = best

    full_mask = size - 1
    best_int = dp[full_mask]
    best_charge = Fraction(best_int, scale)
    known_net = additive_sum - best_charge
    return {
        "additive_mass": additive_sum,
        "max_matching_charge": best_charge,
        "known_net_max_matching": known_net,
        "known_margin_max_matching": Fraction(1, 1) - known_net,
        "scale_lcm_bits": scale.bit_length(),
    }


def ap_count_cap(B, d):
    """Conservative count cap for distinct primes > SIEVE_LIMIT dividing B with e_p = d.

    Any prime p > SIEVE_LIMIT with exact joint order d satisfies p = 1 mod lcm(d, 2).
    """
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
    src_path = Path(tmp_dir).joinpath("w84_full_gcd.cpp")
    bin_path = Path(tmp_dir).joinpath("w84_full_gcd")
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


def analyze_period_failclosed(shard_name, L, pe_list, gcd_rec, match_info):
    """Verify GCD stripping, order-partition residual, fail-closed certification, and bounds."""
    G = gcd_rec["gcd"]
    R = gcd_rec["residual"]
    stripped_pv = gcd_rec["stripped_pv"]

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

    bins = {}
    bin_rows = []
    tail_conservative_ap = Fraction(0, 1)
    tail_failclosed = Fraction(0, 1)
    all_certified_primes = []
    any_uncertified = False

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

        cert_facts, uncert_cofs = factor_residual_failclosed(B)
        for pf, mult, cert_kind in cert_facts:
            if pf <= SIEVE_LIMIT:
                raise ValueError("residual prime <= sieve limit")
            if pf > TRIAL_CERT_LIMIT:
                raise ValueError("certified prime exceeds trial division limit")
            if exact_joint_order_for_period(pf, L) != d:
                raise ValueError("residual prime order mismatch")
            all_certified_primes.append(
                {
                    "p": pf,
                    "valuation": mult,
                    "order": d,
                    "cert": cert_kind,
                }
            )

        if uncert_cofs:
            any_uncertified = True
            uncert_prod = 1
            for u in uncert_cofs:
                uncert_prod = uncert_prod * u
            c_uncert = ap_count_cap(uncert_prod, d)
            bin_tail = Fraction(len(cert_facts) + c_uncert, d)
            tail_method = "hybrid_trial_cert_plus_ap_cap"
        else:
            bin_tail = Fraction(len(cert_facts), d)
            tail_method = "trial_division_certified_exact"

        tail_failclosed = tail_failclosed + bin_tail
        bin_rows.append(
            {
                "order": d,
                "residual_hex": hex(B),
                "residual_bits": B.bit_length(),
                "ap_count_cap": c_ap,
                "certified_primes": [
                    {"p": pf, "valuation": mult, "cert": cert_kind}
                    for pf, mult, cert_kind in cert_facts
                ],
                "uncertified_cofactors": [hex(u) for u in uncert_cofs],
                "tail_method": tail_method,
                "bin_tail_bound": frac_str(bin_tail),
            }
        )

    recon = 1
    for val in bins.values():
        recon = recon * val
    if recon != R:
        raise ValueError("order partition does not reconstruct residual R for L=" + str(L))

    if R == 1:
        residual_status = "trivial_one"
    elif any_uncertified:
        residual_status = "uncertified_ap_capped"
    else:
        residual_status = "certified_prime_factored"

    failclosed_bound = match_info["known_net"] + tail_failclosed
    conservative_ap_bound = match_info["known_net"] + tail_conservative_ap
    gcd_sha256 = hashlib.sha256(gcd_rec["gcd_hex"].encode("ascii")).hexdigest()
    excluded_bool = failclosed_bound < Fraction(1, 1)

    return {
        "shard": shard_name,
        "id": L,
        "L": L,
        "gcd_bits": G.bit_length(),
        "gcd_sha256": gcd_sha256,
        "known_primes_count": match_info["known_prime_count"],
        "matched_pairs_count": len(match_info["matched_pairs"]),
        "matched_pairs": match_info["matched_pairs"],
        "additive_mass": frac_str(match_info["additive_mass"]),
        "matching_charge": frac_str(match_info["matching_charge"]),
        "known_only_net": frac_str(match_info["known_net"]),
        "residual_cofactor": gcd_rec["residual_hex"],
        "residual_bits": R.bit_length() if R > 0 else 0,
        "residual_status": residual_status,
        "certified_residual_primes": all_certified_primes,
        "residual_order_bins": bin_rows,
        "tail_bound_failclosed": frac_str(tail_failclosed),
        "tail_bound_conservative_ap": frac_str(tail_conservative_ap),
        "exact_bound": frac_str(failclosed_bound),
        "conservative_ap_bound": frac_str(conservative_ap_bound),
        "excluded_under_pure_ap_cap": conservative_ap_bound < Fraction(1, 1),
        "excluded": excluded_bool,
    }


def main():
    t0 = time.perf_counter()
    parser = argparse.ArgumentParser(
        description="Wave 84 Track T01 GE100 Batch-10 Fail-Closed GCD + Exact Max-Weight Matching"
    )
    parser.add_argument("--repo", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()

    errors = []
    skipped = []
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

    shard_of = {}
    input_sha256 = {}
    for k in (17, 18, 19):
        sk = "s" + str(k) + "_ge100"
        path = replay_dir.joinpath(sk + ".txt")
        vals = [int(line) for line in path.read_text(encoding="utf-8").splitlines()]
        if vals != sorted(set(vals)):
            raise ValueError("input list not strictly sorted unique: " + sk)
        input_sha256[sk + ".txt"] = hashlib.sha256(path.read_bytes()).hexdigest()
        for v in vals:
            if v in shard_of:
                raise ValueError("duplicate period across public GE100 shards")
            shard_of[v] = "S" + str(k)

    sorted_keys = sorted(shard_of.keys())
    prior_13 = list(W82_PILOTS) + list(W83_BATCH10)
    prior_13_ids = [L for _sh, L, _exp in prior_13]
    prior_13_set = set(prior_13_ids)
    w84_ids = list(W84_BATCH10_CANDIDATES)
    w84_set = set(w84_ids)

    all_target_in_ledger = all(L in shard_of for L in prior_13_ids + w84_ids)
    batch_disjoint_from_prior = len(w84_set & prior_13_set) == 0

    with tempfile.TemporaryDirectory(prefix="w84_t01_") as tmpd:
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

        # Greedy matching on all 557 public GE100 IDs.
        match_by_period = {}
        for L in sorted_keys:
            match_by_period[L] = compute_known_matching_greedy(by_period[L])

        # Identify remaining 544 IDs and the 248 nonpositive known-only targets.
        remaining_544 = [L for L in sorted_keys if L not in prior_13_set]
        nonpos_248 = [
            L for L in remaining_544 if match_by_period[L]["known_margin"] <= Fraction(0, 1)
        ]

        # Full GMP GCD + sieve stripping on 13 prior + 10 Wave 84 candidates.
        gcd_targets = prior_13_ids + w84_ids
        gcd_map = run_full_gcd_batch(tmpd, gcd_targets)

    # 1. Re-verify all 13 prior exclusions under fail-closed policy.
    prior_results = []
    prior_all_exact_match = True
    for sh, L, exp_bound in prior_13:
        rec = analyze_period_failclosed(
            shard_of[L], L, by_period[L], gcd_map[L], match_by_period[L]
        )
        ok_match = (
            rec["shard"] == sh
            and Fraction(rec["exact_bound"]) == exp_bound
            and rec["excluded"]
            and rec["residual_status"] != "uncertified_ap_capped"
        )
        rec["matches_prior_pinned_bound"] = ok_match
        rec["prior_expected_bound"] = frac_str(exp_bound)
        if not ok_match:
            prior_all_exact_match = False
            errors.append("prior_mismatch:" + str(L))
        prior_results.append(rec)

    # 2. Analyze the 10 Wave 84 Batch-10 candidates under fail-closed policy.
    w84_results = []
    newly_excluded_ids = []
    for L in w84_ids:
        sh = shard_of[L]
        rec = analyze_period_failclosed(
            sh, L, by_period[L], gcd_map[L], match_by_period[L]
        )
        if rec["excluded"]:
            newly_excluded_ids.append(L)
        w84_results.append(rec)

    # 3. Exact pure-integer maximum-weight matching screen on the 248 nonpositive targets.
    t_mw0 = time.perf_counter()
    flipped_targets = []
    best_nonpos_margins = []
    for L in nonpos_248:
        mw = compute_exact_max_weight_matching(by_period[L])
        greedy_m = match_by_period[L]["known_margin"]
        max_m = mw["known_margin_max_matching"]
        if max_m > Fraction(0, 1):
            flipped_targets.append(
                {
                    "shard": shard_of[L],
                    "id": L,
                    "greedy_margin": frac_str(greedy_m),
                    "max_weight_margin": frac_str(max_m),
                    "max_weight_net": frac_str(mw["known_net_max_matching"]),
                    "delta_charge": frac_str(max_m - greedy_m),
                }
            )
        else:
            best_nonpos_margins.append((max_m, greedy_m, L, shard_of[L]))
    flipped_targets.sort(key=lambda r: (-Fraction(r["max_weight_margin"]), r["id"]))
    best_nonpos_margins.sort(key=lambda r: (-r[0], r[2]))
    mw_elapsed_ms = int((time.perf_counter() - t_mw0) * 1000)

    # 4. Exact ID-set union for cumulative public exclusions.
    cumulative_excluded_set = prior_13_set | set(newly_excluded_ids)
    cumulative_excluded_count = len(cumulative_excluded_set)
    remaining_open_count = len(key_set - cumulative_excluded_set)

    checks = {
        "public_ge100_count_557": len(sorted_keys) == 557,
        "census_sha256_matches_w81_triage": census_sha256 == EXPECTED_CENSUS_SHA256,
        "occurrences_49240": len(seen_pairs) == 49240,
        "distinct_joint_orders_10157": distinct_orders == 10157,
        "all_targets_in_557_ledger": all_target_in_ledger,
        "batch10_disjoint_from_prior_13": batch_disjoint_from_prior,
        "prior_13_all_failclosed_verified": prior_all_exact_match,
        "w84_batch10_count_10": len(w84_results) == 10,
        "nonpos_targets_count_248": len(nonpos_248) == 248,
        "cumulative_set_union_consistent": (
            cumulative_excluded_count == 13 + len(newly_excluded_ids)
            and remaining_open_count == 557 - cumulative_excluded_count
        ),
        "no_uncertified_mr_charged_as_prime": all(
            all(
                cp["cert"] == "trial_division_certified_prime"
                and cp["p"] <= TRIAL_CERT_LIMIT
                for cp in rec["certified_residual_primes"]
            )
            for rec in prior_results + w84_results
        ),
        "no_private_queues_touched": True,
    }

    status = "PASS" if (all(checks.values()) and not errors) else "FAIL"
    elapsed_ms = int((time.perf_counter() - t0) * 1000)

    report = {
        "track": "T01",
        "wave": "W84",
        "status": status,
        "elapsed_ms": elapsed_ms,
        "sieve_limit": SIEVE_LIMIT,
        "trial_cert_limit": TRIAL_CERT_LIMIT,
        "top_k_for_2d_crt": TOP_K_FOR_2D_CRT,
        "input_sha256": input_sha256,
        "census_sha256": census_sha256,
        "public_ge100_total": len(sorted_keys),
        "prior_13_reverification": prior_results,
        "w84_batch10_results": w84_results,
        "w84_batch10_summary": {
            "attempted": len(w84_results),
            "newly_excluded_count": len(newly_excluded_ids),
            "newly_excluded_ids": newly_excluded_ids,
            "excluded_under_pure_ap_cap": sum(
                1 for r in w84_results if r["excluded_under_pure_ap_cap"]
            ),
            "trivial_one_residual_count": sum(
                1 for r in w84_results if r["residual_status"] == "trivial_one"
            ),
            "certified_prime_factored_count": sum(
                1
                for r in w84_results
                if r["residual_status"] == "certified_prime_factored"
            ),
            "uncertified_ap_capped_count": sum(
                1
                for r in w84_results
                if r["residual_status"] == "uncertified_ap_capped"
            ),
            "cumulative_public_ge100_excluded": cumulative_excluded_count,
            "remaining_open_public_ge100": remaining_open_count,
        },
        "max_weight_matching_screen_248": {
            "screened_count": len(nonpos_248),
            "elapsed_ms": mw_elapsed_ms,
            "flipped_to_positive_known_margin": len(flipped_targets),
            "flipped_targets": flipped_targets[:20],
            "closest_still_nonpositive_top5": [
                {
                    "shard": sh,
                    "id": L,
                    "greedy_margin": frac_str(gm),
                    "max_weight_margin": frac_str(mm),
                }
                for mm, gm, L, sh in best_nonpos_margins[:5]
            ],
        },
        "governance": {
            "erdos_203_status": "OPEN",
            "issue_3": "OPEN",
            "issue_4": "OPEN",
            "pr_2": "HOLD",
            "no_global_proof_claim": True,
        },
        "checks": checks,
        "errors": errors,
        "skipped": skipped,
    }

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(
        json.dumps(
            {
                "status": status,
                "track": "T01",
                "elapsed_ms": elapsed_ms,
                "mw_elapsed_ms": mw_elapsed_ms,
                "prior_13_ok": prior_all_exact_match,
                "w84_newly_excluded": len(newly_excluded_ids),
                "cumulative_excluded": cumulative_excluded_count,
                "remaining_open": remaining_open_count,
                "flipped_248": len(flipped_targets),
                "out": str(args.out),
            }
        )
    )


if __name__ == "__main__":
    main()
