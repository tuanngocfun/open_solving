"""Wave 82 Track T03: Public GE100 census reproduction & pairwise overlap pilot.

Pure Python 3 stdlib only. Compiles and runs the pinned public W79 C++17
linear-SPF census in a temporary directory, independently certifies every
distinct prime and joint order (2, 3 mod p), reproduces the 557/557 public
GE100 additive mass census, and runs a one-per-shard exact-rational pairwise
overlap / inclusion-exclusion pilot on the three near-threshold minima
(S17, S18, S19).

No private W62 688-period queues are accessed or referenced.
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
SIEVE_LOG2_FLOOR = 24
TOP_K_FOR_2D_CRT = 16


def prime_factors_distinct(n):
    """Return sorted distinct prime factors of positive integer n."""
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
    """Deterministic trial division primality check for p >= 2."""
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


@lru_cache(maxsize=None)
def verify_prime_joint_order(p, e):
    """Independently certify p is prime <= 22M and e = lcm(ord_p(2), ord_p(3))."""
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


def divisors(n):
    """Return sorted list of all positive divisors of n."""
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


def subgroup_size_2d(p, q):
    """Exact order of <(2, 2), (3, 3)> inside (Z/pZ)* x (Z/qZ)*."""
    seen = {(1, 1)}
    stack = [(1, 1)]
    while stack:
        a, b = stack.pop()
        na = (a * 2) % p
        nb = (b * 2) % q
        state = (na, nb)
        if state not in seen:
            seen.add(state)
            stack.append(state)
        na = (a * 3) % p
        nb = (b * 3) % q
        state = (na, nb)
        if state not in seen:
            seen.add(state)
            stack.append(state)
    return len(seen)


def frac_str(val):
    return str(val.numerator) + "/" + str(val.denominator)


def frac_dict(val):
    return {
        "fraction": frac_str(val),
        "numerator": str(val.numerator),
        "denominator": str(val.denominator),
    }


def run_shard_pilot(shard_name, period_L, pe_list):
    """Compute exact additive mass, pairwise overlaps, tail bound, and net."""
    sorted_pe = sorted(pe_list, key=lambda item: (item[1], item[0]))
    additive_sum = Fraction(0, 1)
    for _p, e in sorted_pe:
        additive_sum = additive_sum + Fraction(1, e)
    excess = additive_sum - Fraction(1, 1)

    # 1. Baseline: coprime-order pairs (gcd(e_p, e_q) == 1) across all known primes.
    coprime_pairs = []
    n_pe = len(sorted_pe)
    for i in range(n_pe):
        p, ep = sorted_pe[i]
        for j in range(i + 1, n_pe):
            q, eq = sorted_pe[j]
            if math.gcd(ep, eq) == 1:
                coprime_pairs.append((Fraction(1, ep * eq), p, ep, q, eq))
    coprime_pairs.sort(key=lambda item: (-item[0], item[1], item[3]))
    used_cp = set()
    cp_charge = Fraction(0, 1)
    cp_matching = []
    for ov, p, ep, q, eq in coprime_pairs:
        if p not in used_cp and q not in used_cp:
            used_cp.add(p)
            used_cp.add(q)
            cp_charge = cp_charge + ov
            cp_matching.append(
                {
                    "p": p,
                    "e_p": ep,
                    "q": q,
                    "e_q": eq,
                    "gcd_orders": 1,
                    "overlap": frac_str(ov),
                }
            )

    # 2. Primary: exact 2D CRT full-product pairs (|<(2,2),(3,3)>| == e_p * e_q)
    #    on the smallest TOP_K_FOR_2D_CRT primes ordered by (e_p, p).
    top_pe = sorted_pe[:TOP_K_FOR_2D_CRT]
    crt_pairs = []
    n_top = len(top_pe)
    for i in range(n_top):
        p, ep = top_pe[i]
        for j in range(i + 1, n_top):
            q, eq = top_pe[j]
            target_sz = ep * eq
            if math.gcd(ep, eq) == 1:
                sz = target_sz
                method = "coprime_orders"
            else:
                sz = subgroup_size_2d(p, q)
                method = "exact_2d_bfs"
            if sz == target_sz:
                crt_pairs.append(
                    (Fraction(1, target_sz), p, ep, q, eq, sz, method)
                )
    crt_pairs.sort(key=lambda item: (-item[0], item[1], item[3]))
    used_crt = set()
    crt_charge = Fraction(0, 1)
    crt_matching = []
    for ov, p, ep, q, eq, sz, method in crt_pairs:
        if p not in used_crt and q not in used_crt:
            used_crt.add(p)
            used_crt.add(q)
            crt_charge = crt_charge + ov
            crt_matching.append(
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

    known_only_net_coprime = additive_sum - cp_charge
    known_only_net_crt = additive_sum - crt_charge

    # 3. Certified pure-integer omitted/residual tail bound for primes p > 22M:
    #    2^24 = 16,777,216 < 22,000,000.
    #    For d <= 24: 2^d - 1 < 22,000,000 => zero primes p > 22M have e_p = d.
    #    For d >= 25: distinct primes p > 22M with e_p = d divide gcd(2^d-1, 3^d-1) < 2^d,
    #    so count r_d <= (d - 1) // 24.
    divs = divisors(period_L)
    divs_ge25 = [d for d in divs if d >= 25]
    tail_bound_all_div = Fraction(0, 1)
    max_single_div_tail = Fraction(0, 1)
    for d in divs_ge25:
        term = Fraction((d - 1) // SIEVE_LOG2_FLOOR, d)
        tail_bound_all_div = tail_bound_all_div + term
        if term > max_single_div_tail:
            max_single_div_tail = term

    net_certified_crt = known_only_net_crt + tail_bound_all_div
    net_certified_coprime = known_only_net_coprime + tail_bound_all_div

    return {
        "shard": shard_name,
        "L": period_L,
        "known_prime_count": len(sorted_pe),
        "smallest_order": sorted_pe[0][1],
        "largest_order": sorted_pe[-1][1],
        "additive_sum": frac_dict(additive_sum),
        "additive_excess_over_1": frac_dict(excess),
        "coprime_order_baseline": {
            "total_coprime_pairs": len(coprime_pairs),
            "disjoint_matching_size": len(cp_matching),
            "pairwise_overlap_charge": frac_dict(cp_charge),
            "known_only_net_upper_bound": frac_dict(known_only_net_coprime),
            "known_only_margin_minus_1": frac_dict(
                known_only_net_coprime - Fraction(1, 1)
            ),
            "known_only_below_1": known_only_net_coprime < Fraction(1, 1),
            "matched_pairs": cp_matching,
        },
        "exact_2d_crt_pilot": {
            "top_k_inspected": n_top,
            "total_full_product_pairs_in_top_k": len(crt_pairs),
            "disjoint_matching_size": len(crt_matching),
            "pairwise_overlap_charge": frac_dict(crt_charge),
            "known_only_net_upper_bound": frac_dict(known_only_net_crt),
            "known_only_margin_minus_1": frac_dict(
                known_only_net_crt - Fraction(1, 1)
            ),
            "known_only_below_1": known_only_net_crt < Fraction(1, 1),
            "matched_pairs": crt_matching,
        },
        "certified_omitted_tail": {
            "sieve_limit": SIEVE_LIMIT,
            "log2_floor_bound": SIEVE_LOG2_FLOOR,
            "divisor_count_total": len(divs),
            "divisor_count_ge25": len(divs_ge25),
            "zero_tail_max_d": 24,
            "max_single_divisor_tail_bound": frac_dict(max_single_div_tail),
            "certified_all_divisor_tail_bound": frac_dict(tail_bound_all_div),
            "proof_note": (
                "Because 2^24 = 16777216 < 22000000, no prime p > 22000000 "
                "can have joint order d <= 24. For each d | L with d >= 25, "
                "distinct primes p > 22000000 with e_p = d satisfy "
                "2^(24*r_d) < prod p <= gcd(2^d - 1, 3^d - 1) < 2^d, "
                "hence r_d <= (d - 1) // 24."
            ),
        },
        "net_corrected_upper_bound_with_certified_tail": {
            "crt_net_upper_bound": frac_dict(net_certified_crt),
            "crt_margin_minus_1": frac_dict(net_certified_crt - Fraction(1, 1)),
            "crt_strictly_below_1": net_certified_crt < Fraction(1, 1),
            "coprime_net_upper_bound": frac_dict(net_certified_coprime),
            "coprime_margin_minus_1": frac_dict(
                net_certified_coprime - Fraction(1, 1)
            ),
            "coprime_strictly_below_1": net_certified_coprime < Fraction(1, 1),
        },
        "non_coverability_proved": False,
        "verdict": (
            "HOLD: known-only (p <= 22M) overlap-corrected upper bound is "
            "strictly below 1, but certified omitted-prime tail (> 22M) from "
            "public-only records keeps the full certified upper bound >= 1."
        ),
    }


def main():
    t0 = time.perf_counter()
    parser = argparse.ArgumentParser(
        description="Wave 82 Track T03 public GE100 overlap pilot"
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
    triage_json_path = repo.joinpath(
        "erdos-203",
        "astra63-frontier",
        "waves48-63-audit-notes",
        "wave81",
        "review",
        "council",
        "ge100_triage.json",
    )

    if not replay_dir.is_dir():
        raise FileNotFoundError("replay_inputs directory missing")
    if not census_cpp.is_file():
        raise FileNotFoundError("census_known_orders.cpp missing")

    triage_ref = json.loads(triage_json_path.read_text(encoding="utf-8"))

    # Load all six public lists to confirm disjointness and exact counts.
    groups = {}
    input_sha256 = {}
    for k in (17, 18, 19):
        for suf in ("ge100", "in95_100"):
            name = "s" + str(k) + "_" + suf + ".txt"
            path = replay_dir.joinpath(name)
            vals = [int(line) for line in path.read_text(encoding="utf-8").splitlines()]
            if vals != sorted(set(vals)):
                raise ValueError("input list not strictly sorted unique: " + name)
            groups["s" + str(k) + "_" + suf] = set(vals)
            input_sha256[name] = hashlib.sha256(path.read_bytes()).hexdigest()

    group_keys = sorted(groups.keys())
    disjoint_all = True
    for i in range(len(group_keys)):
        for j in range(i + 1, len(group_keys)):
            if groups[group_keys[i]] & groups[group_keys[j]]:
                disjoint_all = False

    ge100_union = set()
    for k in (17, 18, 19):
        ge100_union = ge100_union | groups["s" + str(k) + "_ge100"]
    sorted_keys = sorted(ge100_union)

    all_public_union = set()
    for v in groups.values():
        all_public_union = all_public_union | v

    # Compile and execute census_known_orders.cpp inside a temporary directory.
    with tempfile.TemporaryDirectory(prefix="w82_t03_") as tmpd:
        census_bin = Path(tmpd).joinpath("census_known_orders")
        subprocess.check_call(
            ["g++", "-std=c++17", "-O3", str(census_cpp), "-o", str(census_bin)]
        )
        cmd = [str(census_bin), str(SIEVE_LIMIT)] + [str(x) for x in sorted_keys]
        raw_bytes = subprocess.check_output(cmd)

    census_sha256 = hashlib.sha256(raw_bytes).hexdigest()
    raw_text = raw_bytes.decode("ascii")

    mass = defaultdict(lambda: Fraction(0, 1))
    occ_count = Counter()
    by_period = defaultdict(list)
    seen_pairs = set()
    key_set = set(sorted_keys)

    for line in raw_text.splitlines():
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
        mass[L] = mass[L] + Fraction(1, e)
        occ_count[L] = occ_count[L] + 1
        by_period[L].append((p, e))

    distinct_orders = verify_prime_joint_order.cache_info().misses
    total_occurrences = len(seen_pairs)

    shard_summary = {}
    pilots = {}
    expected_minima = {
        "s17_ge100": (10057320, Fraction(47893, 47892), Fraction(1, 47892)),
        "s18_ge100": (
            10515600,
            Fraction(5258677, 5257800),
            Fraction(877, 5257800),
        ),
        "s19_ge100": (
            10932480,
            Fraction(2733779, 2733120),
            Fraction(659, 2733120),
        ),
    }

    minima_match = True
    all_ge1 = True
    for k in (17, 18, 19):
        sk = "s" + str(k) + "_ge100"
        ids = sorted(groups[sk])
        lo_L = min(ids, key=lambda x: mass[x])
        hi_L = max(ids, key=lambda x: mass[x])
        n_ge1 = sum(1 for x in ids if mass[x] >= Fraction(1, 1))
        if n_ge1 != len(ids):
            all_ge1 = False
        exp_L, exp_mass, exp_excess = expected_minima[sk]
        if (
            lo_L != exp_L
            or mass[lo_L] != exp_mass
            or (mass[lo_L] - Fraction(1, 1)) != exp_excess
        ):
            minima_match = False
        shard_summary[sk] = {
            "total": len(ids),
            "known_mass_ge1": n_ge1,
            "known_occurrences": sum(occ_count[x] for x in ids),
            "min": {
                "L": lo_L,
                "charge": frac_str(mass[lo_L]),
                "excess": frac_str(mass[lo_L] - Fraction(1, 1)),
            },
            "max": {
                "L": hi_L,
                "charge": frac_str(mass[hi_L]),
                "excess": frac_str(mass[hi_L] - Fraction(1, 1)),
            },
        }
        pilots[sk] = run_shard_pilot("S" + str(k), lo_L, by_period[lo_L])

    # Inventory of present vs absent public data for transparency.
    public_data_inventory = {
        "present_in_public_shards": [
            "Six public W64 replay-input period ID lists (s17/s18/s19 ge100 and in95_100)",
            "REPLAY_INPUTS_SHA256SUMS.txt",
            "Pinned W79 C++17 census_known_orders.cpp (primes p <= 22000000)",
            "Pinned W81 ge100_triage.json and ge100_peer.json aggregate references",
        ],
        "absent_from_public_shards": [
            "Full GCD values gcd(2^L - 1, 3^L - 1) and their bit lengths for GE100 periods",
            "Factorizations or residual prime factors p > 22000000 for GE100 periods",
            "Prime-power valuations v_p(gcd(2^L - 1, 3^L - 1)) for GE100 periods",
            "Any fixed-m residue-class cover assignment or distorted-law weight table",
        ],
        "private_queues_touched": False,
    }

    checks = {
        "public_lists_disjoint": disjoint_all,
        "public_ge100_count_557": len(sorted_keys) == 557,
        "public_all_distinct_count_1126": len(all_public_union) == 1126,
        "input_sha256_matches_w81_triage": (
            input_sha256 == triage_ref["input_sha256"]
        ),
        "census_sha256_matches_w81_triage": (
            census_sha256 == EXPECTED_CENSUS_SHA256
        ),
        "occurrences_49240": total_occurrences == 49240,
        "distinct_joint_orders_10157": distinct_orders == 10157,
        "all_557_additive_mass_ge1": all_ge1,
        "three_shard_minima_exact_match": minima_match,
        "all_3_pilots_known_only_2d_crt_below_1": all(
            pilots[sk]["exact_2d_crt_pilot"]["known_only_below_1"]
            for sk in ("s17_ge100", "s18_ge100", "s19_ge100")
        ),
        "all_3_pilots_known_only_coprime_below_1": all(
            pilots[sk]["coprime_order_baseline"]["known_only_below_1"]
            for sk in ("s17_ge100", "s18_ge100", "s19_ge100")
        ),
        "all_3_pilots_certified_net_ge1_honest": all(
            not pilots[sk]["net_corrected_upper_bound_with_certified_tail"][
                "crt_strictly_below_1"
            ]
            for sk in ("s17_ge100", "s18_ge100", "s19_ge100")
        ),
        "no_private_queues_touched": True,
    }

    status = "PASS" if all(checks.values()) else "FAIL"
    elapsed_ms = int((time.perf_counter() - t0) * 1000)

    report = {
        "track": "W82-T03",
        "status": status,
        "elapsed_ms": elapsed_ms,
        "sieve_limit": SIEVE_LIMIT,
        "public_counts": {k: len(groups[k]) for k in group_keys},
        "total_distinct_public_ids": len(all_public_union),
        "input_sha256": input_sha256,
        "census_sha256": census_sha256,
        "prime_occurrences": total_occurrences,
        "distinct_joint_orders": distinct_orders,
        "ge100_shards": shard_summary,
        "overlap_pilots": pilots,
        "public_data_inventory": public_data_inventory,
        "checks": checks,
    }

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(json.dumps({"status": status, "elapsed_ms": elapsed_ms, "out": str(args.out)}))


if __name__ == "__main__":
    main()
