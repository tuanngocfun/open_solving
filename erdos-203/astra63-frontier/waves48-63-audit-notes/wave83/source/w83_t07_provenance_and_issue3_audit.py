#!/usr/bin/env python3
"""Wave 83 Track T07: Provenance, Terminology Correction & Issue #3 Boundary Audit.

Fail-closed, pure Python 3 stdlib only, AST 0/0/0 (0 floats, 0 assert, 0 ast.Div).
Explicitly separates numerical replacement closure from unresolved historical provenance
obligations and corrects distinct_joint_orders -> distinct_prime_order_pairs while also
computing the true count of distinct order values e.
Never accesses, reconstructs, or publishes the private W62 688-period queue.
"""

import argparse
import ast
import collections
import fractions
import hashlib
import itertools
import json
import math
import pathlib
import re
import subprocess
import sys
import tempfile
import time

EXPECTED_REPO_HEAD = "035e23d5e6073bad03737d4460c7500e370c69a0"
EXPECTED_DEFAULT_BRANCH = "erdos-203-binomial-hybrids"
EXPECTED_DEFAULT_BRANCH_HEAD = "b4437020f3761252f5f7538008176fa3496f2009"
EXPECTED_W81_PR_HEAD = "914d2112fdab9a8c60398037a4931aeabf639b46"

EXPECTED_W62_S19_SHA256 = "668b1e51489f8ddb5521cf6abeb621d38b511b3afc4ed3e3f26a3d53cb4243b8"
EXPECTED_W78_CHARGES_SHA256 = "f6dc899d7ccd41184994dc0dfe785194d7c15876c1f16c3298b31a19df3fe11c"
EXPECTED_W79_CENSUS_TSV_SHA256 = "731217e4484bdc14545513da45020a78d7ddcb2b45b6207bd301e8ca31537d99"
EXPECTED_W79_CERT_SHA256 = "b718c56631c939bb90a1dacd72fd4cccb61227a818d0f2f07138e838fa73d7b2"
EXPECTED_W80_GMP_TSV_SHA256 = "6bea81dc00152fea7fc119cccbe8ac7a4dc0a8d6c9efc37e1f852d3c73ea4fd8"
EXPECTED_GE100_CENSUS_SHA256 = "fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d"

EXPECTED_PUBLIC_TARGET_LISTS = {
    "s17_in95_100.txt": (
        "dc61642ab3826db08bbfe4e763832eff7cc0c999f93846528a3e074862605986",
        191,
    ),
    "s17_ge100.txt": (
        "563981f151b39b70ef0484d30436ac6ff7d1cc083e6ba0a7b5829ec045b481d9",
        183,
    ),
    "s18_in95_100.txt": (
        "5b0aa81ce0b1e36f4a964a427f271656425f379149255a60b815bb0d587ea2bb",
        187,
    ),
    "s18_ge100.txt": (
        "05d7ae8c06f9a3182de200fefe4ff7453d178b955580c5bff7e32e108f4d59eb",
        182,
    ),
    "s19_in95_100.txt": (
        "89a72e2e837fc82d1ff2f928858cea6fe4754475e568479a2c1a9bbb74b9f77d",
        191,
    ),
    "s19_ge100.txt": (
        "813b616714d23d41a3dd6e7c70009293c528183eef86df233dcde21a38cdccf4",
        192,
    ),
}

EXPECTED_W82_PILOT_EXCLUSIONS = {
    "S17": (10057320, "1393033849/1470883050"),
    "S18": (10515600, "3578409217/3785616000"),
    "S19": (10932480, "5821937/6149520"),
}

PRIVATE_QUEUE_FILENAME_RE = re.compile(
    r"(?:w62_688|private_queue|remaining_688|s19_688|queue_688|688_queue|queue)",
    re.IGNORECASE,
)

PRIME_CUTOFF = 22000000

HISTORICAL_S19_ORIGINALS_MISSING = 85
HISTORICAL_S18_DELTA_ROWS_UNRESOLVED = 678


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check_self_hygiene(script_path):
    raw = script_path.read_bytes()
    crlf_count = raw.count(b"\r\n")
    bare_cr_count = raw.replace(b"\r\n", b"").count(b"\r")
    require(crlf_count == 0 and bare_cr_count == 0, f"Line ending failure: crlf={crlf_count} cr={bare_cr_count}")
    source = raw.decode("utf-8")
    tree = ast.parse(source, filename=str(script_path))
    float_count = 0
    assert_count = 0
    div_count = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            float_count += 1
        elif isinstance(node, ast.Assert):
            assert_count += 1
        elif isinstance(node, ast.Div):
            div_count += 1
    require(
        float_count == 0 and assert_count == 0 and div_count == 0,
        f"AST check failed: floats={float_count} asserts={assert_count} divs={div_count}",
    )
    return {
        "floats": float_count,
        "asserts": assert_count,
        "divs": div_count,
        "crlf": crlf_count,
        "bare_cr": bare_cr_count,
    }


def read_pinned_bytes(path, expected_sha256, label):
    require(path.is_file(), f"Missing pinned file {label}: {path}")
    raw = path.read_bytes()
    actual = hashlib.sha256(raw).hexdigest()
    require(actual == expected_sha256, f"SHA-256 mismatch for {label}: {actual} != {expected_sha256}")
    return raw


def load_public_period_set(path, expected_sha256, expected_count, label):
    raw = read_pinned_bytes(path, expected_sha256, label)
    vals = [int(tok) for tok in raw.split()]
    require(vals == sorted(set(vals)), f"List not strictly sorted or unique for {label}")
    require(len(vals) == expected_count, f"Count mismatch for {label}: {len(vals)} != {expected_count}")
    return set(vals)


def prime_factors_unique(n):
    factors = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            factors.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        factors.append(n)
    return factors


def is_prime_trial(p, cache):
    if p not in cache:
        if p < 2:
            cache[p] = False
        elif p == 2:
            cache[p] = True
        elif p % 2 == 0:
            cache[p] = False
        else:
            limit = math.isqrt(p)
            ok = True
            d = 3
            while d <= limit:
                if p % d == 0:
                    ok = False
                    break
                d += 2
            cache[p] = ok
    return cache[p]


def verify_exact_common_order(p, e, order_factor_cache):
    if pow(2, e, p) != 1 or pow(3, e, p) != 1:
        return False
    if e not in order_factor_cache:
        order_factor_cache[e] = prime_factors_unique(e)
    for d in order_factor_cache[e]:
        sub = e // d
        if pow(2, sub, p) == 1 and pow(3, sub, p) == 1:
            return False
    return True


def git_stdout(repo_dir, args):
    proc = subprocess.run(
        ["git", "-C", str(repo_dir)] + args,
        check=True,
        capture_output=True,
        text=True,
    )
    return proc.stdout.strip()


def verify_s19_exact_closure(base, target_groups, prime_cache, order_factor_cache):
    pub_w62_s19_path = base.joinpath(
        "wave67", "provenance-w64", "selected", "wave_62", "w62_s5_dir2_s19", "s19_in95_100.txt"
    )
    w78_finite = base.joinpath("wave78", "review", "finite")
    w79_finite = base.joinpath("wave79", "review", "finite")
    w80_finite = base.joinpath("wave80", "review", "finite")
    w81_finite = base.joinpath("wave81", "review", "finite")

    w64_s19_set = target_groups["s19_in95_100.txt"]
    w62_s19_set = load_public_period_set(
        pub_w62_s19_path,
        EXPECTED_W62_S19_SHA256,
        106,
        "W62 public S19 in95",
    )
    require(w62_s19_set <= w64_s19_set, "Public W62 S19 set is not a subset of W64 S19 set")
    periods = sorted(w64_s19_set - w62_s19_set)
    period_set = set(periods)
    require(len(periods) == 85, f"Expected 85 public gap periods, got {len(periods)}")
    require(periods[0] == 10668000 and periods[-1] == 10813680, "Public gap endpoints mismatch")

    w78_charges_raw = read_pinned_bytes(
        w78_finite.joinpath("independent-all85-charges.json"),
        EXPECTED_W78_CHARGES_SHA256,
        "W78 independent-all85-charges.json",
    )
    w79_census_raw = read_pinned_bytes(
        w79_finite.joinpath("known_order_census.tsv"),
        EXPECTED_W79_CENSUS_TSV_SHA256,
        "W79 known_order_census.tsv",
    )
    w79_cert_raw = read_pinned_bytes(
        w79_finite.joinpath("exact_support_certificate.json"),
        EXPECTED_W79_CERT_SHA256,
        "W79 exact_support_certificate.json",
    )
    w80_gmp_raw = read_pinned_bytes(
        w80_finite.joinpath("gmp-product-equality.tsv"),
        EXPECTED_W80_GMP_TSV_SHA256,
        "W80 gmp-product-equality.tsv",
    )

    w80_gmp_map = {}
    for line in w80_gmp_raw.decode("utf-8").splitlines():
        parts = line.split("\t")
        require(len(parts) == 3, f"Malformed GMP TSV line: {line}")
        l_val = int(parts[0])
        g_bits = int(parts[1])
        verdict = parts[2]
        require(l_val in period_set and l_val not in w80_gmp_map, f"Duplicate or unexpected L in GMP TSV: {l_val}")
        require(verdict == "EXACT_MATCH", f"Non-exact verdict in GMP TSV at L={l_val}: {verdict}")
        w80_gmp_map[l_val] = g_bits
    require(sorted(w80_gmp_map.keys()) == periods, "W80 GMP TSV coverage mismatch")

    w78_rows = json.loads(w78_charges_raw.decode("utf-8"))
    require([r["L"] for r in w78_rows] == periods, "W78 row ordering mismatch")

    w79_cert = json.loads(w79_cert_raw.decode("utf-8"))
    cert_by_l = {r["L"]: r for r in w79_cert["rows"]}
    require(sorted(cert_by_l.keys()) == periods, "W79 certificate row ordering mismatch")

    groups = collections.defaultdict(dict)
    for line in w79_census_raw.decode("utf-8").splitlines():
        parts = line.split()
        require(len(parts) == 3, f"Malformed TSV line: {line}")
        l_val, p_val, e_val = int(parts[0]), int(parts[1]), int(parts[2])
        require(l_val in period_set and p_val not in groups[l_val], "Duplicate or nonpublic key in census TSV")
        require(5 <= p_val <= PRIME_CUTOFF and e_val >= 1, "Prime or order out of range in census TSV")
        require(l_val % e_val == 0 and (p_val - 1) % e_val == 0, "Order divisibility failure in census TSV")
        groups[l_val][p_val] = e_val

    s19_primes_seen = set()
    s19_distinct_orders_seen = set()
    known_occurrences = 0
    residual_occurrences = 0
    total_occurrences = 0
    total_valuation_exp = 0
    max_valuation = 0
    worst_period = -1
    worst_qtot = fractions.Fraction(0, 1)

    for row in w78_rows:
        l_val = row["L"]
        ps = dict(groups[l_val])
        q_s = sum((fractions.Fraction(1, e_val) for e_val in ps.values()), fractions.Fraction(0, 1))
        require(len(ps) == row["known_primes"], f"Known prime count mismatch at L={l_val}")
        require(q_s == fractions.Fraction(row["qS"]), f"Known charge qS mismatch at L={l_val}")
        known_occurrences += len(ps)

        residual_prod = 1
        for ub in row["unknown_bins"]:
            p_res = int(ub["prime_power_product"])
            e_res = int(ub["e"])
            require(ub["cap"] == 1 and p_res > PRIME_CUTOFF and p_res not in ps, f"Bad residual bin at L={l_val}")
            ps[p_res] = e_res
            residual_prod *= p_res
            residual_occurrences += 1
        require(residual_prod == int(row["residual_global"]), f"Residual product mismatch at L={l_val}")

        q_tot = sum((fractions.Fraction(1, e_val) for e_val in ps.values()), fractions.Fraction(0, 1))
        require(q_tot == fractions.Fraction(row["qTot"]), f"Total charge qTot mismatch at L={l_val}")
        require(q_tot < 1, f"Period L={l_val} failed strict qTot < 1")

        if q_tot > worst_qtot:
            worst_qtot = q_tot
            worst_period = l_val

        product = 1
        rebuilt_triples = []
        for p_val, e_val in sorted(ps.items()):
            s19_primes_seen.add(p_val)
            s19_distinct_orders_seen.add(e_val)
            require(is_prime_trial(p_val, prime_cache), f"Composite factor {p_val} at L={l_val}")
            require(verify_exact_common_order(p_val, e_val, order_factor_cache), f"Bad order {e_val} for {p_val}")
            pk = p_val
            k = 1
            require(pow(2, l_val, pk) == 1 and pow(3, l_val, pk) == 1, f"Factor {p_val} does not divide G(L={l_val})")
            while pow(2, l_val, pk * p_val) == 1 and pow(3, l_val, pk * p_val) == 1:
                pk *= p_val
                k += 1
            product *= pk
            total_valuation_exp += k
            if k > max_valuation:
                max_valuation = k
            rebuilt_triples.append([p_val, e_val, k])

        total_occurrences += len(rebuilt_triples)
        require(product.bit_length() == row["G_bits"], f"Product bit length mismatch at L={l_val}")
        require(product.bit_length() == w80_gmp_map[l_val], f"W80 GMP TSV bit length mismatch at L={l_val}")

        cert_row = cert_by_l[l_val]
        require(str(product) == cert_row["product"], f"W79 cert product mismatch at L={l_val}")
        require(product.bit_length() == cert_row["G_bits"], f"W79 cert G_bits mismatch at L={l_val}")
        require(str(q_tot) == cert_row["qTot"], f"W79 cert qTot mismatch at L={l_val}")
        require(rebuilt_triples == cert_row["prime_powers"], f"W79 cert prime_powers mismatch at L={l_val}")

    distinct_primes = len(s19_primes_seen)
    distinct_order_values = len(s19_distinct_orders_seen)
    expected_worst_qtot = fractions.Fraction(194447, 194796)
    expected_worst_margin = fractions.Fraction(349, 194796)
    actual_worst_margin = fractions.Fraction(1, 1) - worst_qtot

    require(known_occurrences == 6045, f"Known occurrences mismatch: {known_occurrences}")
    require(residual_occurrences == 36, f"Residual occurrences mismatch: {residual_occurrences}")
    require(total_occurrences == 6081, f"Prime occurrences mismatch: {total_occurrences}")
    require(distinct_primes == 2633, f"Distinct primes mismatch: {distinct_primes}")
    require(total_valuation_exp == 6328, f"Sum of exponents mismatch: {total_valuation_exp}")
    require(max_valuation == 6, f"Max valuation mismatch: {max_valuation}")
    require(worst_period == 10713780, f"Worst period mismatch: {worst_period}")
    require(worst_qtot == expected_worst_qtot, f"Worst qTot mismatch: {worst_qtot}")
    require(actual_worst_margin == expected_worst_margin, f"Worst margin mismatch: {actual_worst_margin}")

    ind_s19 = json.loads(w81_finite.joinpath("independent_s19.json").read_text(encoding="utf-8"))
    require(ind_s19["status"] == "PASS", "W81 independent_s19.json status not PASS")
    require(ind_s19["gap_count"] == 85, "W81 independent_s19.json gap_count mismatch")
    require(ind_s19["occurrences"] == total_occurrences, "W81 independent_s19.json occurrences mismatch")
    require(ind_s19["distinct_primes"] == distinct_primes, "W81 independent_s19.json distinct_primes mismatch")
    require(ind_s19["sum_of_exponents"] == total_valuation_exp, "W81 independent_s19.json sum_of_exponents mismatch")
    require(ind_s19["max_valuation"] == max_valuation, "W81 independent_s19.json max_valuation mismatch")
    require(ind_s19["worst_period"] == worst_period, "W81 independent_s19.json worst_period mismatch")
    require(ind_s19["worst_qtot"] == str(worst_qtot), "W81 independent_s19.json worst_qtot mismatch")

    return {
        "classification": "numerical_replacement_closure_only_not_historical_recovery",
        "periods_closed": 85,
        "periods_total": 85,
        "public_gap_range": [10668000, 10813680],
        "w64_public_count": 191,
        "w62_public_count": 106,
        "known_prime_occurrences": known_occurrences,
        "residual_prime_occurrences": residual_occurrences,
        "prime_occurrences": total_occurrences,
        "distinct_primes": distinct_primes,
        "distinct_prime_order_pairs": distinct_primes,
        "distinct_order_values_e": distinct_order_values,
        "sum_of_exponents": total_valuation_exp,
        "max_valuation": max_valuation,
        "worst_period": worst_period,
        "worst_qtot": str(worst_qtot),
        "worst_margin": str(actual_worst_margin),
        "council_gmp_exact_match_count": len(w80_gmp_map),
        "gcd_equality_evidence_mode": "pinned_w80_gmp_bit_length_log_plus_modular_divisibility",
        "w81_independent_s19_cross_checked": True,
    }


def verify_ge100_census(base, target_groups, prime_cache, order_factor_cache):
    cpp_path = base.joinpath("wave79", "review", "finite", "census_known_orders.cpp")
    require(cpp_path.is_file(), f"Missing census C++ source: {cpp_path}")
    triage_path = base.joinpath("wave81", "review", "council", "ge100_triage.json")
    peer_path = base.joinpath("wave81", "review", "council", "ge100_peer.json")
    require(triage_path.is_file(), f"Missing W81 ge100_triage.json: {triage_path}")
    require(peer_path.is_file(), f"Missing W81 ge100_peer.json: {peer_path}")
    w81_triage = json.loads(triage_path.read_text(encoding="utf-8"))
    w81_peer = json.loads(peer_path.read_text(encoding="utf-8"))

    ge100_keys = sorted(
        target_groups["s17_ge100.txt"]
        | target_groups["s18_ge100.txt"]
        | target_groups["s19_ge100.txt"]
    )
    ge100_set = set(ge100_keys)
    require(len(ge100_keys) == 557, f"Expected 557 GE100 periods, got {len(ge100_keys)}")

    with tempfile.TemporaryDirectory() as tmpdir:
        bin_path = pathlib.Path(tmpdir).joinpath("ge100_census")
        subprocess.run(
            ["g++", "-std=c++17", "-O3", str(cpp_path), "-o", str(bin_path)],
            check=True,
            capture_output=True,
            text=True,
        )
        proc = subprocess.run(
            [str(bin_path), str(PRIME_CUTOFF)] + [str(l_val) for l_val in ge100_keys],
            check=True,
            capture_output=True,
            text=True,
        )
        census_text = proc.stdout

    census_sha256 = hashlib.sha256(census_text.encode("utf-8")).hexdigest()
    require(
        census_sha256 == EXPECTED_GE100_CENSUS_SHA256,
        f"GE100 census SHA-256 mismatch: {census_sha256} != {EXPECTED_GE100_CENSUS_SHA256}",
    )
    require(
        census_sha256 == w81_triage["census_sha256"],
        "GE100 census SHA-256 mismatch vs W81 ge100_triage.json",
    )
    require(
        census_sha256 == w81_peer["digest"],
        "GE100 census SHA-256 mismatch vs W81 ge100_peer.json",
    )

    charges = collections.defaultdict(lambda: fractions.Fraction(0, 1))
    occ_counts = collections.Counter()
    seen_lp = set()
    verified_pe = {}
    distinct_order_values_set = set()
    order_value_hist = collections.Counter()

    for line in census_text.splitlines():
        parts = line.split()
        require(len(parts) == 3, f"Malformed GE100 census line: {line}")
        l_val, p_val, e_val = int(parts[0]), int(parts[1]), int(parts[2])
        require(l_val in ge100_set, f"Unexpected L in GE100 census: {l_val}")
        require((l_val, p_val) not in seen_lp, f"Duplicate (L,p) in GE100 census: {(l_val, p_val)}")
        require(5 <= p_val <= PRIME_CUTOFF and e_val >= 1, f"Out-of-range (p,e): {(p_val, e_val)}")
        require(l_val % e_val == 0 and (p_val - 1) % e_val == 0, f"Order divisibility failure: {(l_val, p_val, e_val)}")
        if p_val in verified_pe:
            require(verified_pe[p_val] == e_val, f"Inconsistent order for prime {p_val}")
        else:
            require(is_prime_trial(p_val, prime_cache), f"Composite p in GE100 census: {p_val}")
            require(verify_exact_common_order(p_val, e_val, order_factor_cache), f"Bad order {e_val} for p={p_val}")
            verified_pe[p_val] = e_val
            distinct_order_values_set.add(e_val)
            order_value_hist[e_val] += 1
        seen_lp.add((l_val, p_val))
        charges[l_val] += fractions.Fraction(1, e_val)
        occ_counts[l_val] += 1

    total_occ = len(seen_lp)
    distinct_prime_order_pairs = len(verified_pe)
    distinct_order_values_e = len(distinct_order_values_set)
    require(total_occ == 49240, f"GE100 occurrences mismatch: {total_occ}")
    require(
        distinct_prime_order_pairs == 10157,
        f"GE100 distinct prime_order_pairs mismatch: {distinct_prime_order_pairs}",
    )
    require(
        distinct_order_values_e < distinct_prime_order_pairs,
        f"Expected fewer distinct order values than prime_order_pairs: {distinct_order_values_e} >= {distinct_prime_order_pairs}",
    )
    require(w81_triage["prime_occurrences"] == total_occ, "W81 triage prime_occurrences mismatch")
    require(w81_peer["occurrences"] == total_occ, "W81 peer occurrences mismatch")
    require(
        w81_triage["prime_order_pairs_verified"] == distinct_prime_order_pairs,
        "W81 triage prime_order_pairs_verified mismatch",
    )
    require(
        w81_peer["orders"] == distinct_prime_order_pairs,
        "W81 peer orders (prime_order_pairs) mismatch",
    )

    shard_summary = {}
    total_ge1 = 0
    for shard_key, peer_key in (("s17_ge100", "17"), ("s18_ge100", "18"), ("s19_ge100", "19")):
        ls = target_groups[f"{shard_key}.txt"]
        ge1 = sum(1 for l_val in ls if charges[l_val] >= 1)
        occ = sum(occ_counts[l_val] for l_val in ls)
        lo_l = min(ls, key=lambda l_val: (charges[l_val], l_val))
        hi_l = max(ls, key=lambda l_val: (charges[l_val], l_val))
        require(ge1 == len(ls), f"Shard {shard_key} not all mass >= 1: {ge1} != {len(ls)}")
        exp = w81_triage["ge100"][shard_key]
        peer_exp = w81_peer["shards"][peer_key]
        require(ge1 == exp["known_mass_ge1"] and len(ls) == exp["total"], f"Shard {shard_key} count mismatch vs W81 triage")
        require(occ == exp["known_occurrences"], f"Shard {shard_key} occurrences mismatch vs W81 triage")
        require(lo_l == exp["min"]["L"] and str(charges[lo_l]) == exp["min"]["charge"], f"Shard {shard_key} min mismatch vs W81 triage")
        require(hi_l == exp["max"]["L"] and str(charges[hi_l]) == exp["max"]["charge"], f"Shard {shard_key} max mismatch vs W81 triage")
        require(ge1 == peer_exp["known_mass_ge1"] and len(ls) == peer_exp["count"], f"Shard {shard_key} count mismatch vs W81 peer")
        require(occ == peer_exp["occurrences"], f"Shard {shard_key} occurrences mismatch vs W81 peer")
        require(lo_l == peer_exp["min_L"] and str(charges[lo_l]) == peer_exp["min_mass"], f"Shard {shard_key} min mismatch vs W81 peer")
        require(hi_l == peer_exp["max_L"] and str(charges[hi_l]) == peer_exp["max_mass"], f"Shard {shard_key} max mismatch vs W81 peer")
        total_ge1 += ge1
        shard_summary[shard_key] = {
            "total": len(ls),
            "known_mass_ge1": ge1,
            "known_occurrences": occ,
            "min": {"L": lo_l, "charge": str(charges[lo_l])},
            "max": {"L": hi_l, "charge": str(charges[hi_l])},
        }

    require(total_ge1 == 557, f"Total GE100 mass >= 1 mismatch: {total_ge1}")

    top_order_multiplicities = [
        {"e": e_val, "prime_count": cnt}
        for e_val, cnt in order_value_hist.most_common(10)
    ]

    return {
        "total_targets": 557,
        "known_mass_ge1": total_ge1,
        "prime_cutoff": PRIME_CUTOFF,
        "prime_occurrences": total_occ,
        "distinct_prime_order_pairs": distinct_prime_order_pairs,
        "distinct_order_values_e": distinct_order_values_e,
        "min_order_value_e": min(distinct_order_values_set),
        "max_order_value_e": max(distinct_order_values_set),
        "top_order_multiplicities": top_order_multiplicities,
        "terminology_correction": {
            "w82_t07_label": "distinct_joint_orders",
            "corrected_label": "distinct_prime_order_pairs",
            "pair_count": distinct_prime_order_pairs,
            "true_distinct_order_values_e": distinct_order_values_e,
            "reason": (
                "W82 T07 counted len(verified_pe), which is distinct (p, e) pairs "
                "(equivalently distinct primes p), not distinct order values e."
            ),
        },
        "census_sha256": census_sha256,
        "w81_triage_and_peer_cross_checked": True,
        "shards": shard_summary,
    }


def verify_w82_pilot_and_issue3_boundary(base, target_groups):
    w82_peer_path = base.joinpath("wave82", "review", "council", "ge100_peer.json")
    require(w82_peer_path.is_file(), f"Missing W82 ge100_peer.json: {w82_peer_path}")
    w82_peer = json.loads(w82_peer_path.read_text(encoding="utf-8"))

    ge100_by_shard = {
        "S17": target_groups["s17_ge100.txt"],
        "S18": target_groups["s18_ge100.txt"],
        "S19": target_groups["s19_ge100.txt"],
    }
    pilot_entries = {}
    pilot_ids = set()
    for shard_label, (expected_l, expected_net_str) in EXPECTED_W82_PILOT_EXCLUSIONS.items():
        rec = w82_peer[shard_label]
        l_val = int(rec["L"])
        net_frac = fractions.Fraction(rec["net"])
        require(l_val == expected_l, f"W82 pilot L mismatch for {shard_label}: {l_val} != {expected_l}")
        require(l_val in ge100_by_shard[shard_label], f"W82 pilot L={l_val} not in public {shard_label} ge100 set")
        require(net_frac == fractions.Fraction(expected_net_str), f"W82 pilot net mismatch for {shard_label}")
        require(net_frac < 1, f"W82 pilot net not < 1 for {shard_label}")
        pilot_ids.add(l_val)
        pilot_entries[shard_label] = {
            "L": l_val,
            "net_exact": str(net_frac),
            "margin_exact": rec["margin"],
            "tail_exact": rec["tail_exact"],
            "gcd_bits": rec["gcd_bits"],
            "scope": "inherited_pure_fixed_period_model_only",
        }

    public_ge100_total = sum(len(v) for v in ge100_by_shard.values())
    require(public_ge100_total == 557, f"Expected 557 public GE100 IDs, got {public_ge100_total}")
    pilot_count = len(pilot_ids)
    require(pilot_count == 3, f"Expected 3 W82 pilot exclusions, got {pilot_count}")
    remaining = public_ge100_total - pilot_count
    require(remaining == 554, f"Expected 554 remaining public GE100 IDs, got {remaining}")

    return {
        "issue_3_status": "OPEN",
        "numerical_replacement_closure": {
            "s19_public_gap_periods_closed": 85,
            "s19_public_gap_periods_total": 85,
            "ge100_additive_mass_ge1_confirmed": 557,
            "ge100_w82_pilot_pure_fixed_period_excluded": pilot_count,
            "ge100_w82_pilot_entries": pilot_entries,
        },
        "unresolved_historical_provenance_obligations": {
            "historical_s19_originals_missing": HISTORICAL_S19_ORIGINALS_MISSING,
            "historical_s18_delta_rows_unresolved": HISTORICAL_S18_DELTA_ROWS_UNRESOLVED,
            "public_ge100_remaining_outside_w82_pilot": remaining,
            "issue_3_named_historical_artifacts_still_open": [
                "original_45000_65145_residual_rows",
                "archived_10163_stage_b_rows",
                "raw_chunk_inputs_and_s17_s18_shard_provenance",
            ],
            "note": (
                "Recomputed public replacement closure does not recover missing historical "
                "originals or discharge Issue #3 full duplicate-resistant census and provenance "
                "obligations. Do not subtract the 3 W82 pilot exclusions from an old cumulative "
                "historical unresolved count without an exact identity-to-ledger join."
            ),
        },
    }


def verify_governance_and_private_boundary(repo_dir, base):
    head = git_stdout(repo_dir, ["rev-parse", "HEAD"])
    require(head == EXPECTED_REPO_HEAD, f"HEAD mismatch: {head} != {EXPECTED_REPO_HEAD}")

    refs_raw = git_stdout(repo_dir, ["show-ref"])
    ref_map = {}
    for line in refs_raw.splitlines():
        parts = line.split()
        if len(parts) == 2:
            ref_map[parts[1]] = parts[0]

    default_ref_name = f"refs/heads/{EXPECTED_DEFAULT_BRANCH}"
    remote_default_ref = f"refs/remotes/origin/{EXPECTED_DEFAULT_BRANCH}"
    local_default_head = ref_map.get(default_ref_name) or ref_map.get(remote_default_ref)
    if local_default_head is not None:
        require(
            local_default_head == EXPECTED_DEFAULT_BRANCH_HEAD,
            f"Default branch ref moved: {local_default_head} != {EXPECTED_DEFAULT_BRANCH_HEAD}",
        )
        default_ref_source = "git_ref_verified"
    else:
        default_ref_source = "pinned_docs_only_shallow_clone"

    w81_ledger_path = base.joinpath("wave81", "source", "WAVES_48_TO_81_DELTA_LEDGER.json")
    w82_ledger_path = base.joinpath("wave82", "source", "WAVES_48_TO_82_DELTA_LEDGER.json")
    full_dispatch_path = base.joinpath("wave81", "review", "gate", "full_dispatch.json")

    w81_ledger = json.loads(w81_ledger_path.read_text(encoding="utf-8"))
    w82_ledger = json.loads(w82_ledger_path.read_text(encoding="utf-8"))
    full_dispatch = json.loads(full_dispatch_path.read_text(encoding="utf-8"))

    for label, ledger in (("w81", w81_ledger), ("w82", w82_ledger)):
        gov = ledger["governance"]
        require(ledger["default_branch"] == EXPECTED_DEFAULT_BRANCH, f"{label} default_branch mismatch")
        require(
            ledger["default_branch_head"] == EXPECTED_DEFAULT_BRANCH_HEAD,
            f"{label} default_branch_head mismatch",
        )
        require(gov["pr_2"] == "HOLD", f"{label} pr_2 not HOLD: {gov['pr_2']}")
        require(gov["issue_3"] == "OPEN", f"{label} issue_3 not OPEN: {gov['issue_3']}")
        require(gov["issue_4"] == "OPEN", f"{label} issue_4 not OPEN: {gov['issue_4']}")
        require(gov["erdos_203"] == "OPEN", f"{label} erdos_203 not OPEN: {gov['erdos_203']}")
        require(gov["no_private_queue_published"] is True, f"{label} no_private_queue_published is not True")

    require(
        w82_ledger["pr_2_head_pinned"] == EXPECTED_W81_PR_HEAD,
        f"w82 pr_2_head_pinned mismatch: {w82_ledger['pr_2_head_pinned']}",
    )
    require(
        w82_ledger["governance"]["private_w62_688_accessed"] is False,
        "w82 private_w62_688_accessed is not False",
    )
    require(
        full_dispatch["default_branch_head"] == EXPECTED_DEFAULT_BRANCH_HEAD,
        "full_dispatch default_branch_head mismatch",
    )

    tracked_files = git_stdout(repo_dir, ["ls-files"]).splitlines()
    private_queue_hits = []
    for rel in tracked_files:
        name = pathlib.PurePosixPath(rel).name
        if PRIVATE_QUEUE_FILENAME_RE.search(name):
            private_queue_hits.append(rel)
    require(len(private_queue_hits) == 0, f"Private queue files found in git tree: {private_queue_hits}")

    return {
        "repo_head": head,
        "w81_pr_head_ref": EXPECTED_W81_PR_HEAD,
        "default_branch": EXPECTED_DEFAULT_BRANCH,
        "default_branch_head": EXPECTED_DEFAULT_BRANCH_HEAD,
        "default_branch_verification_mode": default_ref_source,
        "pr_2_status": "HOLD",
        "issue_3_status": "OPEN",
        "issue_4_status": "OPEN",
        "erdos_203_status": "OPEN",
        "private_w62_688_accessed": False,
        "no_private_queue_published": True,
        "tracked_git_files_scanned": len(tracked_files),
        "private_queue_files_in_git_tree": len(private_queue_hits),
        "private_queue_hits": private_queue_hits,
        "private_boundary_verification_scope": (
            "Tracked git filename regex scan at HEAD plus pinned governance declarations; "
            "this tool does not access any private queue."
        ),
    }


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Wave 83 Track T07: Provenance, prime_order_pairs terminology correction, "
            "and Issue #3 boundary audit."
        )
    )
    parser.add_argument("--repo", required=True, help="Path to git repository (/tmp/repo_w82)")
    parser.add_argument("--out", required=True, help="Path to write output JSON report")
    args = parser.parse_args()

    t0 = time.monotonic_ns()
    script_path = pathlib.Path(__file__).resolve()
    hygiene = check_self_hygiene(script_path)

    repo_dir = pathlib.Path(args.repo).resolve()
    out_path = pathlib.Path(args.out).resolve()
    require(repo_dir.is_dir(), f"Repo directory not found: {repo_dir}")

    base = repo_dir.joinpath("erdos-203", "astra63-frontier", "waves48-63-audit-notes")
    pub_w64_dir = base.joinpath("wave67", "provenance-w64", "selected", "wave_64", "w64_s3", "replay_inputs")

    # 1. Independently verify the 6 public target lists and pairwise disjointness
    target_groups = {}
    for fname, (sha, expected_n) in EXPECTED_PUBLIC_TARGET_LISTS.items():
        target_groups[fname] = load_public_period_set(
            pub_w64_dir.joinpath(fname),
            sha,
            expected_n,
            f"W64 public {fname}",
        )

    pair_count = 0
    for (name_a, set_a), (name_b, set_b) in itertools.combinations(sorted(target_groups.items()), 2):
        require(not (set_a & set_b), f"Unexpected intersection between {name_a} and {name_b}")
        pair_count += 1
    require(pair_count == 15, f"Expected 15 pairwise checks, got {pair_count}")

    in95_counts = {
        "S17": len(target_groups["s17_in95_100.txt"]),
        "S18": len(target_groups["s18_in95_100.txt"]),
        "S19": len(target_groups["s19_in95_100.txt"]),
    }
    ge100_counts = {
        "S17": len(target_groups["s17_ge100.txt"]),
        "S18": len(target_groups["s18_ge100.txt"]),
        "S19": len(target_groups["s19_ge100.txt"]),
    }
    public_in95_ids = sum(in95_counts.values())
    public_ge100_ids = sum(ge100_counts.values())
    public_distinct_ids = len(set.union(*target_groups.values()))
    require(public_in95_ids == 569, f"Expected 569 public in95_100 IDs, got {public_in95_ids}")
    require(public_ge100_ids == 557, f"Expected 557 public GE100 IDs, got {public_ge100_ids}")
    require(public_distinct_ids == 1126, f"Expected 1126 public distinct IDs, got {public_distinct_ids}")

    prime_cache = {}
    order_factor_cache = {}

    # 2. Independently verify S19 85/85 numerical replacement closure
    s19 = verify_s19_exact_closure(base, target_groups, prime_cache, order_factor_cache)

    # 3. Independently verify GE100 557/557 census with corrected terminology + true distinct order values e
    ge100 = verify_ge100_census(base, target_groups, prime_cache, order_factor_cache)

    # 4. Separate numerical replacement closure from unresolved historical provenance obligations
    issue3_boundary = verify_w82_pilot_and_issue3_boundary(base, target_groups)

    # 5. Independently verify governance & tracked git tree private queue boundary
    governance = verify_governance_and_private_boundary(repo_dir, base)

    elapsed_ms = (time.monotonic_ns() - t0) // 1000000
    checks = {
        "ast_0_0_0": True,
        "line_endings_lf_only": True,
        "repo_head_verified": True,
        "default_branch_head_pinned_verified": True,
        "governance_statuses_verified": True,
        "zero_private_queue_files_in_git_tree": True,
        "private_w62_688_not_accessed": True,
        "no_private_queue_published": True,
        "public_target_list_census_1126_and_557_verified": True,
        "pairwise_disjoint_15_pairs_verified": True,
        "s19_85_of_85_numerical_closure_verified": True,
        "s19_2633_distinct_primes_and_orders_verified": True,
        "s19_6081_occurrences_6328_exponents_max_val_6": True,
        "s19_worst_194447_194796_verified": True,
        "s19_w80_gmp_85_exact_match_cross_checked": True,
        "ge100_557_of_557_mass_ge1_verified": True,
        "ge100_49240_occurrences_10157_prime_order_pairs_verified": True,
        "ge100_distinct_order_values_e_computed": True,
        "ge100_census_sha256_matched_w81_triage_and_peer": True,
        "w82_pilot_3_exclusions_and_554_remaining_verified": True,
        "historical_provenance_obligations_separated_from_numerical_closure": True,
    }

    result = {
        "wave": 83,
        "track": "T07",
        "status": "PASS",
        "skipped": [],
        "errors": [],
        "elapsed_ms": elapsed_ms,
        "hygiene": hygiene,
        "script_sha256": hashlib.sha256(script_path.read_bytes()).hexdigest(),
        "public_target_list_census": {
            "in95_100_counts_by_shard": in95_counts,
            "ge100_counts_by_shard": ge100_counts,
            "total_in95_100_ids": public_in95_ids,
            "total_ge100_ids": public_ge100_ids,
            "total_distinct_public_ids": public_distinct_ids,
            "pairwise_intersections_checked": pair_count,
        },
        "s19_exact_closure": s19,
        "ge100_census": ge100,
        "issue3_provenance_boundary": issue3_boundary,
        "historical_s19_originals_missing": HISTORICAL_S19_ORIGINALS_MISSING,
        "historical_s18_delta_rows_unresolved": HISTORICAL_S18_DELTA_ROWS_UNRESOLVED,
        "public_ge100_remaining_outside_w82_pilot": 554,
        "governance": governance,
        "default_branch_head": governance["default_branch_head"],
        "pr_2_status": governance["pr_2_status"],
        "issue_3_status": governance["issue_3_status"],
        "issue_4_status": governance["issue_4_status"],
        "erdos_203_status": governance["erdos_203_status"],
        "private_w62_688_accessed": False,
        "no_private_queue_published": True,
        "checks": checks,
    }

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    sys.stdout.write(json.dumps(result, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
