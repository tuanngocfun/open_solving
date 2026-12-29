#!/usr/bin/env python3
"""Wave 81 Track 7: S19 85/85 Exact Verification & Public Provenance Boundary.

Fail-closed, AST 0/0/0 (0 floats, 0 assert, 0 ast.Div).
Reads ONLY public pinned inputs under ERDOS_REPO_DIR (default /tmp/repo_w80).
Never accesses, reconstructs, or publishes the private W62 688-period queue.
"""

import ast
import collections
import fractions
import hashlib
import itertools
import json
import math
import os
import pathlib
import sys
import time

EXPECTED_W62_S19_SHA256 = "668b1e51489f8ddb5521cf6abeb621d38b511b3afc4ed3e3f26a3d53cb4243b8"
EXPECTED_W78_CHARGES_SHA256 = "f6dc899d7ccd41184994dc0dfe785194d7c15876c1f16c3298b31a19df3fe11c"
EXPECTED_W79_CENSUS_TSV_SHA256 = "731217e4484bdc14545513da45020a78d7ddcb2b45b6207bd301e8ca31537d99"
EXPECTED_W79_CERT_SHA256 = "b718c56631c939bb90a1dacd72fd4cccb61227a818d0f2f07138e838fa73d7b2"
EXPECTED_W80_GMP_TSV_SHA256 = "6bea81dc00152fea7fc119cccbe8ac7a4dc0a8d6c9efc37e1f852d3c73ea4fd8"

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

PRIME_CUTOFF = 22000000


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check_ast_zero_zero_zero(script_path):
    source = script_path.read_text(encoding="utf-8")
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
    return True


def read_pinned_bytes(path, expected_sha256, label):
    require(path.is_file(), f"Missing pinned file {label}: {path}")
    raw = path.read_bytes()
    actual = hashlib.sha256(raw).hexdigest()
    require(actual == expected_sha256, f"SHA-256 mismatch for {label}: {actual} != {expected_sha256}")
    return raw


def load_public_period_set(path, expected_sha256, expected_count, label):
    raw = read_pinned_bytes(path, expected_sha256, label)
    vals = [int(tok) for tok in raw.split()]
    require(vals == sorted(set(vals)), f"List not strictly sorted/unique for {label}")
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


def main():
    t0 = time.monotonic_ns()
    script_path = pathlib.Path(__file__).resolve()
    ast_ok = check_ast_zero_zero_zero(script_path)

    repo_dir = pathlib.Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w80"))
    require(repo_dir.is_dir(), f"Repo directory not found: {repo_dir}")

    base = repo_dir.joinpath("erdos-203", "astra63-frontier", "waves48-63-audit-notes")
    pub_w64_dir = base.joinpath("wave67", "provenance-w64", "selected", "wave_64", "w64_s3", "replay_inputs")
    pub_w62_s19_path = base.joinpath(
        "wave67", "provenance-w64", "selected", "wave_62", "w62_s5_dir2_s19", "s19_in95_100.txt"
    )
    w78_finite = base.joinpath("wave78", "review", "finite")
    w79_finite = base.joinpath("wave79", "review", "finite")
    w80_finite = base.joinpath("wave80", "review", "finite")

    # 1. Independently verify the 6 public target lists from council/PROVENANCE.md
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

    # 2. Load public S19 gap (85 periods)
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

    # 3. Load and verify pinned W78/W79/W80 finite artifacts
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
        "W80 council gmp-product-equality.tsv",
    )

    w80_gmp_map = {}
    for line in w80_gmp_raw.decode("utf-8").splitlines():
        parts = line.split("\t")
        require(len(parts) == 3, f"Malformed GMP TSV line: {line}")
        l_val = int(parts[0])
        g_bits = int(parts[1])
        verdict = parts[2]
        require(l_val in period_set and l_val not in w80_gmp_map, f"Duplicate/unexpected L in GMP TSV: {l_val}")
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

    prime_cache = {}
    order_factor_cache = {}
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

    distinct_primes = len(prime_cache)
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

    provenance_boundary_ledger = {
        "numerically_closed_public_s19_gap": {
            "periods_closed": 85,
            "periods_total": 85,
            "public_gap_range": [10668000, 10813680],
            "w64_public_count": 191,
            "w62_public_count": 106,
            "council_gmp_exact_match_count": len(w80_gmp_map),
            "status": "NUMERICALLY_CLOSED_EXACT_RATIONAL_LT_1_AND_GMP_MATCH",
        },
        "public_target_list_census": {
            "in95_100_counts_by_shard": in95_counts,
            "ge100_counts_by_shard": ge100_counts,
            "total_in95_100_ids": public_in95_ids,
            "total_ge100_ids": public_ge100_ids,
            "total_distinct_public_ids": public_distinct_ids,
            "pairwise_intersections_checked": pair_count,
            "note_182_183_192": "182, 183, and 192 are shard counts (S18=182, S17=183, S19=192), NOT period IDs",
        },
        "missing_original_historical_s19_artifacts": {
            "count": 85,
            "status": "MISSING_HISTORICAL_ORIGINALS",
            "closes_issue_3": False,
        },
        "unresolved_s18_delta": {
            "s18_unresolved_count": 678,
            "status": "OUTSIDE_S19_AUDIT_UNRESOLVED",
        },
        "private_w62_688_queue": {
            "queue_size": 688,
            "accessed": 0,
            "reconstructed": False,
            "published": False,
            "status": "UNTOUCHED_PRIVATE",
        },
    }

    elapsed_ms = (time.monotonic_ns() - t0) // 1000000
    result = {
        "track": "T07",
        "status": "PASS",
        "skipped": [],
        "errors": [],
        "periods_closed": 85,
        "known_prime_occurrences": known_occurrences,
        "residual_prime_occurrences": residual_occurrences,
        "prime_occurrences": total_occurrences,
        "distinct_primes": distinct_primes,
        "sum_of_exponents": total_valuation_exp,
        "max_valuation": max_valuation,
        "worst_period": worst_period,
        "worst_qtot": str(worst_qtot),
        "worst_margin": str(actual_worst_margin),
        "public_distinct_ids": public_distinct_ids,
        "public_ge100_ids": public_ge100_ids,
        "private_w62_688_accessed": False,
        "issue_3": "OPEN",
        "elapsed_ms": elapsed_ms,
        "provenance_boundary_ledger": provenance_boundary_ledger,
        "checks": {
            "ast_0_0_0": ast_ok,
            "public_inputs_sha256_verified": True,
            "all_85_prime_power_products_verified": True,
            "all_2633_distinct_primes_and_orders_verified": True,
            "sum_of_exponents_6328_verified": True,
            "max_valuation_6_verified": True,
            "worst_194447_194796_matched": True,
            "council_gmp_85_exact_match_cross_checked": True,
            "public_target_list_census_1126_and_557_verified": True,
            "pairwise_disjoint_15_pairs_verified": True,
            "no_private_queue_accessed": True,
            "issue_3_provenance_boundary_explicit": True,
            "issue_3_remains_open": True,
        },
    }
    sys.stdout.write(json.dumps(result, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
