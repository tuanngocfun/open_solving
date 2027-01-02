# Wave 81 independent T07/T09 review

Pinned checkout: d8b90c1ecadac036fc0fdc9e2e0626ac85fd5b8e.

## Actual execution: PASS

- `ERDOS_REPO_DIR=<checkout> python3 -B -O w81_t07_s19_exact_and_provenance.py`: exit 0, 1057 ms recorded. Public lists: 1126 distinct, 557 GE100, six individually sorted/unique, 15 pairwise disjoint. S19 public gap exactly 191 minus 106 = 85 periods. All 6081 prime occurrences (2633 distinct) and minimal common orders, 6328 valuations summed, max valuation 6, exact rational charges: worst 194447/194796 at L=10713780, margin 349/194796. All pinned W78/W79/W80 products/reports reconcile.
- `ERDOS_REPO_DIR=<checkout> python3 -B -O w81_t09_scope_certs_and_w80_manifest.py`: exit 0, 375 prior pins, 74/74 bijective W80 review manifest, 45 residual rows, 90 distinct certified primes (79 MR64 and 11 recursive Pocklington roots), 100 recursive nodes, 24 negative schema tests, no detected hygiene/leak errors.
- `independent_s19.py`: independent SymPy computation of both orders followed by LCM, valuation and divisibility checks on all 85 rows, exact rational arithmetic, direct census of public IDs: reproduced all counts and worst charge. Exit 0. Completeness is supported via W80 full integer-GCD replay (85/85) and equal bit lengths of the independently reconstructed dividing product. A proper quotient of G by the product is an integer with no prime factors 2 or 3, hence at least 5 and would strictly increase bit length. Pinned equality data are legitimate evidence, but the current fast T07 run is not another full GMP replay.
- Current independent numeric GMP sample: first, worst-charge, and last S19 periods, 3/3 full exact integer matches (957,557,600 bits respectively). See sample_gmp.tsv; all three freshly executed.
- Independently reran the prior W80 Lucas certificate implementation using SymPy deterministic 64-bit primality and full n−1 factoring witnesses: 45/45 rows, 90 distinct roots, 100 recursive nodes. The strict T09 metadata parser verifies canonical integers and closed node/row keys, and recursive witnesses prove primality: for every prime divisor r of n, every prime power q^e in n−1 divides r−1, hence n−1 divides r−1, giving r=n. The existing cert proves exact residual products conditional on the pinned upstream resultant ledger, not a fresh recomputation of every upstream resultant.

Replay independent evidence:
```sh
export ERDOS_REPO_DIR=/path/to/pinned/checkout
python3 -B -O independent_s19.py
python3 -B -O "$ERDOS_REPO_DIR/erdos-203/astra63-frontier/waves48-63-audit-notes/wave80/review/finite/independent_prime_check.py"
g++ -std=c++17 -O3 sample_gmp.cpp -lgmpxx -lgmp -o /tmp/sample_gmp
python3 -B -c 'import json,sys; print("\n".join(str(r["L"])+" "+r["product"] for r in json.load(open(sys.argv[1]))["rows"] if r["L"] in {10668000,10713780,10813680}))' "$ERDOS_REPO_DIR/erdos-203/astra63-frontier/waves48-63-audit-notes/wave79/review/finite/exact_support_certificate.json" | /tmp/sample_gmp
```

## Remaining boundaries

- T09's W80 manifest verification by itself binds current files to the current manifest, not the manifest to the original source: outer 450-pin preflight supplies independent binding. The hygiene and private-content scan is a heuristic/static check, not proof of non-access or absence of every private encoding. Current pinned Git checkout has zero tracked .pyc/.pyo/__pycache__ paths. Explicitly allowed source patterns and any zero-access JSON declarations should not be mistaken for a comprehensive provenance attestation.
- 85 S19 numerical certificates remain valid, but historical original artifacts are missing. 678 S18 delta remain unresolved, and the 557 public GE100 target IDs represent targets, not certified closed rows. The 182/183/192 values are per-shard counts, not identifiers.
- No private queue opened, reconstructed or published in these independent checks.
- **HOLD** merge and Issue #3 closure. A formal scope decision can narrow claims to verified public rows, or independently regenerate and pin all claimed public rows; historical provenance still requires original artifacts or an explicit revised claim. No result establishes global closure of Erdős #203.

## M6 peer check

Independent SymPy factorization of the explicit 1412-slot witness confirms all low caps, cardinality, and each maximum prime-power multiplicity, plus exact mass 8063663/671580 > 12 (surplus 4703/671580). Thus given the independently certified K>=1412 lower bound, 1412 is sharp in the specified abstract relaxation with capped low slots and unrestricted tail. The formula ignoring overlap alone cannot prove global feasibility; the explicit witness does so only in this abstraction. It does not enforce genuine prime support, additional tail caps, congruence compatibility, or cover realizability. Replay `ERDOS_REPO_DIR=<checkout> python3 -B -O m6_peer.py`.
