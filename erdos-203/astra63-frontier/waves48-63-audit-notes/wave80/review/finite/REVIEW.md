# Wave 80 T07/T09 independent finite/certificate review

Pinned base 44bd926ac607c66503de672eedaa36e86324b3a2. All work uses public S19 inputs and previously published certificates only. No private W62 queue inspected, reconstructed or published.

## Actual replays (not mock)
- `ERDOS_REPO_DIR=/tmp/repo_w80 python3 -B -O w80_t07_s19_prime_census_and_provenance.py`: PASS, exit 0, 187 ms recorded; 85/85 periods, 6,045 known + 36 residual prime occurrences, 2,633 distinct, 6,328 total valuation, maximum 6, worst charge 194447/194796 at L=10713780, positive margin 349/194796. Outputs t07.json.
- `ERDOS_REPO_DIR=/tmp/repo_w80 python3 -B -O w80_t09_scope_certs_and_provenance.py`: PASS, exit 0; 301 prior pins, 73 review manifest entries, 45 factors rows, 90 distinct primes, 79 <64-bit, 11 Pocklington, 100 recursive nodes, 24 schema-negative controls. Outputs t09.json.
- `ERDOS_REPO_DIR=<pinned-checkout> python3 -B -O independent_prime_check.py`: PASS, independent SymPy deterministic primality checks for 64-bit leaves plus complete n−1 factorization and Lucas witness criterion for larger nodes. All 45/45 rows and 90 primes; 100 recursive nodes. Output independent-primes.json. For each divisor r prime of n, each q^e dividing n−1 divides r−1 by the witness order; since complete n−1 product is checked, n−1 divides r−1, implying r=n. This is stronger than merely calling probabilistic primality on large factors.

## Exactness
T07 establishes each product M divides G(L), with every p certified prime and every common order verified by prime-factor reduction; it compares M's bit length against pinned independent W78 GMP bit lengths. Since G has no prime divisor 2 or 3, proper quotient G/M is at least 5 and would strictly increase bit length, so equality is mathematically valid conditional on prior full-GCD bit length. T07 itself is a fast certificate replay, not fresh all85 GMP. The complementary standalone C++ equality checker, compare_gmp_products.cpp, compares full numeric gcd directly against certificate product, using no bit-length assumption.

## Remaining limits and governance
- Historical original 85 S19 artifacts are not reconstructed by this numerical certification. S18 unresolved count 678 and GE100 periods 182,183,192 remain outside S19. Issue #3 stays OPEN.
- T09 strict parser/closed-key certificate verification repairs previous metadata ambiguity. Its exact hashes bind published certificate contents to the prior pinned ledger; it does not itself recompute all 48 resultant rows. Do not claim a new independent all-row factorization from this fast replay.
- T09's manifest is checked bijectively against disk and verifies each listed file, but direct standalone invocation does not authenticate the review manifest itself; full outer 375-pin preflight supplies that binding. Hygiene and leak-pattern scans are limited heuristics, not proof of absence of every possible private content encoding. Git working copy runtime bytecode is ignored by T09; separate git ls-files check found zero tracked bytecode entries at this exact head.
- No issue closure/default merge is justified by these limited successes, and no statement of global Erdős #203 closure follows.

## Council peer check of T06 M6

Independently enumerate all nontrivial subsets of four reported atom sets. The exact inequality h(lcm(S)) >= sum(h(d)) holds strictly in 120/120, 11/11, 247/247 and 26/26 cases respectively (cut 91 unfiltered/primitive, cut 123 unfiltered/primitive). Reproduce `python3 -B -O council_m6.py`; minimum positive gaps in council-m6.json.

Peer check of M6 independent extension: if d=p^a is the greatest p-power present among selected low entries, the maximal global p-power has exponent >=a; thus the global cofactor rule demands >=p entries divisible by d. Subtracting known low entries forces a tail demand. Distinct-prime atoms, exact subset superadditivity, and enumerating all low count choices avoid double debit. The reported primitive W64 bound K>=1412 is valid within this necessary abstract relaxation and inherited capped low list; actual-prime realizability and full B1–B5 are not established. W32 sharpness 1035 likewise remains purely abstract.

## Completed independent exact integer GCD replay
The standalone GMP comparison completed exit 0, 85/85 numeric product equalities, 0 mismatches, elapsed wall 247.261 s (concurrent workload). This checks complete integers independently of pinned bit lengths. `gmp-product-equality.tsv` is the full per-period log, including bit length. Reproduce:

```sh
g++ -std=c++17 -O3 -Wall -Wextra compare_gmp_products.cpp -lgmpxx -lgmp -o /tmp/compare_gmp_products
python3 -B -c 'import json,sys; print("\n".join(str(r["L"])+" "+r["product"] for r in json.load(open(sys.argv[1]))["rows"]))' "$REPO/erdos-203/astra63-frontier/waves48-63-audit-notes/wave79/review/finite/exact_support_certificate.json" | /tmp/compare_gmp_products
```

The input product is already tied to its complete certified distinct prime-power list by T07; this equality replay confirms that no other unaccounted factors can exist in these 85 GCDs.
