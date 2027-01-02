# W84 T01 independent audit — pure finite-period only

Baseline pinned to PR head `9bc26314f58b79f950fc30ef8277b8be8708ad64`. The 13 earlier direct GCDs in the W83 independently checked repository are consumed as pinned evidence, not claimed newly recomputed by this particular alternate script. W84 new candidates and the two max-weight-screen promotions are computed by a fresh direct C/GMP implementation (without the source's explicit modular pre-reduction). The independent alternate Eratosthenes + order-of-2/order-of-3 census uses the previously published alternate implementation. Its output is matched to the expected exact 22M census hash; the Python verifier verifies joint orders, all prime factors and valuations and disjoint pair selection. The 248-screen alternate uses top-down recursion on a tuple of remaining positions and reconstructs witnesses (source uses iterative bitmask DP without storing witnesses); edge eligibility uses discrete logs and integer lattice index rather than source's quotient-cyclic enumeration.

## Fail-closed proof
For the present finite periods (L<22,000,000), omitted primes (p>22,000,000) are coprime to (L), and LTE ensures that at all divisors (d|L) containing the exact joint order (e_p), (v_p(\gcd(2^d-1,3^d-1))) equals its valuation at (e_p). Thus ascending divisor order bins reconstruct the residual exactly with each support prime in its unique exact-order bin; no hidden extra valuation from a later divisor. This argument relies on (p>L); a generalized version with larger periods would need explicit treatment of (p|L).

A distinct omitted prime with order (d) must be (1\bmod\operatorname{lcm}(d,2)). If the bin integer is (B), at least the product of the first (c) integers in that progression strictly above the sieve limit must fit into (B) if (c) distinct primes are present. Thus AP cap is a rigorous count bound without primality testing. Combining an exact count of certified factors and an AP cap for the remaining uncertified product is conservative (overlap could only count too many). It never assumes probable primality. The source field `exact_bound` should be called a certified upper bound when an uncertified bin remains, not an exact mass. Current 23 reported finite exclusions are all factored or residual one.

Local extra tests exercised actual source helper with six factor cases (including large (2^{61}-1) which remains uncertified and one repeated certified factor) and 800 exact AP-cap boundary checks, all PASS. Full product equality of helper outputs independently checked. For generalized use add an explicit factorization multiplication equality check before assigning bin-tail credit; current algorithm preserves product by construction and current independent audit checks it.

## Report interface vs math
The source selects fixed candidates from W83 ranking but does not itself rerank; the independent implementation checks exact positions 11–20. Gate T01 now validates batch10 tuple and strict AP bounds, but it does not independently bind prior IDs and exact bounds to the pinned certificate ledger or recompute GCD digest, factor values, summed masses, disjoint matching witness or actual promoted IDs/margins. These are report-level limitations, not evidence of a false result on this particular input. Independent calculations are required separately.

All exclusions refer strictly to pure fixed-period systems; no global CRT argument or historical unresolved count subtraction is implied.

## Executed alternate results

Fresh separate census regenerated 49,240 rows over 557 distinct public IDs and matched SHA-256 `fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d`; all exact joint orders checked. Prior 13 match W83 pinned exact GCD values and fractions. Fresh direct GMP on ten new + both promoted periods completed (12/12), and independent Eratosthenes stripping on the 12 fresh GCDs, exact factor/product and order checks, conservative AP packing bounds and explicit matchings all passed.

| L | Full upper bound | Residual after stripping |
|---:|---:|---:|
| 10879920 | 17936057/18921600 | 1 |
| 10068480 | 429488657/453081600 | 40273921 |
| 10044000 | 19042493/20088000 | 1 |
| 10728900 | 45774341/48280050 | 1 |
| 10350000 | 706644727/745200000 | 1 |
| 10838880 | 61672031/65033280 | 1 |
| 10174500 | 86841113/91570500 | 40698001 |
| 10532160 | 59942573/63192960 | 60852481 |
| 10592400 | 120595459/127108800 | 1 |
| 10627200 | 37357/39360 | 201916801 |

All four residual primes are trial-division certified and the exact-order AP cap is one in each nonempty bin. All strict bounds and full prime-power products agree exactly. The independent 248-target matching screen finds the same two promotions and includes explicit disjoint matching witnesses.

## New result beyond the submitted Wave 84 package

Fresh full direct GCDs of both promoted periods (not just known-only screening) have **residual exactly 1** after stripping the independently verified prime support. Entire factorization independently recomputed, all prime orders verified and all pair witnesses disjoint and compatible.

| L | GCD bits | Primes | Additive mass | Matching debit | Full bound |
|---:|---:|---:|---:|---:|---:|
| 10805760 | 959 | 82 | 11403013/10805760 | 8987/161280 | **2700221/2701440 < 1** |
| 10783080 | 722 | 63 | 1629593/1540440 | 23599/406560 | **474374611/474455520 < 1** |

This is **two additional rigorously excluded pure fixed periods** (not included in the submitted 23 counts). After independent peer confirmation, cumulative exact public ID union is 25/557 with 532 outside the pilot, including 286 positive greedy known-only margins. The historical issue ledger is unchanged without its separate exact ID join. The next ten ranked greedy candidates (unverified): 10726560, 10680120, 10698480, 10433280, 10756800, 10999800, 10522512, 10846800, 10555776, 10832400.

## Reproduction

Run from this directory, with CHECKOUT pinned at W83 and SOURCE the submitted W84 source:

```sh
gcc -O3 -Wall -Wextra ge100_full.c -lgmp -o /tmp/w84_full
g++ -O3 -std=c++17 -Wall -Wextra ge100_census.cpp -o /tmp/w84_census
/tmp/w84_full 10879920 10068480 10044000 10728900 10350000 10838880 10174500 10532160 10592400 10627200 10805760 10783080 > /tmp/w84_gcd.txt
python3 -B -O independent.py --repo CHECKOUT --census-bin /tmp/w84_census --gcd-file /tmp/w84_gcd.txt --out /tmp/w84_independent.json
python3 -B -O targeted.py --gcd-file /tmp/w84_gcd.txt --out /tmp/w84_targeted.json
python3 -B -O failclosed_tests.py --source SOURCE/w84_t01_ge100_batch10_failclosed.py --out /tmp/w84_failclosed_tests.json
```

Issue #3 remains OPEN (historical census/provenance/replay unresolved), PR #2 HOLD. No private queue accessed; no external writes.
