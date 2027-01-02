# Wave 78 T07 independent finite audit — numerical PASS; historical provenance HOLD

**Base:** `4a97a66621d605f61afe2227a24a47e0d104b03d`. Only two already-public W64/W62 S19 in95 lists were read, pinned by the existing SHA-256 values. Raw lengths and unique counts were 191 and 106, W62 is a subset of W64, no duplicates, gap exactly 85 spanning 10668000 through 10813680. No private W62 688-period queue was accessed, reconstructed or published.

## Source replay and negative controls

The submitted T07 ran with `python3 -B -O ... --count 25`, exit 0 in 69,266 ms, and matched the claim: 25/25 periods, 5,188 divisor bins, 1,882 known prime occurrences, 11 residual bins/cap 11, worst L = 10690680 with exact upper charge 2666579/2672670, margin 6091/2672670. The boundary L = 10668000 has GCD bit length 957, 192 bins, 76 known primes, zero residuals and charge 5067787/5334000. The five negative tests (invalid count zero; count beyond 85; cutoff below 1000; pinned file altered by duplicate token with unchanged set; missing W62) all returned nonzero and no PASS stdout.

## New independently computed 85/85 public numerical closures

A separate C++17/GMP implementation computed full powers for every public period and independently sieved all primes through 22 million; it tested each prime directly against the full GCD, derived exact joint order from gcd(p−1,L) by prime-factor reduction, and removed all valuations globally. For unknown support, a Python checker partitions the globally stripped remainder in ascending minimal-order divisor bins (different from the submitted per-divisor stripping). Both implementations independently match all 25/25 original rows in GCD bit count, divisor bins, known prime count, qS/qR/qTot, margin and closure. The remaining **60 public periods** beyond the submitted 25 are also now numerically closed.

| Independent result | Value |
|---|---:|
| Public periods closed (strict charge < 1) | **85/85** |
| Original T07 rows cross-checked, discrepancies | 25/25, 0 |
| Divisor bins | 16,548 |
| Known prime occurrences (not unique across periods) | 6,045 |
| Residual bins / cap | 36 / 36 |
| Residual bin products certified prime by exhaustive trial division and exact order | 36/36 |
| Worst period | 10713780 |
| Worst exact total charge | 194447/194796 |
| Strict worst margin | 349/194796 |

Thus the charge in every one of the 85 cases also equals the sum over the **complete** distinct prime support (counting primes only once per period). The unknown-bin products in the direct C++ TSV are the residual before the second-stage check; the literal `UNRESOLVED` in that raw table means "not stripped by the 22M census alone," not a failure after the independent exact residual audit. The final verdict is in `independent-all85-charges.json` and `independent-all85-summary.json`; all residual products are explicitly proved prime by trial division, not assumed.

### Why the independent algorithm is sound

For a period L, the finite-model eligible primes are precisely the prime divisors of G = gcd(2^L−1,3^L−1), necessarily coprime to 6. The simultaneous order e is the least positive exponent making both powers 1, so e divides L and p−1, hence e divides gcd(p−1,L). It is recovered by prime-factor division; every successful division retains both modular identities. The sieve enumerates all primes at most the cutoff. Removing each discovered prime to exhaustion retains no known support in the residual H.

For each divisor e of L in increasing order, gcd(H,2^e−1,3^e−1) identifies support of primes with simultaneous order dividing e. Any such prime of proper smaller order was already removed, so every newly identified prime has exact order e. Repeated gcd stripping transfers its entire prime-power support into the current bin product; all products multiply back to the original H. Every unknown prime is greater than 22 million and congruent to 1 modulo lcm(2,e). For k distinct primes, their actual product divides the bin product and is at least the product of the first k integers of this progression above cutoff. Consequently the latter minimum product is at most the bin product (it need not divide it). This gives a rigorous conservative cap. Here all 36 products independently pass trial division and exact order, so each cap is attained by one prime. No uncounted prime support remains.

The arithmetic union bound is under the original finite periodic model: at most one coset of density 1/e per eligible prime. Every sum is strictly less than one; no inherited geometric saving or overlap is used.

## Governance: HOLD

The **numerical public-gap closure** is new evidence, not recovery of the original historical certificate records. The missing historical original-artifact gap still contains 85 records, and other S18, S17, S19 provenance/replay obligations from prior reviews remain outside the scope of this calculation. Issue #3 stays OPEN and PR #2 stays draft/HOLD. No assertion about infinite/global coverage or unrestricted Erdős #203 follows.

## Reproduce

From a pinned clean checkout set `ERDOS_REPO_DIR` and `PKG` (the extracted Wave78 source). The following commands were actually exercised (the independent C++ run was partitioned into four disjoint batches; the command below reproduces the complete sorted output in one run).

```sh
ERDOS_REPO_DIR="$ERDOS_REPO_DIR" python3 -B -O "$PKG/w78_t07_s19_public_batch_gmp.py" --count 25 > t07-live.json
python3 -B -O negative_tests.py "$PKG/w78_t07_s19_public_batch_gmp.py" "$ERDOS_REPO_DIR"
g++ -std=c++17 -O2 -Wall -Wextra -Werror independent_public_gap.cpp -lgmpxx -lgmp -o /tmp/independent_public_gap
/tmp/independent_public_gap $(python3 -B -O public_gap_keys.py "$ERDOS_REPO_DIR") > independent-all85.tsv
python3 -B -O verify_independent_charges.py independent-all85.tsv > independent-all85-charges.json
python3 -B -O audit_full_results.py "$ERDOS_REPO_DIR" t07-live.json independent-all85-charges.json > independent-all85-summary.json
```

The C++ sieve uses 64-bit unsigned arithmetic on the tested amd64 Linux platform. The full GCD is exact GMP, not integer floor or logarithmic arithmetic, and all charges use exact rational arithmetic.
