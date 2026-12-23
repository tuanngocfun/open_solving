# Independent GCD-direction council: PASS

Scope: finite pure periodic covers only, fixed order universe L, or specified maximal q-depth M and finite cofactor bound B. No bound on prime size or index. No hybrid exclusion, general finite-cover exclusion, or Erdős #203 solution.

Independent standard-library-only script uses Python integer gcd of actual powers (no GMP batch or original producer imports). Removes prime supports shared with G_(e/r) for each prime r|e, which is equivalent to all proper divisor supports: each proper divisor d of e divides at least one e/r. Repeated division is necessary to strip all valuations. Computes q+1 projective buckets using shortest integer relations (a,b) with a+t b=0 mod q, rather than the producer's direct modular power test. These relations are nonzero mod q; in the q-torsion subgroup of a genuine order-e prime the relation vanishes precisely for that normal. Every prime belongs exactly one bucket; all bucket prime factors removed repeatedly until cofactor 1. Binary search for integer log base e+1 is a distinct-prime count upper bound. Counts can in principle vary with choice of relation because p-adic valuations may vary; all relevant counts in this run agree exactly.

Independent repeated multiplication of homogeneous linear factors yields the no-cover certificate instead of producer binomial convolution. All layer histograms match exactly; all 18 steps (7+6+5) independently obstruct coverage and leave empty order universe:
* L=72072: 36 orders, max e 36036;
* L=330330: 30 orders, max e 330330;
* L=510510: 34 orders, max e 102102.

On each peeling step choose K=lcm of remaining order types, not the original fixed universe L (important after removing all maximal q-depth rows). The fibre is c+(K/q)Z² mod K. For each maximal q-depth row, image on this fibre is a cyclic group of prime order q, hence its covering condition is empty or an affine line. The normal equals that from the primitive q-projection since K/e is a unit mod q. A lower-depth row is constant. Enlarging the real maximal layer to the capacity histogram by adding dummy lines of arbitrary offsets only increases coverage; noncovering enlarged histogram implies maximal rows can be removed, because any fibre not hit by the lower rows would otherwise be covered. Repeating leaves empty and proves impossibility. Direction and Jamison conditions are valid with actual histogram D (for missing direction), not a universal 2q−1; count needs N<q.

All 13 maximal-depth thresholds and immediate first failure of tested criteria agree. M=1: q=11,13,37,41,43,47 respectively B=91,119,419,438,491,571, next B first failure. M=2: q=5,7,11,13,17 respectively B=41,59,111,131,183, next B first failure; q=19,23 both B≥260 (scan limited). First failure is not an existence result.

## Sparse infinite-family theorem

PASS. If order universe dividing L0 cannot cover, odd prime q∤L0 with q²≥3*2^(L0−1) implies no cover for qL0. Each candidate prime p>3 with q|e|qL0 has p≡1 mod 2q. If q distinct candidates existed, sorted positive h in p=1+2qh satisfy h_i≥i, so product p>(2q)^q q!. Since log(q!)≥integral_1^q log x dx = q log q−q+1, and exp(1)<3, q!>(q/3)^q. Thus product p>(2q²/3)^q≥2^(qL0), contradicting divisibility by 2^(qL0)−1. Fewer than q rows can cover each q² fibre in at most q points each, so cannot cover a fibre not hit by lower-depth rows. Deletion preserves cover, contradiction with L0. Odd q is essential to congruence 1 mod 2q; q∤L0 ensures fresh depth 1. Distinctness essential (one prime row per prime in model). Iterate by repeatedly updating L0 (extremely rapid growth); threshold not an established necessary condition, only a sufficient exclusion condition for these periods. Examples L0=6 q≥11 and L0=12 q≥79 meet stated threshold. No general bound on all squarefree periods and no novelty claim.

Replay: python3 -B -O independent.py. No bare asserts. All results in replay.log.
