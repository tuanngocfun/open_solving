# Independent audit: integer-only Stage A

**Verdict: PASS for the stated finite pure-periodic exclusion subset, not for complete closure.**

## Mathematical review

1. If an odd prime has exact multiplicative order d for base 2, it divides the value of the d-th cyclotomic polynomial at 2. The identity expressing 2^d−1 as the product over divisors shows that no proper-divisor cyclotomic factor can contain this prime; no squarefree or exact-valuation assertion is needed. Distinct known and unknown primes of this order have a product dividing the cyclotomic value. Including the known prime 3 when its order is 2 tightens this bound without counting 3 as a joint-order covering prime.
2. The Mobius product formula separates the leading power 2^phi(d) and products of 1−2^(-j). Numerator factors are <=1. The denominator, a subset of factors, is bounded below by the full product: first three factors give 21/64, while the remaining product is at least 1−sum_{j>=4} 2^(-j)=7/8. Thus the denominator is >=147/512>1/4. The resulting strict cap Phi_d(2)<2^(phi(d)+2) is safe for every positive d.
3. An unknown prime p>P must be 1 modulo lcm(2,d). The j-th distinct prime is bounded below by p0+s*j, where p0 is the first progression integer strictly greater than P. Replacing primes by all progression integers only weakens the upper bound.
4. The normalized integer mantissa log table is a lower bound, checked for all 256 entries by exact bit length of n^256. For each progression block (sizes 1,1,2,4,...) the first member's log lower bound is a lower bound for all members, giving a monotone lower sum. The strict integer budget and greedy truncation therefore cannot undercount the possible unknown primes. The branch known>=total is impossible on an actual known product and hence harmless; can convert to a fatal invariant gate for greater diagnostic transparency.
5. The joint order of 2 and 3 is the lcm of the separate orders in the cyclic prime multiplicative group. If e_p divides L, the individual order d of 2 also divides L and 1/e_p <= 1/d. Summing distinct known joint orders and unknown individual-order capacities is conservative and does not count any known prime twice. Ceil scaled contributions are all upward; a strict value below S proves exclusion.
6. The linear SPF sieve, totient prime-factor sieve, modular order stripping, and divisor accumulation match these definitions. For N<=10,000,000, p^2<=4e14 and all modular products fit uint64. Because each cap charge >=Q, cap<=phi(d)+2<=d+2, so $\mathrm{cap}\cdot S\le1.0000002\cdot10^{19}<2^{64}$. Known count n_d<=d follows from product of distinct primes dividing 2^d−1, therefore known count times $S$ also fits. Each scaled term <=4S and the divisor sum has at most 2sqrt(N)+1<=6325 terms, safely below uint64. Multiplication $qp$ in the sieve guard uses long long, and index multiplication executes only for product<=P. N outside the documented input range is out of contract.

## Independent replay

- Recompiled the C++ source and ran N=7,000,000 in a separate directory. All 7 summary rows and every 541,202 unresolved row reproduced byte-for-byte; exact SHA-256 `7cddab5539365e0d167e0a2adccad03eed0114fe0572353efbf36cc37ec9c59b`.
- Independently computed all prime orders by iterating powers (not the supplied sieve/order-reduction algorithm), totients by a brute gcd sum, caps by explicitly charging one progression item at a time, and every period's divisor sum naively for N=1000 and 4096. All classifications, maxima, known sums and unresolved rows match. Verified direct cyclotomic integer products and that the (cap+1)-term AP product is beyond the actual cyclotomic value for d<=80. All 256 log-table entries reproduce exactly.
- N=7,000,000: 6,458,798 excluded and 541,202 unresolved. The last interval 6,000,001..7,000,000 has 914,347 excluded, 85,653 unresolved by this bound. Unresolved rows are not evidence of a covering system, and do not validate older full-interval closure claims.

## Commands

From this directory: `g++ -std=c++17 -O3 ../exact_stageA/exact_stageA.cpp -o verify_stagea && python3 -B -O verify_small.py`; then `(cd full && ../verify_stagea 7000000 > full.log)` and compare the resulting unresolved file with the supplied root output. `small.log`, `full/full.log`, and `full_sha256.txt` record the replay. The duplicate full output is omitted from this folder.
