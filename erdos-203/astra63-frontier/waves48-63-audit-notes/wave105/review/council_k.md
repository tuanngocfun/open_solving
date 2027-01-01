# Council — cutoff-free upper envelope and independent K premise

**Vote: RELEASE** the independently replayed finite-grid conditional thresholds. **HOLD** the stock standalone proof classification, unrestricted cardinality premise and PR #2. The two gates are mathematically distinct.

## Upper envelope proof and unavoidable limitation

Fix the 2,000-point rectangle S, complete base support P_L, center set C={5,7,11,13}, and one residue choice at each center. Let T be the remaining points and w_p(T) the greatest size of any p-fibre intersected with T. If T is nonempty, every prime p outside the complete collision-factor census H has w_p(T)=1, because a collision would force p to divide a nonzero normalized difference between two distinct grid values. For T empty all residual weights are zero.

For an admissible set E of at most K distinct outside-base primes exceeding the stated lower cutoff, the union of all base and external fibres on S is bounded above by the exact center union plus the sum of noncenter base maxima plus K and the K largest eligible positive excess values w_p(T)-1 on H. Maximization over all 5,005 center assignments makes this universal over all phases. It is a relaxation (overlap can be counted twice). Strict B(K)<2,000 is a sufficient finite-grid exclusion; B(K+1)>=2,000 is not a witness of a cover.

The exhaustive replay establishes the four cutoff-free thresholds 46,74,62,74 and the corresponding boundary pairs (1996,2001), (1999,2003), (1998,2003), (1996,2000). This is **conditional**, not an unconditional proof of any K bound.

In fact, no unrestricted cardinality ceiling can be inferred from the finite rectangle and heavy census alone. Infinitely many primes lie outside the finite sets P_L and H and above any fixed lower cutoff. Pick a distinct such prime for each uncovered grid point, prescribe its one-point residue, and apply CRT to make these congruences compatible with the same multiplier. This supplies a finite-grid cover, not a global cover on all exponents. The singleton tail is therefore an essential mathematical issue, not just an implementation nuisance. Also, any existing finite full cover (if one exists) could be augmented by arbitrary redundant primes; a universal K cap would need a precisely justified minimal or otherwise restricted support property. The density union bound ordinarily yields a **lower** bound on needed reciprocal-order mass, not an upper bound on K.

## New scoped combination: exact order cap 300 implies the needed budget

I independently factored each exact gcd(2^e-1,3^e-1) for e=1..300 by trial division and checked the joint order of every prime by direct modular iteration. This yields the same global 82 primes as Track 6. Restrict the external set to primes p not in P_L with p>q_min and exact joint order e_p<=300. Membership in P_L is equivalent to e_p dividing L, so the admissible external populations are exactly:

| L | strict q_min | max outside-base count | independent cutoff-free Kmax |
|---:|---:|---:|---:|
|10004400|1000|1|46|
|10208880|1000|2|74|
|10462320|500|8|62|
|10462320|1000|2|74|

Reproducible `python3 -BO council_k_check.py` emits the complete external lists in `council_k_check.json`. This closes the K premise **only for this explicit bounded-external-order family**: no cover can come from P_L together with those allowed external primes, even when base primes have larger orders. It is not a new canonical period exclusion, because the three base periods are already ratified, nor a statement about arbitrary outside-base prime orders or external primes below the specified cutoff.

## Priority and stopping criteria

1. Bind and implement the independent K proof with quantified support domain; the bounded-order example above is a clean positive acceptance case. Also require complete exact GCD support, prior factor-ledger proof and exhaustive state replay in the production receipt.
2. For unrestricted progress avoid trying to derive K<=46/etc merely from the 5M census or collision excess. Aim for a certified exact upper bound on the **tail covering mass conditioned on the residual**, using exact reciprocal joint orders and CRT-primary independence/peeling, or a structural theorem ruling out the external support family. Justify every induction/peeling reduction even when prime orders overlap; quantify over all finite cover supports, not just a sampled prime list.
3. Increment the global outside-base order cap (rather than the prime cutoff) only with complete gcd factorization/proven primality. This determines the largest scoped order family that fits each K budget. It remains finite evidence, not the unrestricted tail result.
4. Do not treat an order-tail density sum >1 as evidence of a cover, nor a finite cutoff as a bound on the number of primes outside it. A new unconditional exclusion needs a separate valid threshold argument over every admissible prime/support.

The exact replay supports specific numerical results only. Issue #3 (historical authentication) and #4 (global/realization gap) remain OPEN.
