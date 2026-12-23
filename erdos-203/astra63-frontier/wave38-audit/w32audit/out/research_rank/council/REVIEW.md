# Independent council: factorization-free finite period universe

**Verdict: PASS**, as a proof method for prescribed finite L. **Novelty caution:** the two period exclusions L=60060 and 90090 already follow from the previously established order-35000 exclusion, since in each case the largest e|L with nonempty exact-order prime support is 30030. The independent geometric certificates are therefore alternative proofs, not stronger numerical exclusions.

## Mathematical scope
For a pure cover by lattice cosets, a row p has joint order e=|<2,3> mod p|, so any cover whose actual order lcm divides L has e|L. For p>3, p divides G_e=gcd(2^e−1,3^e−1) iff the joint order divides e. Removing every prime factor that divides G_d for a proper divisor d|e strips precisely all lower orders, leaving support containing every prime of exact joint order e (multiplicity immaterial). In particular p≥e+1. This argument allows all primes and indices, but fixes the finite divisor set of L.

For q|e and a=2^(e/q), b=3^(e/q) mod p, a,b belong to the cyclic order-q subgroup and not both are 1. If a≠1, b=a^t uniquely for t mod q gives normal (1,t); otherwise b≠1 gives (0,1). Thus a modular GCD bucket contains exactly the prime support assigned to that normal. Both the direct GCD and the full primary support recovered by repeated GCD division upper-bound the count by floor log base e+1. Filling each layer to its directional capacities only enlarges the space of possible line families; a universal no-cover certificate for that enlarged multiset remains valid for all subfamilies.

Fix all other prime-power coordinates of the current lcm and all but the final q-adic digit in each exponent coordinate. Every row of smaller q-adic depth is constant across the last F_q^2 fibre; a maximal-depth row meets it in one affine line or is empty. If the enlarged maximal-depth histogram cannot cover F_q^2, every fibre of a purported cover must already be covered by some lower-depth constant row. Deleting all maximal-depth orders therefore preserves any hypothetical cover. Iteration until the entire universe is empty contradicts existence. The proof applies to pure finite covers only, not hybrid algebraic cells, and does not itself solve Erdős #203.

## Independent replay
The verifier uses sqrt-based divisor enumeration, all proper divisors rather than e/r, direct modular-power normal buckets (not the short-vector relation), and grouped binomial products (not rowwise multiplication). It independently tested two bucket conventions: gcd itself and the full prime-power support recovered from primitive support. Each convention exactly reproduced all recorded layers, histograms, and witnesses.

| L | Initial genuine order types | Remaining types | First witness |
|---:|---:|---:|---|
|60060|36|0|q=11, $[X^8Y^{10}]=9\pmod{11}$|
|90090|31|0|q=11, N=14,D=8, Jamison inequality|

Replay: `python3 -B -O independent_lcm.py` (from this directory). The nonempty cores in larger sampled periods are failure to certify, not positive cover witnesses. No global numerical budget subtraction or novelty assertion beyond the factorization-free proof approach.
