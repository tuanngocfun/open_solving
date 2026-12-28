# Wave 73 low-order and fiber audit

**Verdict: scoped arithmetic PASS, original summary gate not sufficient, global HOLD.**

Independent replay freshly verifies the 192 exact GCD factorizations, trial primality of every factor, exact joint orders by divisor reductions, unique G1/G2 slopes, and six exact cutoff-free bounded-cardinality charges. From the regenerated 50M census stream, all six K1 fractions, Kinf and odd floors/ceilings (including corrected q=5 odd floor), counts, and dual gap floors agree. This does not bound primes beyond the census except where verified low-order/cardinality argument applies.

## q=13 strict improvement

Let Q=169 and k=e_p/Q. The pinned certificate proves that among G1/G2 primes all k<59 possibilities are p=4057 with k=2, p=28393 with k=42, and p=15887 with k=47; no other such low orders exist, for primes of any magnitude.

For a cover of the full escape fiber solely with depth-two-or-greater G1/G2 primes, the uniform escape-set dual requires total charge at least q-1=12. Assume an inclusion-minimal cover of this escape fiber in the restricted family with at most 679 primes. A cover that is not inclusion-minimal can be reduced before applying the argument. Cofactor peeling applies at any prime r not equal to q because the top-digit variation fixes the projected escape point.

* If 15887 is absent, the upper bound is 1/2+1/42+677/59 = 14866/1239 <12.
* If 15887 is present, choose r=47; the top-digit cofactor argument forces at least 47 primes reaching maximal valuation of 47 among the chosen orders. Even if the maximum is higher than the valuation of 15887, at least 46 other primes must have k divisible by 47. Neither of the other two low-order primes is divisible by 47. All these other primes have k≥94 since 47<59 and the low-order list is exhaustive. The upper bound is 1/2+1/42+1/47+46/94+630/59 = 682049/58233 <12.

Thus no such cover with at most 679 distinct primes exists, and the new lower cardinality bound 680 is justified. The condition remains pure depth-two-or-greater G1/G2 covering of the residual escape set, not mixed-depth covering and not Erdős #203 closure.

## q=11 CRT component example

The full low-order ANY_DEPTH2 list has residual moduli [2,6,10,11,12,12]. Partition into [2,6,10,12,12] and [11]. Their LCMs are coprime; conditioned on a fixed projected base point, CRT makes the corresponding residual coordinate blocks independent. Union bound within each block gives a component charge of 14/15 and 1/11 respectively. The combined uncovered fraction is at least (1-14/15)(1-1/11)=2/33, although total union bound charge 169/165 exceeds 1. Incompatible projected intercepts only reduce coverage. This is an illustration for this finite set, not an unconditional bound on a larger pool.

## Original checker caveat

The submitted checker really invokes pinned 192-order script and verifies its successful return. However its summary check only enforces B<1 and monotonicity peeled >= baseline; it does not parse/bind those printed values, derive the 680 case split, verify the CRT example, or regenerate finite census sums. The independent checker beside this note supplies those arithmetic checks and compares with the regenerated hit stream. The cofactor and geometric assumptions have separate proof obligations.

Reproduce by passing the pinned Wave72 certificate and Wave73 summary to verify_w73_fiber.py; use --hits with the regenerated census output for optional live-census comparisons.

