# Independent council: Wave 76 tail and M6

**GO for the scoped tail lemma and extended exact arithmetic on the review branch only; HOLD global.** I checked the proof, source and original/specialist logs, then independently replayed all 192 low-order GCD factor products, per-factor trial primality, literal LCM of separately determined orders, primitive factors, and all width256 capacities using `tail_check.py`. Unlike the original quotient-prime stripping and the specialist saturated-product approach, this implementation enumerates every proper divisor of the order and strips directly via modular powers modulo the current gcd; it therefore provides a separate cross-check. All six width256 cardinalities and exact rational strict margins match, including all 192 low orders. Run with the pinned Wave72 certificate and w=256.

| q | Original W76 w128 | Independent width256 |
|--:|--:|--:|
| 5 | 511 | 930 |
| 7 | 819 | 1499 |
| 11 | 1495 | 2720 |
| 13 | 2132 | 3572 |
| 17 | 2686 | 4684 |
| 19 | 3018 | 5283 |

The exact strict margins are recorded in `tail_check.log` and agree with the specialist independent output.

Proof conditions: if p divides G(e)=gcd(2^e−1,3^e−1), p is odd and not 3; its exact joint order d divides e, d<e iff some prime r|e has d|e/r. Stripping all p-adic valuations belonging to these proper orders retains exactly the exact-order primes; not merely cyclotomic factors. For fixed e every distinct p is 1 mod lcm(2,e); sorting all progression primes gives a lower bound on the product of c actual order-e primes. Since their product divides the primitive GCD, the largest c satisfying the product bound is a valid upper multiplicity capacity. The exact low-order products cover all e=Qk<X, not a finite prime cutoff. Above that threshold, including hypothetical primes of all slopes conservatively and inserting unlimited tail slots of weight 1/(t+w) bounds the mass of any fixed-size selected distinct-prime set. The strict deficit at K−1 relative to q−1 matters only in the previously established pure depth≥2 G1/G2 escape-charge model. This proves no smaller cardinality in that model, neither existence nor universal impossibility. No global monotonic-divergence assertion is justified by two or three widths.

M6: independently recomputed the width8 q=13 capacity expression. At K=769 the abstract cap-attaining multiset is [2,42,47] + 8[60] + 3[66] + 2[64] + 753[67]. Its exact mass is 465312669/38795680; naïve subtraction of 5(1/59−1/60)=1/708 is strictly smaller. It satisfies the three explicitly selected requirements for (2²,3,5), and even maximal 2^6 count=2, but fails full top-layer multiplicities for r=7 (1<7), r=11 (3<11), r=47 (1<47). It demonstrates overlap only within this specific relaxation, not validity of all cofactor constraints or approximation of a real-prime set. The true combined cap/cofactor optimizer for B5 remains open; independently review any generalized claim.

Gate concern remains: logs are good for this artifact, but new reported bounds and exact margins are not keyed mandatory semantic comparisons in original gate. Retain PR #2 draft and Issues #3/#4 open.
