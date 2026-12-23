# Independent tail/conditional-distortion council

**Verdict:** first-moment bound PASS for all prime sizes with index at most 2; replacement of a uniform conditional clipping cap by this first moment FAIL. This is an all-index≤2 mathematical witness, not evidence an unrestricted mean or pair-specific average estimate is impossible.

## Actual CRT fibre

Independently checked all 16 prime/order records (8 anchors, 6 stage-23 and 2 stage-29 target primes) by trial primality, e|(p-1), index at most 2, full subgroup exponent and all prime-divisor order reductions. L=lcm(e)=1632816; k=354960 is the true CRT lift k≡1 mod23, k≡0 mod L/23. The archived integer m has the stated residues. The direct map (i,j) -> (k i,k j) for i,j in F_23 (without using projected discrete-log code or inferred normal signs) yields:
- All eight anchor hit sets empty on the fibre, hence the anchor complement survives (and the prior 5/7 stage is empty in this witness).
- All six stage-23 sets contain the origin and contain 23 points. Every pair meets at exactly one point, yielding union 133.
- Both future q29 target projections have size 23; their common point is exactly (1,0), outside the stage-23 union. Fixing future 29 coordinate zero gives actual simultaneous hits; projected rank two is not merely an arbitrary test event.
- Conditional alpha=133/529 > 3/20. On the complement the pointwise density multiplier from BBMST clipping is 1/(1-3/20)=20/17. Thus no uniform replacement using an unconditional alpha_upper<3/20 is valid, even over genuine future rank-two pairs. This does not preclude a suitably proved integrated pair-event improvement.

## Infinite unconditional first moment

The index-1 branch condition follows since p=e+1 has even e and p≡1 mod24 would make 2 and 3 squares, preventing full subgroup order. Index-2 necessitates p≡±1 mod24 by the same Legendre criteria, hence e≡0 or 11 mod12; allowing all odd e coprime to 3 is conservative. Wheel primes 5,7,11 cannot be actual p because r>=23 divides e|(p-1). The geometric series in each finite-state residue/valuation automaton is exact. Nonnegative convolution and ceiling division preserve upper bounds, even at residues not units. For the finite cutoff subtract only integer floors of **all generic** candidates enumerated with the very same branch/wheel conditions; then add ceilings for the genuine candidates. This leaves a safe generic tail plus genuine head; repeated e from distinct candidate indices is legitimate because their p differ, and each genuine p has unique index/order. This certifies first moment only, not conditional alpha.

The independent check uses a different valuation-state clipping (v2 clipped at 3, v3 at 1), local exact Fraction weights, scale 10^30, and recursively enumerates smooth values rather than the supplied largest-prime-factor DP, with an odd-only primality sieve. Every generic/genuine head count across 38 stages equals archived output; every recomputed upper is <= archived, every recomputed head lower >= archived. New aggregate bound 630502640492198660175256801921 / 10^30 (vs prior 630502640492198660313753 / 10^24). The r=23 first-moment upper stays strictly below 3/20, so the mismatch cannot be fixed by a larger prime sieve.

Replay from this directory: python3 -B -O check.py

No global ledger debit, no theorem beyond the stated bounded-index first-moment estimate and pointwise-counterexample scope.
