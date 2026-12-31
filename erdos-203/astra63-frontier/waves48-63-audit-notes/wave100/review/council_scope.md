# Wave 100 independent scope council

**Scoped RELEASE of the strict fixed-period fan certificates. HOLD PR #2 and keep Issues #3/#4 open.** Neither 55,440 nor 65,520 qualifies as a new canonical GE100 exclusion; both were already excluded by an independently re-established earlier proof.

## Direct previous-work replay

I checked the statements in `erdos-203/preprint/main.tex` (Relation to earlier work: common period at most 65,520, and divisors of 720,720) and the precise claim in `erdos-203/period-12252240/period.tex`. The latter excludes pure covers with common period dividing $N=12{,}252{,}240=\operatorname{lcm}(1,\ldots,17)$. More importantly, I reran the old arithmetic independently, not just reviewed the text:

- Parse all 192 rows from the companion `Period17.lean`.
- Trial division establishes each prime's primality, and distinct-prime count is 192.
- Check each claimed order of 2, 3 and 6 exactly by modular powering, using the prime divisors of $N$ to prove minimality.
- Direct full GMP gcd of $2^N-1$ and $3^N-1$ is 2,432 bits and equals the product of the prescribed prime powers.
- Recompute the 24 line classes and exact rational upper bound $69743/70720<1$. The three anchor indices are $4,3,5$. This proof follows from the cyclic image of the difference lattice modulo 60: the class has an image subgroup of size $\operatorname{lcm}(\operatorname{ord}_p6,\operatorname{ord}_p(2^{60}))$, so the relative density of any nonempty prime fibre in a met line class is the reciprocal of this size. Shift the chosen $5,7,31$ anchor fibres simultaneously to zero by CRT; each misses the prescribed 24 classes. Sum the upper bounds of all remaining prime fibres. The strict inequality guarantees that some pair escapes the complete eligible pool. Lift its coordinates to positive integers.

Run the independent arithmetic replay from this folder:

```bash
python3 -B council_scope.py /path/to/open_solving
python3 -BO council_scope.py /path/to/open_solving
```

The JSON receipts are byte-identical. Uses gmpy2 for the exact large GCD, no probabilistic primality test and no Lean execution. This is validation of the old group-counting argument and its arithmetic, not a new claim of formal verification.

## Correct novelty and ledger

$N/55{,}440=221$ and $N/65{,}520=187$; both divide the previously excluded period. Under the pure cover model, `G(d)|G(N)` for every divisor $d$ of $N$, hence this older theorem already excludes any period dividing 55,440 or 65,520. Wave 100's computation is nevertheless meaningful: independent fan methods now provide strict direct finite-point upper bounds (1,580/1,600 and 1,173/1,200 for the simplest two-center witnesses), with stronger compact witnesses also passing. This is an additional direct proof route for known exclusions, not two novel mathematical exclusions.

Independent divisor enumeration gives 120 divisors each, 60 common (divisors of 5,040), union 180 including 1. This is not 180 new exclusions. The canonical GE100 IDs occupy 10,002,960–10,999,800, with no intersection with these divisor lists; the exact disjoint partition remains 160+397=557. Do not rewrite the historical frontier, subtract historical 748, or unlock Batch 1B on this evidence.

Finally, the finite-pool claim only establishes a value not divisible by primes from a prescribed finite eligible pool, not that the value is prime or that the unrestricted Erdős #203 statement has been solved. Neither Issue #3 historical/provenance nor Issue #4 original H3 obligations is discharged.
