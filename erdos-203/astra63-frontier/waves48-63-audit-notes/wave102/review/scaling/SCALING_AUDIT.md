# Wave 102 scaling audit

**Scoped verdict: PASS for prime counts and sums, correction to census description.** Independent Python stdlib deterministic sieve, least-prime-factor table, multiplicative order reduction, smooth-number generation, and direct modular exponentiation scan. The attached script was executed under `python3 -BO`.

- Sieve: 78,498 primes up to one million, 78,496 above 3. Joint order checked for minimality for every prime.
- All 15 published top-ranked rows and all 20 published stress-run rows agree with a direct test of `pow(2,L,p)==pow(3,L,p)==1` and independent reduced joint orders. 35 row comparisons (10 overlap). Reported reciprocal sums agree to their displayed precision; computed using Fraction.
- Independently counted **21,913** distinct 17-smooth positive integers at most 50,000,000 (including 1). Exactly **10,082** are divisible by 12. The playbook's claim of exhaustive 10,082 17-smooth periods is missing that apparent restriction. The full census nevertheless independently reproduces the same top 15 membership and descending counts; ties may appear in a different order. Maximum 237 at 36,756,720.
- At L=1,057,002,999,212,160,000, exactly **1,424** primes above 3 up to one million divide G(L); largest is 994,501. Exact-subset reciprocal sums are approximately 1.32382460856594 and 1.55479874734642 for 1/(p-1) and 1/e_p respectively. The full independently computed prime-and-joint-order list is preserved in `ultra_hp19_pool.tsv`. This is a subset of the complete G(L) support, not its full factorization.
- W102's diagonal upper-bound entries were not independently verified by this audit; their source is absent per the input's own notes. A bound on a truncated set does not exclude a larger complete pool.

## Interpretation and status

The v9 cardinality theorem is **a necessary lower bound on the number of distinct fixed primes in a cover**, not an upper bound on the available prime support of G(L). As stated in `erdos-203/preprint/main.tex` the pure and specified hybrid models require at least 1,200 distinct primes above 3. A pool of 1,424 available primes therefore merely passes the necessary cardinality screen, and does not contradict the theorem or establish that a cover exists. The phrase "v9_threshold_1200_broken" should be replaced with "available pool exceeds cardinality screen". Every verified complete pool of size below 1,200 is already excluded in the pure-cover model **conditional on the prior cardinality theorem**, so the new direct fan proofs add independent finite certificates rather than a new theorem overcoming that cardinality barrier.

Reproduction from this directory:
```bash
python3 -BO check_scaling.py ../../input/erdos203_wave102_hard_frontier_and_h3_gate_v2/w102_scaling_stress_summary.json .
```
