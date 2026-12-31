# Wave 96 Exp1 independent arithmetic check

**PASS for bounded prime membership; HOLD if interpreted as complete factorization or a new finite exclusion.**

Replayed from the W96 source on Python with `-BO`. Reproduction: `python -BO exp1_oracle.py /path/to/w96_exp1_bernstein_cyclotomic_gcd.py`. The local run receipt is `exp1_oracle.json`.

- 42,496 comparisons: 166 primes from 5 through 997, 256 periods, independent multiplicative orders computed by repeated multiplication; membership is equivalent to the least common multiple of those orders dividing the period.
- 10,000 primality comparisons against elementary trial division (0..9999).
- 512 exact GCD and bit-length checks with independent iterative integer powers and Euclidean recurrence.
- 10 CLI examples in optimized mode. L=12 full list [5,7,13] PASS, composite 455 and wrong prime 11 and duplicate 5 correctly FAIL. Legal L=2000 checks exact GCD, 2001 and 100000 explicitly do not, 100001 rejected.

Important scope: L=12 has GCD 455, but partial [5] and even [] both PASS, by design, as membership-only audits. The term `full_gcd_checked` only indicates the full integer GCD was calculated for L<=2000, not that the declared factors exhaust it. No exact valuation or supplied individual joint-order proof is returned, so the phrase “prime-power audit” in the module header overstates functionality. For a large period the API is explicitly bounded and no full integer GCD is computed. Add receipt labels such as `scope=claimed_prime_membership_only` and `factorization_complete=false`, or an exact prime-power product and residual check if completeness is intended.

This routine does not establish a new bound for #203 or justify opening the next cohort by itself. No changes to candidate code.
