# Council dense-pool adjudication

**Scoped PASS; correct the numerical labels.** An independent second deterministic sieve checked *both full exponentiation relations* directly at every prime p ≤ 5,000,000, rather than first reducing the exponent by gcd(L,p−1). Its membership list equals all 2,190 TSV rows. A separate minimality loop checks each reported multiplicative order by every prime divisor, its lcm, and divisibility into L. Independent residue Counters on the exact 2,000-point prefix give:

| Cutoff | Pool size | H | Singleton-only leaves | Specialist's exact B |
|---|---:|---:|---:|---:|
| p ≤ 1M | 1424 | 4678 | 1124 | 3963 |
| p ≤ 5M | 2190 | 5446 | 1888 | 4731 |
| e ≤ 100 | 24 | 2357 | 0 | 1759 |

Source: check_dense_council.py, dense_check.json, specialist results.json. The specialist uses exact Python bitsets including empty center fibres, 5005 states, correct maximum of uncovered fibre sizes over each tail prime. Its original-size pruning is valid because intersection cardinality cannot grow. Singleton baselines of one are valid only for nonempty complements, which the code handles. H and singleton counts match a direct Counter implementation with no bitset optimization. The increase in B from 3963 to 4731 is consistent with 764 further singleton-only leaves (out of 766 new primes). The claim that order thinning works only for cap 100 is qualified to the sampled grid geometry and tested cap values; cap 200 yields 2008 in the published sweep, not a proof that every cap 101..199 fails or any other grid family fails.

A bound >n does **not** prove a cover. A bound <n after order thinning only rules out the specified restricted pool; it does not exclude the full eligible prime support of G(L). The 2190-prime truncated pool meets the earlier necessary 1200 cardinality screen, neither contradicting it nor proving a cover. Growth in density sum is small relative to the singleton cost, so prioritize a global cardinality/weighted-tail treatment exploiting the finite difference theorem and larger/adaptive witness geometry, not merely more primes or bigger center widths. Preserve GE100/W102 ratification, no new finite period claimed closed, PR-wide HOLD.
