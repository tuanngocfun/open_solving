# W103 dense-pool independent audit

Scoped PASS for the deterministic prime census and reciprocal-sum growth. Independent code generates an Eratosthenes sieve to 5M, obtains candidate primes using gcd(L,p-1) and Fermat, reduces each order from p-1 using exact factorization, checks the complete 2,190-row published TSV, and compares both growth tables (five cutoffs each) against 50-digit Decimal sums. All 348,511 primes 5..5M examined; no reliance on the producer C++ engine.

The grid-1x1 fan calculation is independent: build all residue fibres of each prime as arbitrary-length integer bitsets; evaluate all center-fibre choices including empty; for each outside prime take the greatest remaining fibre. Empty or nonempty union leaves a maximum equal to one for singleton-only primes unless the union already covers every point; for mixed primes all grid points are still partitioned, so baseline one is justified on nonempty complement. Pruning by original fibre cardinality cannot lower the exact maximum.

**Scope correction:** B_direct=3963, 1124 singleton-only leaves is the 1M truncated pool of 1424 primes (as the input JSON field fan_results_ultra_1m makes explicit), not the complete 2190 prime pool below 5M. Independent replay matches H=4678, B=3963, center_states=5005. Neither result is a cover witness: a fan upper bound above n simply cannot certify exclusion. No claim of a universal obstruction follows. Additional prime eligibility beyond 1M is necessary-but-insufficient evidence of >=1200 possible covering primes, not a contradiction of the v9 necessary minimum.

Run python3 -BO check_dense.py /path/to/w103_input; results.json and replay.log contain measured evidence.

Independent growth comparison: all ten supplied cutoff rows agree (count, maximum eligible prime, reciprocal p−1 and joint-order sums within 1e−13 of displayed values). Ultra pool expands 1,424 → 2,190; sum 1/e changes from approximately 1.55479874734642 to 1.55599868267893. The lcm31 target independently has 1,626 eligible primes at 5M and sum 1/e≈1.5951559675314.

Additional independent full 5M fan replay (same grid and centers): B=4,731, H=5,446, singleton-only 1,888, 5,005 states, unique maximizer. Order≤100 pool (24 primes, whether scanning to 1M or 5M) exactly gives B=1,759, H=2,357 and 5,005 states. There were 752 newly eligible (>1M) primes with joint order >100,000. These independent tests confirm the claimed scoped obstruction while clarifying the larger pool's actual bound.
