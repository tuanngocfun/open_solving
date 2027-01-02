# Wave 102 out-of-pool perturbation and hybrid scope
**Theorem: PASS, scoped finite counting.** Let S be a set of distinct exponent pairs and Q a set of distinct external primes disjoint from P. For each p>3 use the fibres of 2^a 3^b modulo p, and let w_p(T) be the largest intersection of a fibre with T. For any fixed core C⊆P and choice of core fibres with union U, every actual covering has cardinality at most |U| + Σ_{p∈P\C}w_p(S\U) + Σ_{q∈Q}w_q(S\U). For every q, w_q(S\U)≤w_q(S). Maximizing over U gives B_rem(P∪Q,S)≤B_rem(P,S)+Σ_q w_q(S). For the unconditioned tail w_p(S), the equality holds as the additive external total is independent of U. Strict exclusion requires an exact complete description of the allowed pool and total external budget strictly below n−B_rem.

Independent partition oracle 224/224 PASS. The no-empty center version is still a bound on every actual cover: replace empty selected core fibres by any nonempty fibre, which cannot diminish actual union. However B_rem defined by a maximization including empty fibres can differ; tiny partition countermodel n=1, three identical partitions, B_rem_noempty=1 versus B_rem_empty=2. Both bound the true coverage 1. All large base rows reproduce with either enumeration.

## 7 base and 7 prime-5-deletion checks (14/14 independent)
The W100 exact factor lists are used for L=55440,65520. For the other five rows, the W101 pinned full factor lists were restricted to p≤200000 plus the stated max prime. This is an inferred reconstruction because W102 supplies only a sample head, count, and max, not full pool lists. The resulting lists have exactly the reported counts/max and therefore reproduce the stated finite model but are **not** proof that W102 used precisely those lists.
| L | B | B without 5 |
|---|---:|---:|
| 55440 | 1833 | 1626 |
| 65520 | 1780 | 1559 |
| 10002960 | 1653 | 1436 |
| 10004400 | 1722 | 1490 |
| 10080000 | 1810 | 1584 |
| 10208880 | 1610 | 1385 |
| 10462320 | 1606 | 1381 |

Actual independent bitsets over S=40×50 produce agreement for all 7/7 with 2880 and 5005 core states, and all 7/7 without prime 5 with 720 and 1001 states. For 5|m, the prime 5 contributes no fibre. This does not constrain 5th-power factorization cosets, as m may or may not be a fifth power with 5|m. The specified polynomial-coset hybrid model must additionally account for the union of its permitted non-prime-hit sets separately; the perturbation lemma only handles new prime fibres as stated. A generic set-family version can bound a separately specified polynomial contribution but is not a demonstrated hybrid exclusion here.

## Out-of-pool cutoff ambiguity and corrected scope
W102 summary supplies all 14 augmented tests with k>10, but only 10 external prime samples each. No explicit upper q endpoint, tie policy or producer source. Independent deterministic C++ sieve and residue-weight calculation q≤200,000 matches the 21 top-5 lists and all 14 sample prefixes; however 11/21 reported weight sums differ and 4/21 claimed strict additive K budgets fail at the wider cutoff:
| L | q lower threshold | reported K | actual worst sum ≤200k | strict gap |
|---|---:|---:|---:|---:|
| 10004400 | >1000 | 40 | 278 | 278 |
| 10208880 | >1000 | 62 | 390 | 390 |
| 10462320 | >500 | 48 | 394 | 394 |
| 10462320 | >1000 | 63 | 395 | 394 |

These disprove only the unqualified all-external-primes **additive weight-budget** statements, not necessarily the tighter augmented B or the existence of any cover. They also do not affect canonical W101 full-pool numerical exclusions. An exact replay at q≤50,000 reproduces all 21/21 claimed K and sums. At 25k it gives 20/21 K and 17/21 sums; at 100k 21/21 K and 17/21 sums. Thus q≤50k is a plausible inferred missing scope, not proven original. Full reconstructed sorted lists are retained. To claim unrestricted K, one needs bounds on all external primes including q>50k. The conditional K count for primes with w_q(S)=1 is valid independent of cutoff but not a statement that every larger prime is such.

## Reproduction
Generate weights using the included C++ source; then use check_weights.py with W102 hybrid summary and W100 fan_python.json and W101 certificate register as arguments. For base rows use replay_hybrid.py with the same three source files and the desired JSON output. All runs used exact Python integers or C++ signed 64-bit products for p≤200,000, no floats. For augmented rows, replay_augmented.py uses independent_results.json and weights_50k_inferred_summary.json as reconstructed inputs and the original W102 summary as comparison. No stock or prior engine is imported.

## Next step to certify unrestricted weight thresholds
For this finite 40×50 grid, w_q(S)>1 precisely when q>3 divides one nonzero difference between 2^a3^b at two distinct grid points. After removing factors 2,3, it suffices to examine canonical sign classes of exponent differences (da,db) with −39≤da≤39, −49≤db≤49, excluding (0,0): 3,910 difference classes. Exact factorization of these finite nonzero integers (with deterministic primality/completeness) gives a complete heavy-prime set, after which all remaining external primes have w=1. This is a concrete path to a universal finite-S weight-budget bound rather than extending an arbitrary sieve ceiling. It still says nothing about arbitrary numbers of new external primes or polynomial-coset hybrid coverage.

## Final augmented replay: 14/14 PASS, inferred cutoff only
Reconstructed all full q lists at q≤50,000, sorted by decreasing w then ascending q, and independently recomputed all 14 augmented bounds (40,320 nonempty center states). Every exact B matches the reported result, also all 21/21 weight sums and K values. This is strong corroboration of the q≤50,000 finite scope, but not original artifact provenance. The author should export full prime lists, tie policy, cutoff and code in the next package. No broader hybrid/governance claim is accepted.
