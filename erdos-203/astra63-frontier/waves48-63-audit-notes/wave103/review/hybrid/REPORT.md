# W103 coupled fan audit

For fixed finite P and disjoint external list Q, fix core C and one fibre for each core prime with union U. The total covered cardinality is at most |U| + sum over p in (P union Q) minus C of w_p(S minus U). Maximizing over core fibres gives a sound upper bound. Empty chosen core fibres may be replaced by arbitrary nonempty ones without decreasing the actual covered union, so nonempty-only optimization is sufficient for the cover obstruction, even though the definition with empty states may have a different numerical maximum.

The candidate rule descending w_q(S), ascending q generates a specific ranking prefix, not all K-element subsets sorted by residual mass after U is known; "exact coupled K max" is maximum certification along this one prefix sequence. To claim a uniform bound for all subsets of cardinality K, at each fixed center union take the sum of the K largest residual weights among all allowed external primes before maximizing over U.

Seven reported base-pool hashes, prime membership, deterministic trial division and both complete small GCD factorizations independently verified. Five GE100 pools are truncated, as explicitly declared in report. Each of the four coupled examples uses a truncated base (three distinct L). W101 fully factored exact register confirms the omitted primes all have one-point fibres on S. Hence for the *same fixed lists*, add 13, 5, 6, 6 to the coupled bounds to get 1962, 1943, 1924, 1944, respectively; strictness preserved. This is conditional on the prior independently ratified W101 factor register, not on W103's truncated pool alone.

All 25k/50k/100k summary counts from W102 cutoff_comparison.json match W103. W103's original runner depends on two absent input JSONs (W102 summary and cutoff comparison), so original package alone does not reproduce historical comparison from its main entry point; use independently pinned prior repository sources and this independent replay.

Reproduction:
```bash
python3 -BO verify.py ../../input/w103_hybrid_coupled_report.json results.json
python3 -BO scope.py ../../input/w103_hybrid_coupled_report.json PATH_TO_W101_CERTIFICATES full_pool.json
python3 -BO prefix_scope.py ../../input/w103_hybrid_coupled_report.json results.json prefix_scope.json
```

Concrete non-uniformity witness: L=10004400, q>1000, q<=200000, K=50. The pinned ranking-prefix has B=1995. At maximizing core residues (2,6,8,5), prefix residual sum is 273; a different K-subset has residual sum 281 at that same union, implying its fan bound is at least 2003. The full list is in prefix_scope.json. This refutes a universal interpretation of Kmax50, not the fixed-list calculation or an actual cover conclusion.

## Independent outcomes
- 4/4 fixed external-list strict bounds exactly reproduced with all 2,880 nonempty core assignments per run. Base/coupled B: 1722/1949, 1610/1938, 1606/1918, 1606/1938.
- 4/4 declared ranked-prefix Kmax values (50,76,64,77) reproduced including first non-strict next-prefix controls. Not universal over arbitrary K-subsets.
- Exact external list checks: all four SHA256 list hashes, ranking by whole-grid weights, candidate separation and external weight sums, using an independent sieve of all 17,959 primes in (100,200000] and direct modular enumeration.
