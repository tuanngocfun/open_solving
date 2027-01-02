# W90 numerical evidence join (independent council)
**PASS for all 45 new finite-period exclusions; no global theorem.**

Ran `python3 -B -O final_numeric_join.py --source SOURCE --review REVIEW` against the W90 source certificates and the three independent, completed peer replay results. The checker parses all three fresh dual-route GMP raw TSV streams, matches each to the source full integer GCD, verifies the digest and bit length, and requires each of the three batches to contain exactly its assigned 15 sorted IDs. This joins outputs of actual peer computation rather than the supplied archive's own copied direct/modular TSVs. It does not perform a fourth independent full-GCD computation.

It then verifies full integer conservation, prime/order/valuation checks, and independently factors each residual bin (SymPy factor discovery, trial-division primality verification, exact minimal joint orders). It checks the cutoff, maximal AP capacity, the complete bin product and selects only valid primitive-stripe events. Independent projection counts on whole finite torsion grids reproduce exact Fraction CRT contributions. The resulting known, tail, total and margin values match both the submitted certificates and peer outputs. All known and residual event contributions are correctly charged once.

| Item | Checked value |
| --- | ---: |
| Fresh direct/modular GCD pairs joined | 45/45 |
| Deterministically verified known prime incidences | 5,019 |
| Deterministically verified residual prime incidences | 34 |
| Distinct residual primes | 34 |
| Residual bins | 33 |
| Known event local torus checks | 13,467 |
| Known event grid points | 219,408 |
| Previously certified | 85 |
| Newly certified | 45 |
| Cumulative certified | 130/557 |
| Remaining not certified | 427 |
| Outside-two-screens cohort | 45/45 (12 previous +33 new) |
| Previous W87/W88 claimed-but-unverified | 12 newly numerical, 22 still open |
| Worst bound | 1956427/1965600 |
| Worst bound period | 10483200 |

The worst exact bound is strictly less than 1 (margin 9173/1965600). All 45 IDs are disjoint from the prior 85 and belong to the canonical 557. The 33 outside-screen and 12 prior-claim IDs partition the new evidence. No historical provenance recovery is inferred from numerical replay; no private queue used. The existing archive's own verifier is weaker than this independent evidence: a passing original gate alone remains insufficient. This council validates the current finite-period exclusions only. PR #2 remains HOLD; Issues #3/#4 OPEN and Erdős #203 OPEN.
