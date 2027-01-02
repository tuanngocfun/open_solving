# Finite W4 census extension: proper primes through 307

Reran the rank-three M2 W4 obstruction census in `rank_next.py` with the prime cutoff enlarged from 149 to 307 (inclusive), retaining the same canonical shape range (61 shapes), legal K0 roots, reciprocal signs, degree constraints, and augmented-rank consistency criterion. No mathematical hypothesis was weakened. Added separate prefix/extension/prime counters and capped coefficient cache to 100,000 entries.

Replay: `python3 -B -O rank_extended.py > rank_extended.json`. Actual execution exited 0 in approximately 4.49 s wall time. Prefix counts and the first ten explicit inconsistent witnesses are identical to the previous `rank_next.json`.

| Scope | Rank-three roots | Inconsistent W4 | Necessary system consistent |
|---|---:|---:|---:|
| q <= 149 | 1621 | 1403 | 218 |
| 149 < q <= 307 | 1738 | 1547 | 191 |
| all q <= 307 | 3359 | 2950 | 409 |

No bad kernel checks were observed. Per-prime counts in JSON reconcile to these totals.

Inconsistent systems exclude nonzero v2 in this normalized rank-three local model; consistent necessary systems do not imply polynomial realization, squarefree sets, local covers, lifts, or global prime covers. The additional census is a finite test only and cannot establish closure for arbitrary primes. The exact augmented-minor resultant-prime strategy described in RANK_NEXT.md remains the priority, with separate rank-drop branches.

Recommendation: HOLD merge and Issue #4 closure; preserve the finite extension as scoped evidence.
