# CEGAR council — scoped PASS, no finite or global claim

Independent stdlib script computes full GCD, deterministic trial-divides primes, verifies completeness, computes each row's cover-residue vector by direct modular powers/inverse, checks the given CRT witness against every accumulated point and verifies the newly uncovered point before appending it. Recomputed all five declared terminal encodings and commander8 independently using count recurrences; no incoming module imported.

Run `python -B recheck.py ../cegar/trace_55440.json ../cegar/trace_65520.json` and `-BO`: exit 0, identical outputs.

| L | Complete primes | SAT rows | Coverage checks | Uncovered rows | Terminal points |
|---|---:|---:|---:|---:|---:|
| 55440 | 55 | 138 | 11109 | 138 | 150 |
| 65520 | 56 | 146 | 12337 | 146 | 158 |

All 284 rows and 23,446 coverage checks passed. Stock 20s runs (without trace capture) gave 139 and 136 rounds, distinct host-dependent trajectories. Each final appended point was uncovered by the just-checked witness; whether the augmented terminal point set is SAT remains unresolved.

Sizing actual terminal sets: commander4 7120/17605 and 7489/18494 variables/clauses, remaining headroom 12880/182395 and 12511/181506. Pairwise exceeds cumulative clause cap by 127592 and 151001 respectively. Sinz has smaller base clause counts but more variables; commander8 independently sizes 6135/26764, 6442/28079; binary 5729/40475, 6006/42383. Proof additions consume cumulative headroom, not just active clauses; initial fitting formulas alone do not show proof tractability.

Recommend bounded deterministic runs with persisted raw trace and external deadline, then frozen complete-pool CNF + proof on any CP-SAT infeasibility signal; use commander4, binary or Sinz depending on actual terminal size and proof-growth benchmarks, not runtime claims from distinct point sets. No inference from sample exhaustion; no new exclusion or GE100 advancement. W98 general manifest/receipt remains HOLD and Issues 3/4 open.
