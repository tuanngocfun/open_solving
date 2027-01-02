# Directions 1 and 2: independent ledger audit

**Status: arithmetic PASS, exhaustive exclusion proof HOLD.**

| Track | Reported cumulative | Unresolved |
|---|---:|---:|
| 2M–2.5M, pinned residual pool | 23,750 / 32,031 | 8,281 |
| 2.5M–3M, pinned residual pool | 21,250 / 33,114 | 11,864 |
| Combined residual pool | 45,000 / 65,145 | 20,145 |
| (10M, 11M], all periods | 999,252 / 1,000,000 | 748 |

The first three rows are counts within an earlier unresolved subset, not exclusions of an entire million-period interval. The fourth is a reported cumulative count, with 191 IN95_100 and 557 GE100 remaining (S17 374, S18 182, S19 192). Regular Stage B completed does not mean the entire interval is closed.

Independent replay: all 45,000 cumulative records are unique, in their stated intervals, and match the 65,145-row W60 pinned input by L, known_sum_ceil, and saving. 41,992 EQ1 and 3,008 GT1 records; bit length and residual modular divisibility checked. All 516 newly factored rows have exact factor products, primality, minimal joint orders and exact rational upper bounds below 1. The 94 omitted earlier GT1 factor-ledger rows were independently factored and checked against their stored G values; maximum bound 208691375547391/265500000000000. This does not establish that each stored G is the complete residual GCD.

Stage B: 3,090 + 3,363 + 3,417 regular plus 187 + 106 high-margin records = 10,163 distinct archived closed rows; exact qS+qR=qTot<1, uniqueness within groups, bit length, and modular divisibility checked. S19's 85 previously closed rows overlap intentionally with regular; union 85+106=191. S17's 1,000 new input IDs match the cumulative delta.

Wave54 independently checked 38 local affine constructions over 1,682 points and recomputed the three polynomial factor censuses (23/32, 19/26, 27/39 tuples/factors). These are local tests only.

Blockers:
- The sampled check G divides both powers is necessary, not equality with the full stripped GCD. Use an exact, independently recomputed GCD and stripping proof on all claimed rows, or retain only independently certified subsets.
- Missing raw chunk inputs (including chunk_2m_16_a.tsv and chunk_2p5m_14.tsv), s17_cnt_e.txt, s18_cnt_e.txt, and original S18 Stage B shard outputs; source scripts depend on prior temporary paths. Supply dependency hashes, portable input resolution and one exact replay.
- Prior-stage closure counts must be backed by a duplicate-resistant complete per-period ledger and proof of the bounds. Spot checks are not full certification.

Do not publish the historical 999,252 claim as an independently proved global result. Proposed Wave64 progress is not completed work.

Additional sample-level full replay: exact GMP GCD equality passed for L=10,240,020, 10,547,460 and 10,843,560. An independent sieve of 1,389,259 primes from 5 to 22M reproduced qS exactly on these and L=10,322,928, with independently recomputed qR no greater than stored. These are four semantic spot checks, not verification of all 10,163 closed Stage B rows.
