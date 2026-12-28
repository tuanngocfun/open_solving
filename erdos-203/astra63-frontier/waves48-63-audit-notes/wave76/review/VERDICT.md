# Wave 76 independent verdict

**Scoped PASS on valuable repaired results and new results; global HOLD.** Seven distinct subagents (six subject specialists and one standalone council reviewer) participated; a specialist independently acted as the second geometry council reviewer. Additional thread creation was refused by the runtime. No claim of 20+ agents. Actual direct specialist replays and separate council methods are distinguished from mock orchestration tests. The single unified release command was not duplicated: direct T01/T02/T03/T04/T05/T06/T07/T08 and live C++ T09 were allocated to individual reviewers.

## Verifications and new results

- Archive 15 entries (14/14 payload hashes), preflight 64/64 pinned file hashes and 17/17 archive rejection tests. The original gate still relies on substrings rather than exact semantic ledgers, accepts explicit failed synthetic outcomes in mock, mislabels the dev skip run, and omits T08's full GMP flag. A CLI flag alone is not a trusted preflight. See [gate audit](root/GATE_REVIEW.md).
- T01 actual full run 212242 ms; 48 factor rows, no zero augmented row or no-generic-rank3. Independently computed all 20 finite ordinary-polynomial branches from ten proper K0=0 ledger points (both v3=0 and v3≠0 with v2=0), all eliminated by weight ≤8. This closes the five W6 survivors **only in the specified v2=0 finite scope**. 45 large residual support obligations and unrestricted higher-rank/characteristic branches remain. [Algebra](algebra/REVIEW.md).
- T02 actual 42/42 listed M2 candidates, 17 weight-4 and 25 weight-6, plus known M3 q35837, trial-prime 36/36. T03 61/61 centering and all eight large resultants factored, 41 unique boundary pairs (16 trivial+25 CD exclusions). New independent finite M2 support enumeration for q>max(shape), m≠0,±1 yields 75 proper K0-zero rank-drop keys across all 61 shapes; 33 additional keys (11 excluded, 10 with 245 normalized local covers and 12 higher-nullity keys (four previously known local-cover families, eight truly unresolved)). This is a finite M2-support theorem, not all-weight support, nor a global prime-order cover; the earlier 552 remain local evidence. [Rank](rank/REVIEW.md).
- T04 192/192 exact GCD factorizations and five CRT products; independent implementation matches 36/36 bound+margin pairs. New width-256 necessary cardinalities were independently confirmed by a third, full-divisor modular-GCD method. [Tail proof](tail/REVIEW.md) and [council](council/tail.md).

| q | Wave 76 w=128 | Independent w=256 |
|---:|---:|---:|
| 5 | 511 | 930 |
| 7 | 819 | 1499 |
| 11 | 1495 | 2720 |
| 13 | 2132 | 3572 |
| 17 | 2686 | 4684 |
| 19 | 3018 | 5283 |

Exact joint order e=Qk, Q=q², implies each selected distinct prime is 1+je, and exact-order primes divide the primitive part of gcd(2^e−1,3^e−1). Strip all prime powers supported by any gcd at e/r for prime r|e. Product of smallest distinct prime candidates is a lower bound on any such selected prime product, giving an upper capacity. Allow unlimited larger k, greedily sum reciprocal weights and use strict rational deficits at K−1. Scope: pure depth≥2 G1/G2 only; necessary, not sufficient. No new huge factorization required. M6 witness fails maximal 7,11,47 cofactor counts, only valid for the hand-selected relaxation.
- T05–T07 actual replay; 552 singleton lifts excluded, 43 dilation orbits/22 complement-reduced. New q13,m2 minimum extra lift theorem with **fixed projected base sets**: two independent exact solvers exhaust 560 multisets (0–3 extra lifts: 1+13+91+455), explicit four-extra C lift satisfies all 44 pairs with unchanged projections. This is not a bound when new projected residue classes are allowed. Local irredundancy transfer needs interiority/projection exclusivity; B1–B5 still OPEN. [Geometry](geometry/REVIEW.md), [council](council/geometry.md).
- T08 full GMP 250/250 actual, structural 187/187 S18 public union (1683 fields) and 191/191 S17 summary. Three direct public samples (S17/18/19) PASS. New independent known-prime order census through 5M verifies 250/250 upper charges. 248 D1 finite periods close without archived saving; remaining two close by exact unavoidable overlap 1/24 for p5,p7, all 24 intercept pairs checked. Thus **all 250 already-listed D1 periods independently close within the finite one-coset-per-prime model without inherited savings**. Not 250 new periods. Historical missing S18/S17/S19 artifacts and unresolved periods remain. [Issue3 proof](issue3/REVIEW.md).
- T09 standalone exact bundled 50M C++ replay and strict key parser; 3,001,132 primes >3, 66/66 matched 858/858 integer fields (4m15.671s wall), including 6 new ALL_D2 T2 rows. q5 33691→33684, q17 2259→2236. Also independent toy 500/5000 and 12/12 parser negatives. C++ only uses full-plane criterion; all-depth all-slope plus infinite tail still missing. Charge outputs are floors. [Census](census/REVIEW.md).

## Priorities

1. Extend exact M2 support classification of eight unresolved higher-nullity cases and generic m=-1; explicitly register 245 local witnesses and relate to H3's other branches. Continue residual factors and proper all-weight support, not extrapolating the ten listed v2=0 points.
2. Establish B1–B5: local-to-global necessity, arithmetic realizability, projection hypotheses and unrestricted prime tails. Fixed-projection lift inflation does not imply global impossibility. Optimize tail constraints jointly, guarding against the M6 incomplete witness.
3. Fix gate fail-closed semantic exact-key checks, required original artifact digest, direct pins, source resolution and explicit `--run-d1-gmp`.
4. Issue #3 requires historical provenance/replay: S18 678 historical targets, GE100 (182 S18,183 S17,192 S19), S19 in95 gap85; no restricted historical queue reconstruction.

**Keep PR #2 draft/HOLD, Issue #3 and #4 OPEN. Default branch remains unchanged; no external submission.**
