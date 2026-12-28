# Wave 75 independent verdict — HOLD

Eight distinct specialists were dispatched: six separate review tracks and two independent council reviewers; one first-round reviewer additionally performed a separate rank council pass. Further agent creation hit the thread limit. The root independently hash-verified the artifact and replayed the original gate. Do not inflate the count to 20.

## Results and scope

| Track | Verdict | Evidence |
|---|---|---|
| Input/preflight | PASS | 15 entries, 14/14 hashes, 42/42 pins, 17/17 negative tests; actual original 9/9 gate steps pass |
| T01 v2=0 | HOLD | partial run through row 46 already prints 24 identically-zero augmented rows, contradicting 0/48; inactive columns/content/LC support and reciprocal identities require repair |
| T02 M1–M6 | HOLD; 42 listed points rescued | original calls fail 42/42 with unexpected nullity and exit 0; independent two-coordinate projective checker excludes 17 at w4 and 25 at w6 across 50 roots, all 35 primes trial-certified; misses known M3 q=35837 in source; full higher-weight census not completed |
| T03 reciprocal and symbolic | scoped PASS | 144 M2,768 M3,39 selected M4,34 RHS6,39 branch-union identities, 7 corrected gcd=1 branches; no extrapolation |
| T04 centering | HOLD general support; proper-grid inversion sound | 41 distinct boundary pairs (16 trivial full diagonal,25 CD exclusions), not 51; 8 large resultants skipped, not a complete all-characteristic support proof |
| T05 local lifting | scoped PASS | 552 exact covers,43 dilation classes,22 complement-reduced classes; 546 strict systems fail, 384 disjunctive branches for remaining six fail; NO singleton section preserving cardinality; unrestricted inverse-image lifts exist |
| T06/T09 geometry | scoped PASS | sharp corrected punctured-torus bounds; proof of stronger equality classification, exact toy models; B1–B5 OPEN |
| T07 cutoff-free | scoped PASS | 192 exact factorizations, five CRT gains; q13 original tightness witness FAILED its printed test; corrected abstract witness not actual cover; strengthened below |
| T08 census | PARTIAL | 60/66 historical rows match 780 fields, two independent 66-row toy censuses, 12/12 parser reject tests; full fresh 50M replay not confirmed at time of review; 6 new T2 rows remain bundled expectations |
| Governance | HOLD | neither issue closure criterion met, no default branch merge or external submission |

## New independently established necessary conditions

(1) Exact distinct-prime multiplicity capacity: for joint order e=Qk, Q=q², the product of c distinct primes of exact order e divides gcd(2^e−1,3^e−1); each p=1+je, with distinct positive j (even j for odd e and odd p). Thus count bounded by the product of the smallest possible factors. Extend the finite calculation over 32 tail order values and allow unlimited multiplicities for all larger k, which is a relaxation. Greedy reciprocal charges strictly exclude all smaller cardinalities in the pure depth>=2 G1/G2 model. No factorization of new GCDs, no existence claim, no unrestricted global obstruction.

| q | W75 | 8-order | 32-order council |
|---:|---:|---:|---:|
| 5 | 52 | 82 | 146 |
| 7 | 108 | 153 | 273 |
| 11 | 250 | 329 | 547 |
| 13 | 680 | 770 | 1032 |
| 17 | 670 | 795 | 1163 |
| 19 | 738 | 882 | 1307 |

See [cutoff review](cutoff/REVIEW.md) and [council tail proof and strict rational margins](council/tail.md). The q13 abstract witness [2]+5[60]+674[59] meets top-layer counts and charge, but k=59 has gcd=1, so no actual prime of that order.

(2) Finite-field equality classification: when 1≤t<q−1 and n=q−2+t and q>t², any cover of the punctured torus by distinct lines is the full origin pencil plus t−1 redundant translates. Hence locally irredundant covers with 2≤t<q−1 and q>t² require n≥q−1+t. The second council checked prime powers as well as prime field tests. This cannot be applied to a globally irredundant system without proof of local irredundancy. See [geometry proof](geometry/GEOMETRY_REVIEW.md) and [council](council/geometry.md).

(3) Fixed-cardinality mod-q² lift exclusion is valid, not a general nonlifting theorem. Full inverse images of the mod-q cover always give larger-cardinality lifts. The six q13 covers are exhausted over 64 choices per cover; all remaining 546 strict systems fail. See [Hensel proof](hensel/REVIEW.md).

(4) Repaired 42-candidate elimination: ordinary-polynomial remainder method, all proper q with invertible centering; rank 2 nullity at w2, full active ranks thereafter, homogeneous projective constraints including coordinate-zero cases. See [rank evidence](rank/REVIEW.md) and [rank council](council/rank.md). This is not the complete multi-weight support classification.

## Priorities for the next wave

1. Fix the proof-support enumeration rather than chase a larger census: active columns, denominator/content/leading-coefficient primes, full polynomial gcd with K0, all exceptional slopes and v2=v3=0. Do not use a fixed-nullity checker for nullity 2. Make all semantic outcomes fail-closed.
2. Develop the multiplicity-cap tail certificate further under the precise model (combine with verified CRT/cofactor constraints, avoid double counting). Establish B1–B5 before transferring results to unrestricted cover.
3. Prove precisely when cardinality-preserving local lifts or local irredundancy are globally necessary; otherwise keep them as local lemmas.
4. Issue #3 needs complete inherited finite-period provenance and replay (including S18 historical 678 targets and S17/S19, with inherited debits and correct period scope). Pins alone do not close this.
5. The original 9/9 gate skips T01 and T02 even with --full-heavy. Integrate exact semantic validation and complete all heavy runs. No merge based on checksums or the label PASS alone.

**Council decision: publish this scoped evidence on draft review branch only. PR #2 HOLD; #3 and #4 OPEN.**
