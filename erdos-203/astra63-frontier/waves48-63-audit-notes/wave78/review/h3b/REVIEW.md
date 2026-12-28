# Wave 78 T02 independent audit

Base: `4a97a66621d605f61afe2227a24a47e0d104b03d`.

Command: `ERDOS_REPO_DIR=/tmp/repo_w78 python3 -B -O w78_t02_h3_common_factors_and_m3.py` from the source directory. Exit 0, output `t02.json`. Exact counts match the synthesis (61 shapes, 13 no outside factor, 17 with common factor, 4 nontrivial common-factor shapes; 10 finite a=3 roots eliminated). Independently checked the active-column ranks of M4 through M9 at all ten finite roots: every active matrix has full column rank; thus the particular solution used by the finite W6/W9 elimination cannot hide a free choice. Independently checked actual determinant content of M1_CD for the four a=3 shapes: 1,1,1,5 respectively; the primitive-resultant stripping loses no prime >11 in these four cases.

## New exact finite classification of two q=17 characteristic-only points

For both shapes (9,11,15,3) at m=12 and (10,11,15,4) at m=4, q=17, the M1_CD determinant evaluates to 5 and 6 respectively. The cardinalities a,b are not divisible by q; translations can center A and B, and invertibility of M1_CD then centers C,D. Since |C|=15=q−2, the omitted two distinct residues sum to zero and are {r,−r}, r≠0. The sum of squares across the full field is 0, so sum(C²) = −2r² and e2(C)=r²≠0. Consequently the normalized v2=0 branch, including v3≠0, is impossible directly without W7/W8. This conclusion is only for centered local covers; translation normalization is justified by the invertible determinant.

An independent stdlib-only direct finite-grid exhaustive program `exhaustive_q17.py` normalizes the omitted C pair to ±1 by dilation, enumerates all centered A,D, intersects the bitmasks of allowed y for every x in A, and enumerates every centered B of size11 within that mask. It verifies the literal pair-membership condition on every witness. This yields:

| Shape, slope | centered A × D pairs | normalized C covers | all centered covers (8 disjoint omitted pairs) |
|---|---:|---:|---:|
| (9,11,15,3), 12 | 57,200 | 15 | 120 |
| (10,11,15,4), 4 | 160,160 | 13 | 104 |

Both are therefore LIVE in v2≠0, eliminated in v2=0. These 224 centered local covers are not global covers or a solution to Erdős #203. No need to leave these two specific finite points as merely W6-consistent open follow-ups.

## Scope and release

T02's phrase “all 17 common-factor shapes” should mean the *nontrivial generic common-factor locus* only, not all slopes in those shapes, or the v2≠0 or v2=v3=0 branches. The characteristic-only content check is itself only an integer-content scan; it need not exhaust all isolated common roots of multiple polynomial constraints modulo a prime. The two directly classified points are consistent with that distinction. Issue #4 stays OPEN; do not claim global closure.

Additional independent necessary filter (`rank_drop_resultants.py`, `rank_drop_resultants.json`): all nontrivial factors of K0 were tested against all maximal M3 minors. This shows 59 factor cases with residual other than 1 (four genuine generic zero GCDs and 55 nonunit residuals) after stripping primes ≤max(shape). This filter is substantially broader than the original integer-content scan, but may contain false positives because different minors could vanish at different roots. Large residuals up to 563 bits including small factors remain; this is not a completed finite root classification. Use direct modular polynomial gcd at each certified residual prime to deduplicate, or eliminate by intersecting with higher-weight constraints.
