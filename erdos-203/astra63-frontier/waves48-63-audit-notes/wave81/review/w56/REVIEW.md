# Wave 81 T02 independent W5/W6 audit

**PASS within its local finite/characteristic-zero model. New extensions through W8 and all 118 T01 exceptional roots. HOLD global proof.**

Pinned checkout d8b90c1ecadac036fc0fdc9e2e0626ac85fd5b8e. Actual source T02 ran with Python 3, -B -O, exit 0. Original counts: finite W4-consistent 409, W5/W6 eliminated 233, remaining 176; generic W4 seven strata, four eliminated, three remaining.

Independent finite replay (python3 -B independent.py) uses multiplication of factors (1+X)^c(1+mX)^d, column echelon elimination rather than row RREF, computes kernel vectors independently, and constructs h_k from formal-series inversion whenever k>a. For h3 it restricts direct coefficient degrees (source includes formal zero columns when d=2, a permissible relaxation). For the rank-three normalized case, finite nonzero v2 scalar t falls into two square classes, and s runs over Fq. This matches exactly 409, 233, 176 and the per-shape source totals. No v3 square-normalization assumed.

The reciprocal identities follow by multiplying H E=1, using h1=0 and E_k=0 above degree a:
- h4=h2² for a=3.
- h5=2h2h3 for a<=4.
- h6=2h2h4+h3²−h2³ for a<=5.
For direct C,D, missing higher coefficient slots vanish; B's size 11 avoids a short reciprocal tail through W9.

## New generic extension

Replay: ERDOS_REPO_DIR=<pinned_checkout> python3 -B char0_extend.py <wave81_source>/w81_t02_w4_7strata_and_w5w6_attack.py

The exact calculation over Q[m]/f keeps a polynomial in s with coefficients in the residue field and normalizes t=1 after passing to an algebraic closure. This is permitted by homogeneous weight: any nonzero t can be rescaled by a square root of t^-1, independent of s. Eliminate only coefficient-matrix columns, maintain constraint polynomial gcd, and reduce solved higher coefficients modulo that gcd. All active coefficient matrices through the decisive weights were full column rank (see JSON); a rank deficiency would stop the extension rather than impose an arbitrary solution. Reproduce the earlier four eliminated strata. Two new eliminations:

- (3,11,7,5), f=21m²+35m+10: W6 imposes nonzero curve s²=...; W7 makes the constraint gcd 1.
- (3,11,6,6), f=5m²+12m+5: W7 forces s=0, W8 makes gcd 1.
- (8,11,13,4), m=-1 remains consistent through W9.

Thus 62/63 generic rank-three strata are inconsistent through W8, but specialization to every finite prime demands denominator/resultant certificates; seven-to-one generic reduction is not a proof of all-prime closure. Peer agent w81_m3m2 checked recurrence, normalization and gcd consistency.

## New T01 exception extension

Replay: python3 -B exception_attack.py <wave81_review>/w4/t01_ledger.json

All 118 exceptional root records attacked (distinct shape,q,m). Direct convolution and a joint W4/W6 system retain arbitrary W4 solutions; W6 depends linearly on active h4 once h2,h3 fixed. Reciprocal A tail obtained by series inversion. All 118 have rank-three M2; 110 with v3=0 were eliminated, 8 have a consistent system at s=0. Normalize scalar t=1 for v3=0: linear W4/W6 consistency is equivalent for any nonzero t by multiplying h4 and h6 by t² and t³. Exact result: 110 eliminated, 8 remain, including **all 76 q>307 eliminated**. All eight remaining are q<=307. The ledger and independent result are prerequisites to reproduce. This closes these 76 finite exception computations, not the global covering problem. Generic W7/W8 eliminations still need specialization census.

Original JSON path is a temporary checkout; no private queue read. No remote edits.
