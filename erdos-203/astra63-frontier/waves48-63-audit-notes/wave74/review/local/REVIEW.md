# W74 independent H3 local review

**Scoped PASS of W74's 511-root preliminary sieve, HOLD global and Issue #4.** Fresh independent coefficient computation using integer binomial coefficients, duplicate-resistant bijection to the hash-pinned W66 cache, and exact comparison of all ten residual cases to the W67 list succeeded. All 12 full-diagonal cases are trivial covers outside the proper-diagonal geometry, **not** exclusions. The remaining 489 cases before the residual list are genuine size/geometric/polynomial exclusions under that local model.

## Geometric necessity

For the sharp-grid question, A, B, C, D are subsets of F_q, with sizes a,b,c,d and c+d=a+b-2, and the distinct directions x+y and x+my have m != 0,1. A cover is A×B contained in x+y in C or x+my in D.

- If a set size exceeds q, no distinct-set model exists. If C or D is the whole field, coverage is automatic and outside the proper-diagonal model.
- If A is the whole field and C,D are proper, put U=F_q minus C and V=F_q minus D. A point with both diagonals absent exists whenever B intersects (V-U)/(m-1). Cauchy-Davenport gives |V-U| at least min(q,2q-c-d-1)=q-b+1, so such intersection is unavoidable. For B the whole field, use A intersecting (mU-V)/(m-1) and the same argument.
- If c=q-1, the missing value s of x+y gives at least a+b-q=d+1 points of A×B on that line by inclusion-exclusion. Their x+my values are distinct since m≠1, impossible to fit in D. For d=q-1, the symmetric argument with m≠0,1 applies.
- For proper sizes, the polynomial P_C(X+Y)P_D(X+mY) has total degree a+b-2 and vanishes on A×B for a cover. The bivariate grid coefficient identity forces its coefficient of X^(a-1)Y^(b-1) to vanish: divide each evaluation by the product of nonzero differences in its distinct set and sum; all lower-degree monomials vanish and the target coefficient survives. The coefficient is independently evaluated from the homogeneous leading product.

## Cumulative status correction

W74's "9 unresolved roots" is only unresolved by its new *weaker independent K0/geometry sieve plus one witness*. It is not the cumulative local result. The exact ten cases coincide with Wave67's fully classified centered proper-diagonal models. We freshly built and ran W67's earlier independent small-field enumerator, with output byte-identical to the committed log, and freshly ran the distinct polynomial remainder verifier for three larger-field exclusions. Both exited successfully.

| Row | q | m | Outcome / normalized covers |
|---:|---:|---:|---|
| 1 | 73 | 33 | excluded |
| 3 | 2111 | 357 | excluded |
| 4 | 13 | 2 | 6 |
| 4 | 71 | 61 | excluded |
| 13 | 17 | 9 | 120 |
| 21 | 17 | 9 | excluded |
| 21 | 17 | 15 | excluded |
| 24 | 17 | 9 | 120 |
| 26 | 19 | 10 | 153 |
| 39 | 19 | 10 | 153 |

Therefore retain **five local exclusions and five local cover parameter cases, 552 centered covers**, not one survivor plus nine cumulative unresolved. The existing W67 cover log counts relabelled parameter/dilation families, not necessarily geometrically inequivalent covers; two complementary pairings were already checked. None establishes a global counterexample. The 511 candidate census and local-to-global necessity are distinct obligations; independent local classifications do not close Issue #4 unless all normalization, branch and exceptional-prime arguments are valid.

## Reproduction

From the repo root, with this review directory available:

```sh
python3 -B -O check_partition.py .
b=erdos-203/astra63-frontier/waves48-63-audit-notes/wave67/review/derived-h3
g++ -O3 -std=c++17 -Wall -Wextra "$b/verify_small_geometry.cpp" -o /tmp/w67-local
/tmp/w67-local > /tmp/w67-small.log
cmp /tmp/w67-small.log "$b/small_geometry.log"
python3 -B -O "$b/check_large_q_remainders.py"
```

Logs in this directory contain the direct partition replay and exact W67 enumerator digest and case counts, plus remainder outputs. No claim is made of performing the W74 synthesis's separate symbolic coefficient identities; these are assigned to another reviewer.
