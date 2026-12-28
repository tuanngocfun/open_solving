# Wave 76 H3 algebra and centering — scoped PASS, global HOLD

## Replayed submitted tracks

**T03 PASS (full unmodified run, Python -B -O).** All 61 canonical shapes; deduplicated boundary cases 41 = 16 trivial full diagonals + 25 Cauchy–Davenport exclusions, 51 variable incidences. Eight older large resultants are now factored, max 284 bits. All 61 proper-prime/shape resultant tests yielded no common root; 511-ledger counts matched. No large cofactor remains in this restricted centering calculation.

In the code, K0 content is computed but not explicitly checked for large prime divisors before replacing K0 by its primitive part. That is a real completeness-check omission in generic code: a content prime can make the original polynomial identically zero even where its primitive part is nonzero. For the actual 61 shapes, however, our independent exact audit below proves the omission has no consequence.

**T01:** live Steps 1–3 give 61 canonical shapes, 48 inherited outside-K0 factors, 13 shapes with no such inherited factor, 17 gcd-degree exceptions; 511 roots / 413 proper / 10 proper K0=0 points, 5 W6 eliminations and 5 W6-consistent points. The active-column correction properly removes nonexistent A/B reciprocal moments and C/D elementary coefficients, restores short A/B h6 = h3², preserves numerator content rather than primitive-normalizing, and tracks possible leading-coefficient primes separately. The QQ quotient denominators introduced by reduction are powers/products of the factor leading coefficient, so the latter must be considered separately when transferring to finite fields. The chosen cofactor vector is only a spanning vector when its specialized reduction is nonzero and rank remains three; when it vanishes, the vanishing resultant conditions conservatively retain the special characteristic, not exclude it.

The full unmodified generic 48-factor audit completed with exit 0, elapsed 212242 ms (Step 4 209877 ms). It confirms 0 no-generic-rank3 rows, 0 zero-augmented-minor rows (repair of Wave75), 48 rows with gcd>1, 45 residuals >1 after stripping primes <=19, LC exception primes [2,3,5,7,11,13], observed small content primes [2,3,5,7,11,13,17]. **The T01 source still lacks semantic fail-closed assertions for claimed row counts and outcomes**: it prints the counts of zero augmented rows, no-generic-rank rows, status counts, and residual factors without requiring the expected counts or requiring them to be empty. It also truncates detailed residual output to 15 rows and never factors/validates all large residuals or exceptional LC primes. The declared open obligations remain (17 common-factor shapes, including (3,11,6,6); complete prime characteristic and w≥7 branches; v2=v3=0 beyond the finite keys). A successful subprocess exit indicates the computation ran, not that mathematical coverage is complete.

## Independent centering certificate (no SymPy resultant)

`check_centering_independent.py` builds K0 and M1_CD from binomial coefficients, convolves the 2×2 determinant, removes only rational factors m and m−1, and checks both polynomial contents. It independently computes every resultant by integer Bareiss elimination of its Sylvester matrix with exact divisions, with trial division by the eight primes ≤19, requiring the remaining cofactor to be exactly 1. For every prime q>max of each shape occurring in the primitive resultant, evaluates the **original** K0 and determinant on all m=2,...,q−1 (including m=−1). This yields 61/61 resultants, 8 >140 bits, max 284 bits, and exactly 61 proper-prime/shape tests without common roots. K0 content primes [2,3,7,11,13,17], M1 determinant content primes [2,5,7,11,13,17], each ≤ respective shape max. Thus no content exception was suppressed for the actual universe. This certifies the restricted all-prime centering theorem for q>max with K0(m)=0 and m≠0,1, not the entire H3 proof.

## Independent ordinary polynomial finite branches

`check_v2zero_ordinary.py` uses the pinned W67 ordinary-polynomial remainder oracle (without its earlier classifier) instead of reciprocal coefficients. For all ten proper K0=0 keys in the W73 ledger, independently verifies full centering rank, one-dimensional M3 kernel and W6 consistency with active columns. Confirms 5 eliminated / 5 W6-consistent.

**Additional completed scoped result:** `check_v2zero_all_branches.py` exhausts both v3 branches for all ten proper K0 roots in the pinned W73 finite ledger. It derives the key universe from the ledger and tests K0 by direct ordinary remainders, requiring ten distinct keys. No external list of desired eliminations is used. It checks M1_CD invertibility for each key; since a,b are nonzero in Fq, A/B can be centered by translations, carrying C,D by the corresponding diagonal translations. The first coefficients of C,D are then forced zero. Under v2=0, weight-two reciprocal/elementary zero is exactly zero in ordinary coefficients: h2=e1²−e2, and e1=0. Similarly h3=e3 given e1=e2=0; ordinary signed elementary sign cannot alter whether the coefficient vanishes.

For a set X of distinct elements, define its ordinary monic root polynomial P_X. Covering A×B by the two directions is equivalent to the polynomial P_C(X+Y)P_D(X+mY) having zero remainder after division by both P_A(X) and P_B(Y): the remainder has individual degrees <a,<b, and vanishing on their distinct full product grid forces polynomial zero by interpolation. Assign weight j to the j-th signed elementary coefficient of each polynomial. In the homogeneous relation, remainder terms of XY-total-degree c+d−w have coefficient weight w, so later coefficients cannot alter earlier equations and active weight-w variables enter linearly. A zero weight-one and two state yields at weight 3 one-dimensional kernel; both v3=0 and all q−1 nonzero scalars are enumerated explicitly (no cube-root/projective assumption). At each following weight, solve the exact finite-field affine linear system, enumerate its entire free-variable space; the state-count cap is an explicit runtime error, never a pass. If a polynomial reaches its full degree with fewer than that many distinct roots in Fq, the state may be discarded immediately, since later weights cannot change any of those coefficients. All states eliminated before a weight requiring full general higher-degree search.

All 20 branches (two for each of the ten keys) eliminated by weight ≤8, with the five previously W6-consistent nonzero-v3 cases as follows:

| (a,b,c,d) | q | m | nonzero-v3 initial states | highest nonzero state count | eliminated by |
|---|---:|---:|---:|---:|---:|
| (6,11,9,6) | 17 | 9 | 16 | 272 | w6 |
| (8,11,14,3) | 17 | 9 | 16 | 16 | w4 |
| (8,11,11,6) | 17 | 9 | 16 | 272 | w6 |
| (8,11,9,8) | 19 | 10 | 18 | 342 | w8 |
| (10,11,11,8) | 19 | 10 | 18 | 342 | w8 |

The larger q=2111 branch also fully enumerated all 2110 nonzero scales and found zero states at w4. All finite keys in the v3=0 branch separately eliminated. This is independent algebraic confirmation (and more focused diagnostics) consistent with W67's finite local geometry result. It closes the five W6-survivor follow-up in the **v2=0/v3≠0 branch at these listed keys only**, and the v2=v3=0 branch at these keys only. It does not exclude other finite characteristics, slopes, the 552 genuine local covers (they may have v2≠0), or unrestricted global covering systems. It does not resolve the W76 source's generally open sub-branch B or the 45 residual factor-support obligations.

## Reproduction

Run original scripts with ERDOS_REPO_DIR set to the pinned repository at `6f0d55236d40769fbd259e2c689ec99a5e0363c3` and Python -B -O.

    python -B -O check_centering_independent.py
    python -B -O check_v2zero_ordinary.py BASE
    python -B -O check_v2zero_all_branches.py BASE

BASE is the repository's `erdos-203/astra63-frontier/waves48-63-audit-notes` directory. Associated logs retain actual counts.

**Recommendation:** publish scoped centering pass and finite branch certificate in the draft audit branch. Issue #4 remains open; no global merge.
