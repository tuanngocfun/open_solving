# Independent council: H3 rank drops, W75 T02 and algebra review

**GO for publishing the repaired, explicitly scoped 42-candidate exclusion in the draft. HOLD the original all-weight census, Issue #4, and a default-branch merge.**

## Positive arithmetic and proof checks

Reviewed both the repaired M2 driver and the pinned ordinary-remainder helper. Let the signed elementary coefficient of order j have weight j and X,Y weight 1. Since all polynomials are monic homogeneous in that weighted grading, long division by the monic P_A(X), P_B(Y) preserves grading. Thus the remainder coefficients in total X,Y-degree c+d-w have weight w, depend only on coefficients of weight <=w, and involve weight-w unknowns linearly with a constant matrix M_w. This justifies the basis calculation against zero background and the residual-plus-column decomposition, not just the numerical tests.

Proper positive cardinalities below q permit independent translations centering A/B. The exact rank check for C/D columns at w=1 forces their signed elementary coefficients to vanish. For each of the 42 candidates, kernel dimension 2 at w=2 and full active-column rank at *every* w=3,...,max(a,b,c,d) are checked. If the w=2 vector is zero, all higher coefficients vanish by induction; this gives monic powers with repeated roots, impossible for these distinct-set cardinalities. If it is nonzero, the weight-3 background vanishes. At weight 4, elimination of full-rank M4 leaves homogeneous quadratic constraints in kernel coordinates (z,y); evaluating three points reconstructs these constraints exactly. The resulting nonzero projective pair may have arbitrary scaling λ: all forced even-order coefficient vectors transform by λ^(w/2), odd-order terms vanish by weighted degree and uniqueness. Accordingly no square-root assumption about λ is needed. The step-6 inconsistency is invariant under such nonzero λ, so normalizing y=1 or choosing (1,0) covers every case.

A separate lightweight check directly parsed the original M2 output, the repaired proof output, and trial-prime log. Results:

- 42 unique candidate keys, 42 exact matching repaired proof keys.
- Sets of 35 primes in the original NEW rows, CHECKING rows, and explicit trial-divisibility log coincide.
- Largest prime 25,120,079,551,667; exact trial cutoff 5,011,993; all primes <2^64.
- Independently reconstructed roots of the first homogeneous quadratic via discriminant and Tonelli–Shanks (not SymPy polynomial factorization), including the projective point at infinity and other linear constraints. All 42 exact projective root sets matched: 17 with zero roots, 25 with two roots each (50 live projective points); logged all 50 failures at weight 6. This checks root-list completeness given the repaired driver's exact quadratic computations; it is not a second full recomputation of those residuals.

The corrected proof is mathematically sound in the given local, proper sharp-grid scope. The new mathematical benefit is exclusion of these 42 listed candidates, not reconstruction of a complete exceptional-prime theorem.

## Blocking issues corroborated

Original T02's calls into W67's fixed-nullity driver do not match (2,0,...) nullities, and logged all 42 exceptions rather than eliminations. This alone blocks an original-gate certification. Excluding nontrivial common polynomial factors from maximal minors before finite resultant-prime search is not a completeness proof. The omitted (3,11,10,2), q=35837, m=27245 is a concrete known counterexample to the search's coverage, even though its separate local elimination remains valid. Need include K0 common factors and leading coefficients, prove characteristic exceptions and projective boundary/degenerate slope branches, and retain all relevant per-shape old primes. No new heavy census rerun claimed here.

Algebra review independently provides additional P0 blockers: fixed-size augmented minors vanish with inactive columns; primitive-normalizing singleton determinants can erase integer-content primes; v2=0 finite checks mishandle short-set recurrence constants; and missing h4,h5 hypotheses. The example elementary vector (1,0,0,0,12) over F13 yields h4=1 despite h1=h2=0. The 41 distinct boundary cases partition into 16 full-diagonal trivial covers and 25 proper Cauchy-Davenport exclusions, not the source's 51 variable incidence /35 exclusion count. These are substantive mathematical scope errors, not cosmetic release notes.

The proper local fixed-cardinality Hensel result supplies no B1–B5 bridge without a global necessity proof. Keep the original source archival, attach the repaired evidence, and prioritize complete characteristic-support theorem and all v2=0 branches over another bigger numerical census. **PR #2 HOLD; #3/#4 OPEN; Erdős #203 OPEN.**
