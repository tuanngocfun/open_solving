# H3 algebra audit, Wave 74

**Scoped arithmetic PASS; theorem/Issue #4 HOLD.** The supplied Track 01 driver runs the already-derived W73 factor replay and structural regressions, checks the 511 root keys and sharp-grid partition, and checks one F13 witness. It does not independently execute the new claimed symbolic identities, full characteristic-specific support analysis or branch-union necessity. These are separate proof obligations, not consequences of an 8/8 unified gate.

## Correct reciprocal moments in the seven affected W5/W6 branches

The W65 generator treats A/B complete homogeneous Lagrange moments as if their coefficients vanish above cardinality. This was already identified as invalid in W66. For A of size 4, centered h1=0, the reciprocal relation gives h5=2h2h3. For |A|=4 or 5 and h1=h3=0, it gives h6=2h2h4-h2^3. Neither is identically zero. W5 and W6 masked the inactive A moments rather than moving the recurrence expression to the RHS.

In the 39 rows with retained composite R4 cofactor, exactly rows 2,3,4 need the W5 correction, and rows 2,3,4,6,7,8,9 need the W6 correction. The new script restores the terms in the original pinned computation while verifying the original exact input witnesses. For all seven, fresh nonzero-v3 gcd, zero-v3 gcd and their lcm remain 1. Thus this correction produces no newly retained primes **within the v2≠0 branch arithmetic of those cases**. It does not settle the v2=0 branch or prove that the overall support reduction (normalization, all rank exceptions, characteristic and slope completeness) is sound.

R4 branch-lcm identity itself is elementary for positive integers: prime valuations of lcm(gcd(R,S),gcd(R,T)) and gcd(R,lcm(S,T)) coincide. That identity does not show S,T are necessary supports. Likewise the adjugate W4 equation is an identity for the selected square M4 submatrix and its selected RHS, not all five augmented rows over Q at an H3 factor root.

## Exact all-61 M3 content diagnostic

The 48 factor rows of W65 are not the same as the 61 canonical shapes. The two W74 missing per-row determinant-content primes were reproduced: row 1 has 5 and row 4 has 7 absent from their respective ledgers. They are globally listed and are too small for a proper distinct B of size 11, so no proper sharp-grid cover is missed on that account. The 48 rows have square M3; the 9 d=2 shapes use a rectangular 4x3 active matrix and require simultaneous-minor analysis.

Across all 61 shapes, the additional resultant suspects from rectangular d=2 matrices contain 17 distinct primes outside the historical global 170. Direct Frobenius gcd over each finite field confirms 18 admissible rank-drop roots (17 primes), exactly one with K0=0: (3,11,10,2), q=35837, m=27245. The other 17 roots fail the sharp-grid K0 necessary condition. These diagnostics are outside the original 48-factor ledger, not evidence that an existing 48-row source arithmetic check failed. The coefficient-content/resultant script enumerates a candidate superset, not all exceptional support for every weight or every other branch.

The surviving K0=0 extra candidate was checked with the pinned Wave67 independent ordinary-polynomial remainder method (SHA-256 verified), including primality by direct trial division. At this point centering is invertible and nullities at w2,w3 are 1,1; all subsequent active matrices have full column rank. Failure weights for (t,s)=(1,0),(0,1),(1,1) are 4,6,4, respectively. By weight homogeneity, weight 4 forces t=0; weight 6 then forces s=0; induction gives monomials, contradicting distinct roots. Thus **the scoped proper centered local candidate is eliminated**, not a cover or global result. For a/b invertible and M1 C/D invertible, independent translations center A and B; the weight-1 conditions then center C,D. This is the same proper sharp-grid model as Wave67.

## Reconciliation with previous work

Wave74's driver reports 9 unresolved among its ten residual candidates because it checks only one witness. The prior pinned W67 independent review already classified all ten scoped cases (5 eliminated, 5 surviving, 552 directly checked normalized covers). Label the nine as not reclassified by this particular driver rather than resetting the established scoped status. Do not claim full arithmetic or geometric support completeness from these diagnostics.

## Reproduction

Run from arbitrary paths with the original SHA-pinned W65 generator, W73 ledger, and W67 polynomial checker:

- `python -B -O check_reciprocal_branch.py GENERATOR LEDGER`
- `python -B -O check_h3_det_content.py GENERATOR LEDGER`
- `python -B -O check_d2_extra_case.py W67_CHECKER`

Keep Issue #4 open: unresolved v2=0 support, characteristic-dependent rank and normalization scope beyond these checked matrices, and global compatible lift.
