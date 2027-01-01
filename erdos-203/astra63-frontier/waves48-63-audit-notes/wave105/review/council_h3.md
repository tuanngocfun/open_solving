# Independent Wave 105 H3 Council vote

**RELEASE** the finite local certificates and conditional algebraic theorem; **HOLD** the reduced-system-to-cover transfer and Issue #4. No proof of Erdős #203 or issue closure follows.

The r=1 calculation is valid with p prime, p≥5, N≥4, and A1≠0: row 0 and row 1 determine normalized b and S uniquely since their determinant is −2. Row 2 forces N mod p in {−1,0,1,2}. The full-row generating-polynomial identity separates these four cases; only N≡−1 survives, then cancellation gives (1+t)^(N+1)=1+t^(N+1). In characteristic p this holds precisely when N+1 is a p-power. If A1=0 the two pivot rows instead determine b=S=0, which solves every row regardless of N. Thus the nonzero premise is indispensable and not a consequence of the local-cover census.

The actual cover-to-full-moment connection follows from the Lagrange functional: for a nonempty set A, the coefficient of X^(|A|−1) in the remainder of X^j mod its root polynomial is h_(j−|A|+1)(A) for j≥|A|−1, otherwise zero. Multiplication of the identically vanishing cover polynomial by monomials and summation with Lagrange weights yields zero exact full moment rows. For the displayed balanced degree case c+d=a+b−2 the specialist coefficient formulas agree with that identity. Unlike signed elementary moments C and D, reciprocal A and B cannot be truncated at their cardinalities. A1 can be zero: translation of a proper nonempty A shifts it by |A|u, and the two cover-coordinate sets translate compatibly. Exactly 1/q holds for a translation-invariant family, not for the structured antipodal q11/q13 singleton samples. This does not establish that each reduced fixed-row r≥1 system is a consequence of the full rows under all normalizations.

## Independent council cover verification

A second, independently coded algorithm avoids graph matching entirely. A common nonzero dilation and separate translations normalize any 3-element A⊂F11 to {0,1,a}; slope m remains invariant. B is any complement of two elements (55 choices). For each normalized A,B and each m=2,...,10, enumerate all 2^11 C masks, compute the unique minimal D as the union of adjacent residue fibres, and minimize |C|+|D|. Also enumerate the 462 masks with |C|=5; |D_min|≤5 is equivalent to existence of a balanced 5+5 cover (extend D_min if needed).

Verified 4,455 normalized cases, 9,123,840 direct C assignments, and 2,058,210 balanced C assignments; zero balanced witnesses. For m=7 and 8 there are 33 normalized minimal-D covers each with c+d≤10 and minimum total 10; other seven slopes have minimum 11 and zero such covers. The witnesses are exactly consistent with survivor specialist examples. Normalized counts are not unnormalized multiplicities. This independently corroborates the stronger specific local (3,9,5,5) impossibility at all 9 slopes, even if the actual slope is not pinned. It decisively rejects the unqualified total-size ≤10 claim.

Evidence: council_h3_check.py and council_h3_check.json. Original run under python3 -B; output generated independently (not from specialist graph data).

## Remaining production blockers

- Exact local (3,9,5,5) impossibility may be cited independently of the reduced higher-weight model, but only once actual candidate identification is proven.
- Verify that all reduced row systems arise from the exact reciprocal equations with the intended normalization (including A1=0 and v2 singular branches).
- Accept selector repair and exact W105 48-row ledger; 511 roots, 218 live are not true-cover counts. The deterministic 170-prime proof relies on pinned earlier evidence, not a standalone W105 certificate.
- Strengthen Track4 PASS gate to require every stated mathematical conclusion, including higher-weight and broad-local scope where claimed; label actual complete scope. 
- Keep Issue #4 OPEN and PR #2 HOLD.

Optimized replay: python3 -BO council_h3_check.py also exited 0 and produced byte-identical JSON (cmp exit 0).
