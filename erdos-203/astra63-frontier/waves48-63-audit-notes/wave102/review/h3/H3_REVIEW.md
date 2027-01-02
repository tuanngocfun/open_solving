# H3 independent audit: scoped PASS, Issue #4 HOLD

**Prior source:** exact review commit `c66d7a22aaa848c04c52fe5e94de87047c4474e9`, `erdos-203/astra63-frontier/waves48-63-audit-notes/LOCAL_ALGEBRA_AUDIT.md`, and `wave65/source/02_all_k_matrix_step4/prove_all_k_step2_from_matrices.py` relative to that directory. The prior local-algebra audit explicitly requires applying the repairs to the original H3 implementations, redoing all 48 beta11 rows/cofactor supports, reproducing 10 LIVE_W6_SURV cases at higher degree, and deriving the matrix recurrence. W102 supplies stand-alone local-function fixtures rather than a complete renewed census; no original all-48-row executable/data/ledger is present in the 15-file package.

## Reproduced and expanded tests

Both `python3 -B independent_h3.py INPUT_DIR` and `python3 -BO independent_h3.py INPUT_DIR` passed:

- P0-1: 8,000 random branch instances, 112,000 primewise support checks, including negative and zero cofactors/constraints/rank exceptions. Test the logical disjunction separately from gcd/lcm. Sound when the listed per-branch constraints and exception factors are truly necessary for actual original H3 solutions.
- P0-2: exhaustive 8,257 pairs of coefficients over 14 prime fields from 2 through 43, including all degenerate `bq=0` cases and identically zero polynomial. Exact agreement with normalized projective enumeration.
- P0-3: 1,000 seeded independent polynomial products, expanded by repeated elementary multiplication in the square-zero-tag ring rather than using the subject's binomial coefficient extraction. Includes small/degenerate field cases and vanishing factors; actual directional factor degrees A,B at least 3. Exact agreement. The two tags cannot both be selected from the same factor; a genuine degree-5 coefficient remains a separate linear unknown, not a repeated-factor mixed term.
- Actual normalized matrix, not just leading-vector surrogate: 1,862 independent modular full-polynomial comparisons. Symbolic exact determinant and inhomogeneous base coefficient independently derived below.

The stock projective root formula and disjunctive support combiner are demonstrably correct within their finite-field/integer domains. They alone cannot show that applying them to the actual H3 row derivation is complete or that later arithmetic realization has been excluded.

## Exact all-k Step 2 determinant

Let `K(s,c+d-s,c,d)` be the coefficient of `x^s y^(c+d-s)` in `(x+y)^c (x+m y)^d`. For nonnegative c,d and nonzero m, set e=1/m. Divide this column by m^d. By choosing the number of x's from the second factor, the resulting first three rows s=0,1,2 are precisely
```
F(c,d) = (1, c+d e, binom(c,2)+cd e+binom(d,2)e²)^T.
```
Thus the exact normalized matrix has columns F(c,d), F(c-2r,d), F(c,d-2r), where each original exponent must be nonnegative. The D column requires the normalization m^(-(d-2r)), i.e., relative to a shared m^(-d) scale, multiply raw D by m^(2r), not m^(-2r). This makes the leading differences unambiguous regardless of variable-rescaling notation.

Subtract the first column from each of the last two. C-B has nonzero lower rows -2r and -r(2c-2r-1)-2rd e. D-B has lower rows -2r e and -2rc e-r(2d-2r-1)e². The resulting determinant is exactly

```
det = 2 r²(2r+1) e (1-e).
```

This is stronger than the first-order surrogate in W102, and the coefficient 2r²(2r+1) is validated. Over Q(e), r>=1, it has valuation 1. Over odd-characteristic fields, it is nonzero provided p does not divide r(2r+1) and e is neither 0 nor 1. The latter is the finite-direction degeneracy m=1, not an extra H3 exclusion. At characteristic 2 the half-polynomial notation is invalid and integer binomial values require explicit treatment. W102 did not itself derive the original normalization or discuss the e=1 specialization. The earlier W65 source already contains this determinant's first-order formula, so W102's rederivation is not a novel all-k obstruction.

For the inhomogeneous r=1 step, original A leading column is (binom(c,2),binom(c,3),binom(c,4))^T. Independent Cramer's rule gives numerator det([V(c),V(c-2),-A0])=c(c-2)(c-1)(c+1)/4. The denominator leading coefficient is 6. Therefore d1's leading coefficient is binom(c+1,4), as in W65, b1=-d1 and c1=0 at order e^(-1). This is a base-case check, not a proof of the full recurrence.

## Remaining gates

- Reintegrate P0-1/2/3 into the two original implementations; regenerate all 48 beta11 rows, now with prime-support unions and correct mixed/projective terms; run all 10 live W6 cases.
- Publish a proof that every induction term's valuation bound arises from the full matrix row convolution, including lower A/C factors, boundary cases at r=k, denominator exceptions and finite-field transfer. W102 assumes normalized leading vectors and verifies finite r examples; it neither proves the original inhomogeneous recurrence nor repairs the original proof/census.
- Do not confuse symbolic rational-matrix invertibility with eliminating all finite-field or arithmetic prime realizations.
- Both submitted H3 CLI scripts write output to hardcoded temporary subdirectories without creating them. Their selftests can pass if those directories already exist; the ZIP alone does not guarantee a portable clean-room invocation. This is distinct from mathematical correctness.

**Verdict: PASS local repairs and normalized determinant/base lemma; HOLD full H3, Issue #4 remains OPEN.**
