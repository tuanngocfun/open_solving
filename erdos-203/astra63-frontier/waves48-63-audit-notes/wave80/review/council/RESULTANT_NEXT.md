# Exact generic W4 rank and a complete exceptional-prime route

**Finite symbolic calculation, not original-problem closure.** Reproduce from this directory:
```sh
python3 -B -O resultant_next.py > resultant_next.json
```
Uses SymPy exact polynomial arithmetic over each quotient field Q[m]/f, and reconstructs the W4 matrices and nonlinear RHS independently of the mod-q scan. Same 61 canonical shapes and centered rank-three M2 branch, as in RANK_NEXT.md. Remove only the forbidden factors m and m−1. Generic rank census:

| Generic M2 rank | W4 rank | Augmented rank | Factor count |
|---:|---:|---:|---:|
| 2 | separate | separate | 4 |
| 3 | 4 | 5 | 37 |
| 3 | 3 | 4 | 17 |
| 3 | 2 | 3 | 2 |
| 3 | 4 | 4 | 4 |
| 3 | 3 | 3 | 3 |

Thus **56 of 63 generic rank-three irreducible-factor strata are generically inconsistent**, seven are rank-consistent. This is a quotient-field statement; finite-field specialization can change ranks. The four generically rank-two strata need the separate local-cover analysis.

## Exact all-prime reduction (proof obligation and plan)

Fix a shape and a primitive integral irreducible factor f of K0, not m or m−1. Construct integer-polynomial W4 coefficient matrix A and normalized RHS b by the same coefficient extraction and finite-degree correction used in the finite scan. At a proper prime q and legal slope m0 with f(m0)=0 and M2 rank three, write the nonzero weight-two coefficient vector as t times the verified integral kernel vector. The nonlinear RHS scales by t², with no restriction that t be a square; scaling the W4 unknowns eliminates t². Cover existence requires consistency of A x=b over Fq.

Let r be generic rank of A over Q[m]/f. Every (r+1)-minor of A is divisible by f over Q[m], hence over Z[m] for primitive f by Gauss's lemma. Consequently rank(A(m0))≤r in **every** specialization satisfying f(m0)=0, even when rank drops further. If augmented generic rank exceeds r, enumerate every (r+1)-minor G of [A|b] not divisible by f. Any consistent specialization must have G(m0)=0 for every such G. Because f and G are coprime over Q[m], the nonzero integer resultant Res(f,G) is a prime-divisibility certificate: q divides this resultant whenever f(m0)=G(m0)=0 mod q. This conclusion does not require leading coefficients to remain nonzero mod q. In particular q must divide the gcd of the nonzero resultants over all such G. A single witness minor suffices for a conservative finite list; gcd across all witnesses improves selectivity.

Calculate exact integer minors, primitive integral f, and exact integer resultants using unreduced input matrices. **Do not** silently discard primes from rational normalization, polynomial content, or denominators of modular quotient-field row reductions. Using unreduced integer polynomials avoids those denominator pitfalls. If using denominator-cleared reduced minors instead, include every denominator prime in the exception set and verify the precise integer identity fQ+G R=constant; factorization and division certificates must include content. Nonzero coefficients of K0 are products of binomial coefficients with all prime divisors ≤ max(shape), so its content cannot vanish at a proper prime; nevertheless record and test content explicitly. Any repeated/specialized factors or leading coefficient changes must be handled on the actual finite-field K0, not by assuming squarefree factorization survives.

For each of 56 inconsistent strata, certify exact factorization of its resultant gcd, deterministically certify prime factors (recursive full n−1 Pocklington if feasible for >64 bits), enumerate all legal roots of f over each proper exceptional prime, and directly recompute K0, M2 rank and A/augmented ranks. Verify every retained root against original integer polynomial congruences rather than only a reduced symbolic expression. For a generic consistent stratum (7), a nonzero r-minor of A similarly certifies exact rank r outside finitely many exceptional primes. Since all (r+1)-minors of [A|b] are identically divisible by f, W4 is then generically consistent at those roots; this proves only a necessary-system statement, not a cover. Subsequent W5/W6 must exploit the affine solution space (and finite-set squarefreeness), without treating W4 consistency as existence. For 4 rank-two strata and finite M2 exceptional keys, use an independent separate branch.

The next high-value implementation is a compact per-factor ledger of r/s, primitive f and all relevant minors, their divisibility certificates and resultant gcd; this gives an exhaustive finite exception set for the 56 inconsistent strata. The present generic census does not yet compute or factor those integer resultants. Issues #3/#4 and PR #2 remain HOLD.
