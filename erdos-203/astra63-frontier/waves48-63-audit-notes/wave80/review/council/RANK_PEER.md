# Independent W4 rank-three peer review

**PASS for the finite necessary-system obstruction.** Independent replay (stdlib only): `python -B -O rank_peer.py`, output `rank_peer.json`. Rather than the primary audit's binomial formula, prescribed kernel, and Gaussian elimination, this check constructs the homogeneous polynomials by iterative multiplication of linear factors, forms the actual signed-cofactor kernel of the rank-three matrix, verifies proportionality to the stated kernel, and calculates ranks by exhaustive modular determinant minors.

The same 61 shapes, all proper primes through 149 and legal K0 slopes reproduce every per-shape subtotal: **1,403 inconsistent, 218 consistent, total 1,621**. No kernel proportionality failures. This is an independent arithmetic corroboration, not a larger-prime completeness claim.

Math scope: for centered reciprocal A and B, elementary e2 and reciprocal h2 have opposite signs; direct C/D coefficients retain their signs, as verified by the cofactors. At total weight four, the only nonlinear surviving contributions are pairs of weight-two coefficients, since weight one is zero. In the case a=3, H(t)E(t)=1 with e4=0 implies h4=h2²; for B size 11 no such correction is needed. Direct coefficients of C and D of weight four are zero when set size is below four. The independent enumeration handles all these degree restrictions.

At rank three, v2=t h with t any nonzero scalar. The augmented W4 RHS scales by t² because the known reciprocal tail and pair terms are all quadratic. Scaling the unknown weight-four coefficients by this nonzero square is invertible regardless of whether t is itself square or nonsquare. This is not a group-dilation orbit normalization assumption.

An inconsistent system excludes a local cover within the stated centered proper-prime branch; a consistent necessary system is not an existence proof. No global covering conclusion, no issue closure. Remaining target: exact resultant analysis of augmented W4 minors and all rank-drop strata, then higher weights and realizability checks for retained cases.
