# Wave 77 T02: independent residual-support audit

**Scoped PASS (new exact shortcut); global HOLD.** Actual standalone submitted finite-branch function completed all 20/20 branches (10 proper K0=0 points, both v3 classes under v2=0, maximum weight 8). The full T02 command, including Pollard-rho and bounded factorization of 45 residuals, was launched but had not finished at the audit cut; it only prints its summary at completion. We do not treat the unpublished output as a passing 41/45 replay.

## New necessary-support reduction, avoiding the large factorization

Independently recomputed all 48 quotient rings using the pinned W65 list of outside-K0 factors f, but direct binomial-coefficient construction of M3, M6, and their cross terms; low-level dense rational polynomial remainder arithmetic; cached determinant expansion; exact numerator-denominator LCM without primitive normalization; integer subresultant resultants. The resulting 48 nonzero augmented-minor GCDs give exactly 45 residuals >1 after stripping primes ≤19. Forty-seven residual values are perfect squares (including the three units); row 4 is the sole nonsquare. The result is saved with full decimal integers in `residual-independent.log`.

Fix one such shape and factor f. Consider a proper prime q>max(shape), slope m≠0,1, with **K0(m)=f(m)=0**, v2=0 and v3≠0. Translation centering is valid by the scoped W76 centering theorem. All 48 f are primitive, and the complete set of integer LC(f) primes is {2,3,5,7,11,13}. Quotient remainder reduction over QQ introduces denominators only at these leading-coefficient prime divisors (input coefficients integral; polynomial long division divides by LC(f), and all subsequent operations are sums/products/remainders). Therefore for q>19, evaluation at a root of f modulo q commutes with all operations and clearing denominators preserves vanishing.

The selected cofactor vector v of M3 (3×3 signed minors) is a polynomial kernel vector modulo f, verified in every row. If it becomes zero at m mod q, every quadratic RHS term and hence augmented minor vanishes automatically, so that characteristic is conservatively retained. Otherwise the specialized nonzero 3×3 minor proves rank ≥3, and since M3 has a nonzero null vector the rank is exactly 3. Thus a nonzero weight-three solution is a nonzero field scalar times v; dividing its weight-six equations by the square of that scalar gives the same necessary consistency of the active M6 columns and quadratic RHS. Weight-four or five terms cannot enter weight six when weights one and two vanish, and any short A/B with degree <6 has reciprocal h6=h3², so its contribution is included explicitly. For C/D with degree <6 the corresponding elementary coefficient is identically zero. Consequently every augmented full-column minor vanishes at m. Each integer numerator polynomial shares f's root, so q divides its integer resultant with f. The GCD of all these resultants is divisible by q. Since q>19, stripping primes ≤19 leaves q dividing the residual R.

The independent unstripped integer resultant S=Res(K0,f) is nonzero over QQ because f is a factor outside K0. A common finite root forces q|S even when a leading coefficient vanishes; the usual resultant vanishing implication still holds. Thus q must divide gcd(R,S). We computed all 48 exact gcds: **47 are 1; only row 46 is 529=23²**. A direct evaluation over F23 shows row 46 has no simultaneous K0=f root. The only q23 common roots among the entire 48 are at row 29 and row 36, which both have gcd(R,S)=1 and are therefore excluded by weight six in the stated branch. No factorization of the large residuals is needed, including all four unresolved W77 composite squares.

The small proper q≤19 are exactly eligible q in {13,17,19}. We directly scanned every m in {2,…,q−1}, including m=−1. This yields seven proper common roots, all in the verified ten W73 keys and both v3 branches are excluded by the finite replay. Hence **for every proper prime and slope m≠0,1, no v2=0,v3≠0 cover specializes any of the 48 outside-K0 factors**. This is not an all-H3-support theorem: it says nothing about generic factors in K0, isolated bad-characteristic rank drops not captured by an f, or v2=v3=0 at other keys. It does not invalidate the known v2≠0 local covers or resolve B1–B5. The separate 20 finite branches remain scoped.

## Factorization/primality caveat

A separate bounded exact-square-root factor search reproduced 37/45 fully split residuals under SymPy's probable-prime oracle; unresolved rows here are 30,32,36,37,38,40,45,47. All reconstructed products are exact. This search uses different limits/strategy from W77 and the lower completion count is not a counterexample to its reported 41. It identifies 73 distinct factors called prime by SymPy, nine above 64 bits. Neither the original T02 code nor our bounded factor search certifies large primes deterministically: SymPy's isprime uses strong BPSW beyond 2^64; exact reconstruction does not establish that these factors are prime. Formal prime certificates (e.g. recursively verified Pocklington/ECPP) would be necessary for an exact all-prime-factor claim. Importantly the new intersection result does not depend on primality assumptions, and the unresolved composite factors have no bearing on this particular f-scope obstruction. The original T02 gate checks only the summarized branch/complete counts, not factor-product artifacts or prime certificates.

## Reproduction

With BASE the pinned review checkout's `erdos-203/astra63-frontier/waves48-63-audit-notes`:

    python -B -O check_k0_h3_intersection.py "$BASE"
    python -B -O check_residual_independent.py "$BASE" > residual-independent.log
    python -B -O check_small_k0_f.py "$BASE"
    python -B -O check_intersection_certificate.py "$BASE" residual-independent.log finite-branches-live.json
    python -B -O factor_square_roots.py residual-independent.log

Finite branch JSON produced directly from submitted T02 function `verify_20_ordinary_branches(BASE)` at the clean pin. Exact logs retained. No claims of complete original release-gate replay. **#4 stays OPEN; PR #2 HOLD.**
