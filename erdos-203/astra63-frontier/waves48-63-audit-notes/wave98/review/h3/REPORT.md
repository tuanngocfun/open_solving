# Wave 98: independent local H3 QR-rank audit

**Scoped PASS. Issue #4 remains OPEN.** No incoming source changed. The supplied local selftest passed all five component checks. The independent oracle starts at q=3 (one additional prime relative to input) and extends the tested primes to q=127.

## Exact analytic identity

For odd prime q, let chi be the quadratic character, with chi(0)=0, zeta a primitive q-th root of unity, and tau=sum chi(x) zeta^x the quadratic Gauss sum. The indicator of nonzero quadratic residues has Fourier coefficient (q-1)/2 at zero. At nonzero frequency t the coefficient is (-1+chi(t) tau)/2 (depending on Fourier sign convention, the characters may be exchanged, which does not affect the determinant). The standard Gauss sum identity is tau^2=chi(-1)q: it follows from |tau|^2=q via character orthogonality and conjugate(tau)=chi(-1)tau. Each of the two nontrivial Fourier coefficients occurs (q-1)/2 times. Therefore

$$
\det M=\frac{q-1}{2}\left(\frac{1-\chi(-1)q}{4}\right)^{(q-1)/2}.
$$

For all odd primes q this is a nonzero integer; for q congruent to 1 modulo 4 the exponent is even. Consequently M has rank q over Q, and every (q-1)-row deletion submatrix has rank q-1. This is a theorem for the stated local QR incidence circulant, not a proof about the original H3 matrix.

## Executed independent evidence

Run `python3 -B independent_qr.py /path/to/incoming`; it imports the incoming Bareiss routines for comparison only, independently constructs the matrix via Euler's criterion and checks the closed determinant formula. It uses Fraction Gaussian elimination as an independently coded exact determinant/rank oracle and Gaussian elimination modulo 1000003 as a rigorous rank lower-bound oracle (full modular row rank implies full row rank over Q). The latter prime was verified by trial division in the audit.

- 13 primes q=3 through 43: independent Fraction determinants and ranks matched the spectral formula and incoming Bareiss results, all nonzero and full rank.
- All 279 single-row deletions over those 13 primes: independent modular rank and incoming Bareiss rank both q-1. In particular q=13 determinant 4374, all 13 deletions rank 12; q=43 determinant 155405248829421362125431, all 43 deletions rank 42.
- Additional 17 primes q=47 through 127: formula/Bareiss determinant and modular/Bareiss rank all match, 17/17. Rank for every row subset follows from full independence; no claim that these additional deletions were individually executed.
- 1,800 seeded random rectangular integer matrices, including zero-leading-column and duplicate-row cases: incoming Bareiss rank matched independent Fraction rank, square matrices also matched exact determinant.

## Scope and original proof obligations

The input's rank through q=43 is sound for its local QR circulant; the analytic identity supplies an all-odd-prime statement for that same matrix. It does not establish actual-prime transfer or the source-model rank condition in Issue #4. W97's council already identified necessary next checkpoints: freeze original polynomial/matrix conventions and derive branch support union; bind homogeneous projective roots and mixed RHS5 to original four-factor extraction with distinct factor indices; rebuild all 48 rows on complete certified prime supports and actual rank tests; derive all-k Step 2 including r=1 and characteristic/denominator exceptions; satisfy full joint-modulus actual-prime realization/obstruction. None is discharged by a QR circulant determinant. See the pinned W97 `review/h3_council.md`.

No new fixed-period exclusion, GE100 frontier unchanged 160/557, 397 unresolved. PR #2 remains HOLD; Issues #3 and #4 remain OPEN.
