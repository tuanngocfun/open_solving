# Independent Wave35 per-prime schedule council

**CONDITIONAL PASS.** Exact reconstruction of the schedule transfer, not a fresh proof of inherited model envelopes. No proof of Erdős #203; no automatic q5/7 or other debit.

## Source and arithmetic audit

The verifier is adapted from the earlier independent source-decomposition checker; it does not import the current producer, prior_reprice, or its verification implementation. It reads the archived W27, W28, W23 and W24 moment decomposition files. It reconstructs the lower bad-touch/geometry/diagonal deductions and restores the four invalid minima at 211, 257, 317, 389 to the conservative raw charges. It independently recomputes the finite local coefficient for q<500 by enumerating n=2,…,2q+2; this is sufficient because the successive differences beyond 2q+2 are negative for delta<1/2. The old moment recovered from its rounded-up old charge exceeds the source moment by at most one integer unit at scale S=10^24. All 1,726 rows match the selected per-prime delta and prime sequence. A separately implemented odd-only sieve reconstructs all 3,001,134 primes through 50,000,000.

Numerical replay:

- old finite selected charge: 980757559243053220517312/S
- new finite charge: 754572195533320446713981/S
- positive incremental moment: 98370284092903781385354/S
- finite suffix raw: 6112578988114595885174/S
- analytic remainder: 301185960243866367184/S
- suffix charge: 96624382224309120468643/S
- **global 2100755294792011574053623/S**, exactly Wave35 direct.
- No claim of optimization over all conceivable schedules.

## Sign and compatibility of transfer

Changing a predecessor cap D_r upward multiplies each generic nonnegative pair weight by support-dependent factors. Let h(x,y) be the static attenuation of an allowed pair, independent of the changed distortion factors, and bounded in [0,1]. Invalid generic shapes and omitted diagonals have attenuation zero; geometry improves by nonnegative coefficient reduction. Then, for new unattenuated weights w_new >= w_old,

sum h w_new <= sum h w_old + sum (w_new - w_old).

The positive increment on the right is a full generic positive sum, so one may bound it by the fixed 101-prefix wheel upper times the difference of unrestricted products, with fixed C_eff and stage factor 1/(q−1)^2, conditioning on higher-prime valuation pairs. Changed primes are >=211 and remain units modulo385. This is not an Euler ratio applied to a filtered sum. It works only if every pinned old moment is a bound on the positive static envelope, not merely true old-law expectation. Source choices have that intended interpretation: raw corrected cross-upper winners and static affine/diagonal bounds, not the old invalid minima or an old-law-only Scarf optimum. W24 producer coefficients, W30-S9 lower bad-touch corrections, wheel/rho uniform caps, B0b and Model B transfer remain inherited proof obligations, not end-to-end freshly certified by this replay.

## Infinite suffix for delta=37/100

For z=1/(r−1), F(r,D)=1+3Dz+2Dz^2. Here D=100/63. With k=5 the binomial expansion of (1+z)^5 has linear coefficient 5>=300/63 and quadratic coefficient 10>=200/63, with higher coefficients nonnegative. Thus F(r,D)<=(1−1/r)^−5.

The prior Rosser–Schoenfeld Theorem 7 argument (1962, equations (3.25)-(3.26), independently checked in Wave33) gives the Mertens product-ratio bound
  product_{X<r<=t}(1−1/r)^−1 <= (579/577) log(t)/log(X)
for X=50M and t>=X. Raising it to the fifth power is justified, rather than keeping exponent four. The crude exact log(X)>17 certificate follows from e<11/4 and 11^17<X*4^17. For t>=X the integrand log(t)^5/t^2 decreases, since the derivative has sign 5−2log(t)<0. Replacing primes by all integers and applying 1/(q−1)^2 <= (X/(X−1))^2/q^2 yields by integration by parts:

  integral_X^infinity (log(t)/log(X))^5 t^−2 dt
    = [1+5/log X+20/log² X+60/log³ X+120/log⁴ X+120/log⁵ X]/X.

Replacing log(X) by 17 in the denominators is upward. Model B suffix attenuation R is the inherited uniform bound over unit multipliers modulo385, unchanged by varying these larger predecessor primes. The local continuous coefficient is exactly 1/[4 delta(1−delta)], i.e. 2500/2331; no factor from the original delta remains.

This supports the claimed direct schedule number **conditionally**, not proof of a global budget <1, not a pointwise transfer using unconditional alpha_r. See earlier Wave33 primary-source reference: Rosser–Schoenfeld, *Approximate formulas for some functions of prime numbers*, Illinois J. Math. 6 (1962), 64–94, https://doi.org/10.1215/ijm/1255631807.

## Replay

From the audit root:

```sh
python3 -B -O w38audit/out/schedule/council/verify.py
```

Only Python stdlib, integer/Fraction arithmetic, archived earlier-wave source files and pinned ledger inputs. No floating arithmetic or bare asserts. This is an independent verification artifact; no external action.
