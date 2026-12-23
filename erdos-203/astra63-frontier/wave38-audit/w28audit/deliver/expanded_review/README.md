# Expanded-base review and correct joint-support reprice

All numerical statements are conditional on the inherited generic Model B DFT upper bound, its first-moment envelope, and the unchanged genuine survivor-pair affine/directional improvements. These files do **not** certify a global theorem.

## Finding: the original joint h57 positive correction is not an identity

Let $D=20/17$, and write the prior 5/7 valuations of two candidate orders as $(a,b),(c,d)$.
The Model B kernel applies D **once** iff at least one of $a,b,c,d$ is positive:

```math
 K_{57}=\frac{D^{1_{a+b+c+d>0}}}{5^{\max(a,c)}7^{\max(b,d)}}.
```

The direct joint h57 Möbius expansion used in W21A01 and the nominal omitted head/expanded corrections applies endpoint factors $D^{1_{a+b>0}+1_{c+d>0}}$, then divides by $D$ when a common 5/7 coordinate is positive. It gives the wrong $D^2$ coefficient when one endpoint has only 5 and the other only 7. Example: $(1,0)$ versus $(0,1)$ produces $D^2/35$ rather than $D/35$. Thus the old correction can overestimate the amount removed from the generic envelope. It is not enough to clip a negative residual.

Diagnostic: on q11, the false direct joint expansion over a finite expanded rectangle reports $524732007109249192254774/S$ > the generic DFT upper bound $522427536734014740743671/S$. The valid direct finite residue-pair convolution uses one D and reports $522334242700003276792815/S$, **below** the DFT upper. This isolated discrepancy falsifies the direct positive expansion; it does not by itself falsify the DFT value.

## Repair via disjoint bad-support cases

Let A be finite known bad candidates with neither 5 nor 7 in the order, B the remaining finite known bad candidates, and U the finite expanded generic census containing all A and B. Use the exact Model B kernel K, symmetric in its two endpoints.

The union of ordered pairs touching at least one bad candidate has mass

```math
 [2K(A,U)-K(A,A)]+[2K(B,U)-K(B,B)]-2K(A,B).
```

This is inclusion-exclusion: the two bracketed sets overlap exactly on $A× B$ and $B× A$. All terms can be computed exactly through positive gcd divisor coefficients and clipped base exponent kernel.

* Case 1 (= A): since the A endpoint has neither 5 nor 7, their gcd contributes nothing. Put D on generic other endpoints containing either 5 or 7. Use only $d_{\mathrm{odd}}$ primes $\ge 11$.
* Case 2 (= B): because the B endpoint contains 5 or 7, union distortion is always D. Do not weight either endpoint by D at 5/7; use ordinary Euler totient gcd coefficients there; put the one D outside the summation. Prior primes ≥11 retain the justified independent inverse-D weighted gcd factors in both cases.
* The overlap $K(A,B)$ is evaluated with case 1 coefficients, weighting B endpoints by D. **Subtract** both ordered cross directions once. There is no independent extra divisor/base subtraction from the malformed original correction.

Build U using all odd supports seen at E=5M and independently extend 2/3 exponents to the rectangle $0\le a\le24$, $0\le b\le16$. Each admitted generic candidate in U occurs once and U is a subset of the original infinite generic family. No extra bad status is assigned. For each divisor, the base kernel $f(A,B)=\rho(\min(A,4),\min(B,2))/(2^A3^B)$ has the exact nonnegative mixed prefix decomposition, including boundary tails via telescoping. Therefore `C1+C2−cross` is the actual lower deduction from $U\times U$; as all pairs have positive kernel, it is no larger than the infinite bad-pair deduction. Sum exact fractions, floor once, subtract from the inherited generic DFT upper. Independently retain the original genuine-survivor affine/directional savings, use the original safe first-moment cap and recompute Scarf with $\delta=3/20$ and exact upward ceiling. No DP1 is used. Verify the residual generic envelope after removing all finite bad pairs is at least the old lower-rounded generic head contribution.

Direct check at q11 E=5M, independent all-order-pair sum using a common exact integer denominator: 1396 orders, 1523 admitted candidate branches and 1186 bad. The exact direct expression agrees with the C1/C2 prefix calculation as a rational number, floor $420601489669534947395194/S$. See q11_pair_identity_check.py/log.

## Reproducibility and scope

Run with Python stdlib (all actual arithmetic integer/Fraction):
- `python3 -B -O head_correct_joint_reprice.py ../prior_w21` (full q11/13/17/19/23 conditional reprice; arguments after prior directory restrict stages).
- `python3 -B -O q11_pair_identity_check.py ../prior_w21` (independent finite original q11 check).
- `python3 -B -O q11_independent_wheel.py` (correct direct residue finite generic check).
- `python3 -B -O q11_check_generic.py ../prior_w21` (diagnostic false joint h57 expansion only, not a valid generic lower).
- `python3 -B -O check_expanded.py` (checks original nominal arithmetic and conservative tail clamp only; **superseded**, do not use as proof).

The exact repaired rows must replace the old W21A01 q11–23 rows, and must not be added to the nominal gains from the prior malformed h57 subtraction. A complete global release additionally needs the same support-law repair wherever direct h57 corrections reoccur, plus independent verification of generic upper and survivor envelopes.
