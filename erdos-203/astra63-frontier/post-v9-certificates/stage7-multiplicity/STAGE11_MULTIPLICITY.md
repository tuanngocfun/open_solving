# Stage 11: noncube index-two multiplicity

In the same finite pure and noncube hybrid models and notation as the
[Stage-7 multiplicity note](NONCUBE_MULTIPLICITY.md), suppose every
fixed prime has index at most two.

1. If neither 73 nor 97 occurs, at least **two distinct** even-order
   index-two primes have \(P^+(e_p)\ge13\).
2. If none of \(73,97,313,409,457\) occurs, at least **five distinct**
   even-order index-two primes have \(P^+(e_p)\ge13\).

This is an extension of the conditional finite-cover obstructions, not
an exclusion of the unrestricted index-two family or a solution to
Erdős #203.

## Isolating stage 11

Start from the
[corrected, tail-refined noncube Stage-7 calculation](NONCUBE_MULTIPLICITY.md).
The certified reserve is approximately \(0.0057733650\).
The cumulative upper endpoints at stages 7 and 11 in the archived
odd-index-two wheel are \(2075167015778506\) and
\(2311153271829679\), both at scale \(10^{16}\). Their difference,
\(235986256051173/10^{16}\), is exactly the old additive upper
term at 11, including the analytic complement. Restore the old
off-anchor discounts from stage 11 before replacing this term.
For those discounts there are 50 genuine old rows
(\(e_p\le50{,}000\), excluding the reference-erased 23). Recompute
\(J,U,H,V\) by the old rules, with the old local \( (11/10)^2 \)
prefactor and the old conditional inflation at 7. Then
\[
 \frac{11080}{20736}(J+V)+U+H
 =\frac{250405710080944428713}{61826666101063253913600}
\]
bounds the give-back uniformly over every anchor configuration, including
the original downward rounding. This is separate from the old
stage-5 and stage-7 replacements.

## Bounding the replacement stage

At 11 the reference law still removes the line of 23. This line
contains the algebraic origin whenever puncturing at 11 is active.
An 11-primary hit has at most its original density when transverse to
the erased line; otherwise it has at most \(11/10\) times that density.
The new stage uses the same \(\delta_{11}=19/100\) and hence the same
pointwise conditional cap \(100/81\) relative to the unchanged
reference. Predecessor marginals and all later bounds are preserved.

The ordered-pair bound uses exact homogeneous triangular reductions at
the predecessor coordinates \(2,3,5,7\), with the same off-anchor
multiplier on the projected \(2,3\)-fibre. Here is the required puncture
accounting:

* At 5, if the exact intersection refines two mod-5 parallel rows
  into two equations, allow \(25/24\) inflation as in the erratum.
  The trigger cap is 1 for two equations, \(1/5\) for a single row
  transverse to the trigger, 1 for a single parallel row, and \(1/4\)
  when no row constrains 5. The first three caps use the separate
  pointwise \(5/4\) distortion bound. They bound absolute masses of
  both the pair event and its intersection with the trigger; they
  are not assertions of independence or of a conditional ratio under
  the distorted law. Two mod-5 transverse original rows have zero
  joint mass after puncturing.
* At 7, on an untriggered fibre the corresponding worst factor
  \(h_7\) is \(49/48\) for a parallel-refined intersection and 1
  otherwise. On a triggered fibre the worst factor \(g_7\) is 1 if
  the retained intersection is a single line transverse to the
  erased line of 71, and \(7/6\) otherwise. Indeed transverse
  single lines have uniform lifts, and the reference law on
  triggered fibres already omits the origin when the algebraic
  puncture is active. Since \(0\le h_7\le g_7\), integrating the
  affine envelope \(h_7+(g_7-h_7)\mathbf 1_{E_5}\) with the absolute
  bounds at 5 is valid also when both coordinates are punctured.
  The \(100/81\) stage-7 distortion is applied independently of
  this reference correction. If 7 is unconstrained, no extra factor
  is needed. No improved second-moment correction at the current
  coordinate 11 is assumed.

Enumerate all \(e=2^a3^b5^c7^d11^f\), \(f\ge1\), up to
\(D=4{,}000{,}000\) in the three order families. There are 321
genuine active stage-11 rows with \(i_p\le2\). For unseen rows, use
the same linear-increment inequality as at 7. The raw geometric
series for full and even index-two orders are respectively
\[
 \frac{11}{8}\frac54\frac76\frac1{10}, \qquad
 \frac14\frac54\frac76\frac1{10}.
\]
In the odd index-two family \(e\equiv11\pmod{12}\), so \(c,d\) are
both even when \(f\) is odd, and both odd when \(f\) is positive even.
Those two geometric terms sum to
\[
 \frac{25}{24}\frac{49}{48}\frac{11}{120}
 +\frac{5}{24}\frac{7}{48}\frac{1}{120}.
\]
Subtract all raw shapes through \(D\) and bound the remaining
contribution by multiplying by the worst-case factor
\((5/4)(100/81)(7/6)(11/10)(100/81)\).
No primality assumption is made for the unlisted raw shapes.

The verified finite charge is about \(0.01828406693\) and the smooth
tail at most \(0.0004128436273\). Subtracting both from the old
isolated charge, after the give-back, leaves the final reserve
\[
 \frac{135364881594206682638668616668650816575181910607}
      {20432572776249306063936419531543040000000000000000}
 =0.0066249553140\ldots .
\]
The exact fraction, rather than the display decimal, is used in all tests.

The outside bound uses the original single-row caps and analytic unseen
order envelope from the Stage-7 multiplicity note. Restrict the
ranking to \(P^+(e_p)\ge13\). The top outsider cap is still \(25/4536\),
for 313. Excluding 313, 409 and 457, the four largest are at
1129, 1033, 1249 and 1489 and sum to \(248340835/39406977792\).
Both tests are strictly below the reserve; the outsider-rank checker
also verifies that no unseen order can enter either top list.

## Replay

Keep all checkers from this directory together and run:

~~~sh
python3 -B -S check_stage11.py PATH/TO/stage7-addendum/replay
~~~
