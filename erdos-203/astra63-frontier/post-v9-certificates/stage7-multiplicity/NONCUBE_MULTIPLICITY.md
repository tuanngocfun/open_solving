# Noncube index-two outsiders: a tail refinement and two multiplicity bounds

Write \(e_p=|\langle2,3\rangle\bmod p|\) and \(i_p=(p-1)/e_p\).
An *outsider* here is an even-order index-two prime \(p\) with
\(P^+(e_p)\ge11\). These are partial results about the covers used in
Erdős #203, not about all ways of obtaining composite values.

In a finite pure cover or a finite noncube hybrid cover in the model of
the Stage-7 addendum, assume \(i_p\le2\) for every fixed prime.

1. If neither 73 nor 97 occurs, at least **two distinct outsiders** occur.
2. If none of \(73,97,313,409,457\) occurs, at least **four distinct
   outsiders** occur.

There is no imposed cap on the orders or on the number of primes. The
finite cutoffs below separate enumeration from rigorous analytic tails.

## Refining the stage-7 tail

Start from the [puncture erratum](../../stage7-addendum/erratum/PUNCTURE_ERRATUM.md), keeping the
corrected finite cap through \(e=50{,}000\), its budget ledger, and the
same reference laws. Extend only the linear increment estimate of the
original Stage-7 certificate. Enumerate the original three families of
raw stage-7 order shapes through \(D=4{,}000{,}000\); each permitted
\((i,e)\) gives at most one candidate \(p=ie+1\).
Test primality and the joint order via \(2^e=3^e=1\bmod p\) and the
maximal proper divisors \(e/r\) for prime divisors \(r\mid e\).
This gives 1,041 raw shapes through \(D\) and 132 additional genuine
rows in \(50{,}000<e\le D\). Use exactly the original geometric sum
minus all raw shapes through \(D\) for the remainder, multiplied by
\((5/4)(7/6)(100/81)\). Distinct pairs \((i,e)\) are counted even if
their orders coincide.

For each enumerated single row, let \(t_p\) be the original six-anchor
Bonferroni survivor cap on its 2- and 3-primary predecessor fibre. The
fibre is uniformly projected to mod 16 and mod 9, so this is the same
anchor rule as in the stage-7 certificate. Use it as an unnormalized
off-anchor indicator: the old base has already paid for the entire
six-anchor union, and no kernel is renormalized. Let \(f_5=5/4\) if
\(5\mid e_p\), and \(f_5=1\) otherwise. Set \(f_7=1\) unless the row
constrains 7 and its mod-7 direction is parallel to the erased line of
71. In that case set \(f_7=1+c/6\), with \(c=1/4\) when the row does not
constrain 5, \(c=1/5\) when its mod-5 direction is transverse to the
trigger, and \(c=1\) otherwise. The \(5/4\) cap for stage 5 is
separate. Conditional on a trigger, a mod-7 line transverse to the
erased line keeps its nominal mass and a parallel line increases by
at most \(7/6\). Integration over the stage-5 restriction gives the
factor \(f_7\), without any independence of the distorted coordinates.
When 5 is punctured, the trigger alone has nominal mass at most \(1/5\);
a transverse single row meets it only at the removed origin, and a
parallel single row still obeys the original marginal cap. When 7 is
punctured, an untriggered row has decreased mass, while the triggered
reference has already removed the origin. These statements remain valid
with both punctures.

The increment inequality from the Stage-7 proof therefore charges
at most \((100/81)t_p f_5 f_7/e_p\) for each enumerated extra row.
This replaces the original complete tail with the exact cap
\(16266695298428676637/23233053165160366080000\).
Together with the puncture-corrected finite ledger, the new baseline
covering charge is at most
\[
\frac{9375477282023414047841611938557}{9429919650165798000000000000000}
=0.9942266349\ldots .
\]
Here the baseline covers the same families as the Stage-7 addendum:
all full-order primes, all odd-order index-two primes, and all
even-order index-two primes of 7-smooth order other than 73 and 97.

## Charging outsiders

Let the stage kernels charge the baseline union only. They still
define a probability law on the full period of any proposed finite
cover. Each outsider may then be charged by its single-event
probability outside the already-paid six-anchor union. The same
backward integrations give \(t_p/e_p\) times one distortion factor
\(\lambda_r\) at every odd \(r\ge5\) dividing \(e_p\). Include \(f_7\)
above when \(7\mid e_p\). At \(r=11,23\), include \(r/(r-1)\)
only when the projected row is parallel to the unconditional erased
line; transversality otherwise preserves nominal mass. An active
algebraic puncture decreases the nominal uniform mass of any saturated
single row, and has no additional effect when a saturated reference
line is already erased. All these odd coordinates are saturated
because \(i_p\le2\). The unlisted stage cap is \(10/7\).

For every such outsider \(p=24n+1,\ e_p=12n\). If all erase factors
are instead taken at their worst values, the checker verifies
\(\operatorname{cap}(r)^4\le r\) on the schedule including those
factors, and verifies \((10/7)^4<5\) off the schedule. Thus
\(1/(12 n^{3/4})\) is an upper envelope on its weight. The checker
ranks the 731 genuine outsider rows through \(n=4096\), and proves by
an integer fourth-power comparison that no later row can reach even
the third-largest weight in the restricted ranking.

The largest outsider charge is \(25/4536\), attained as an upper cap
by \(p=313\). It is below the reserve of \(0.0057733650\ldots\).
After excluding 313, 409, and 457, the three largest remaining caps
are \(475/263952\), \(25/13932\), and \(25/16038\) (1129, 1033, and
1321), and their sum \(0.0051527976\ldots\) is also below the
reserve. Adding these charges cannot cover total mass one, proving
both statements.

## Replay

Run the checker against the same preserved
[Stage-7 replay sources](https://github.com/tuanngocfun/open_solving/tree/82c8e6d021d602a9ad208702e443758c08bae241/erdos-203/astra63-frontier/stage7-addendum/replay).
It first reruns the erratum checker published alongside the preserved addendum.

~~~sh
python3 -B -S check_noncube_multiplicity.py PATH/TO/stage7-addendum/replay
~~~
