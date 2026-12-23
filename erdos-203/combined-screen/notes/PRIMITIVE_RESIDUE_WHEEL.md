# Residue wheel for full joint orders with unrestricted support

**Theorem.** No finite pure covering system for Erdős #203 can use only
primes $p>3$ with full joint order $e_p=p-1$ such that every prime divisor
of $e_p$ is at most 127. There is **no upper bound on $e_p$ or the number
of primes in the cover**, and no separate bound on the number of distinct
divisors of an order. The cutoff 127 is on the prime divisors, not on the
order. The theorem is not an exclusion of every full-order pure cover.

Replay from the repository root (the three optional arguments are order
census cutoff, stage cutoff, and wheel mode):

~~~sh
g++ -std=c++17 -O3 -Wall -Wextra -Werror \
  erdos-203/combined-screen/tools/verify_primitive_residue_wheel.cpp \
  -o /tmp/erdos203_wheel
/tmp/erdos203_wheel
/tmp/erdos203_wheel 4000000 97 3
/tmp/erdos203_wheel 4000000 127 3
~~~

The no-argument run certifies the theorem. The next command reproduces
the smaller 97-smooth result, and the last command reproduces a
lower-cutoff **diagnostic**. Mode 1 uses the mod-24
filter; mode 2 also uses the direction at 2 derived from that filter;
mode 3 adds the mod-5 filter. All outputs are directed integer intervals
over $10^{16}$, not floating-point estimates.

## Filters and analytic directions

Let $e=p-1$ for $p>3$ prime. Since $\langle 2,3\rangle$ is the full
group, 2 and 3 cannot both be squares mod $p$. The supplementary laws
for their Legendre symbols give the following full-order candidates.
A direction is the coefficient pair of the character on the mod-2
coordinate of the exponent space:

| $e\bmod24$ | Direction mod 2 |
|---|---|
| 4, 18 | $(1,1)$ |
| 6, 16 | $(0,1)$ |
| 10, 12 | $(1,0)$ |

The allowed prime residues mod 24 exclude 1 and 23 on this test. Also
$e\not\equiv4\pmod5$ for $p\ne5$. The exception $p=5$ is not discarded:
it is in the base-only accounting, handled separately below. These
tests are necessary, not sufficient for primality or full joint
order. Their effect need not equal a uniform fraction of the
geometric series.

Use the [half-threshold distortion and three-coordinate
proof](PRIMITIVE_THREE_ODD_COORDINATES.md) with the support cap
removed. The greatest prime divisor $q\ge5$ of each order assigns
it to its stage. For rows assigned to the same $q$ let $D$ denote
the old ordered-pair weight, but allow the exact mod-2 transverse
factor for every pair that passes the wheel. In fact, if the two
mod-2 directions above differ, the uniform intersection at 2
has mass $2^{-a-a'}$ in place of the bound $2^{-\max(a,a')}$.
This applies even when one or both orders exceed the census cutoff.
At other primes, use the original maximum valuation bound on
shared coordinates in the analytic complement. On known pairs,
direction comparisons at 3 and earlier primes at most 53 give
the further improvements already justified in the linked proof.

## Positive residue convolution

The state of the odd part is its residue mod $M$ on the set
of odd residues coprime to 3. Use $M=24$ or $120$. This is a
monoid under multiplication: for $M=120$ it includes states
divisible by 5, and is **not** just the group of units. Joining
independent geometric sums in the bound multiplies residues and
convolves nonnegative coefficients. Filtering is done after
multiplying each odd residue (including the current $q$-power)
by the corresponding $g=2^a3^b$. This retains correlations
between the two row residues.

At any earlier prime $r\ge5$ let $t_i=r^{-i}/(1-r^{-4})$ for
$i=1,2,3,4$. The residues of positive powers are periodic with
period dividing 4. When $r=5$ and $M=120$, the positive powers
still repeat, but the exponent-zero residue 1 must be treated
separately. For an ordered pair of rows the local state/weight
table contains $(1,1)$ with weight 1. When only one row uses
$r$, its residue $r^i$ gets weight $2t_i$. In the shared case,
split exponents into their minimum and their nonnegative gap.
For minimum in class $i$ and gap zero add weight $2t_i$ at
$(r^i,r^i)$. For positive gap in class $j$ add $2t_it_j$
at $(r^i,r^{i+j})$ and in the reverse orientation. This implements
$2/r^{\max(d,d')}$ exactly, counting the two orientations even
when their residue pairs agree. At the current prime $q$ use
weight $t_it_j$ on $(q^i,q^j)$, with no distortion factor.

For a fixed row with earlier $r^d$, pair its local factor with
all column exponents: each exponent $0,\ldots,d$ has weight
$2/r^d$; each positive gap $i\bmod4$ above $d$ has weight
$(2/r^d)t_i$. If the fixed row does not use $r$, use weight 1
at residue 1 and $2t_i$ for positive column exponents. At the
current prime multiply the column's $t_i$ by $1/q^c$ for the
fixed row's valuation $c$. Convolve these one-column
distributions and multiply by the filtered base row sum.
This gives $L(A)$ and $L(P)$ in the complement formula.

The base matrices and fixed-row base vectors sum over
$a\le64,\ b\le42$ in the analytic calculation. The omitted
unnormalized maximum-valuation pair weight is at most

$$
3\sum_{a\ge65}(2a-1)2^{-a}
+3\sum_{b\ge43}(2b+1)3^{-b}
=\frac{786}{2^{65}}+\frac{396}{3^{43}}<10^{-16}.
$$

This upper bound follows from allowing the full independent
base exponents in both rows; each of the unrestricted prime-part
pair sums is 3. For a fixed row, use $1/\operatorname{lcm}(g,h)\le1/h$;
the omitted sum is at most $3/2^{65}+(3/2)3^{-43}$, also below
$10^{-16}$. One upper fixed-point unit per entry covers these
remainders. The interval propagation uses nonnegative convolution
with directed rounding. These analytic truncations do not bound
the valuations of primes in a candidate cover.

## Exact complement and conclusion

At each stage take $P$ to be the wheel-admissible tuples through
the arithmetic order cutoff $T$, $A\subseteq P$ the genuine full-order rows,
and $R$ the infinite admissible complement. As before,

$$
D(A,R)=L(A)-D(A,P),\qquad
D(R,R)=L-2L(P)+D(P,P).
$$

Use the same wheel and analytic mod-2 transverse factor in
**every** term of these identities. Rounding is directed on
each addition, division, multiplication or subtraction.
The known-pair contribution uses the further geometry only
after taking this consistent complement. The arithmetic census
checks the primality of $e+1$ and full order by modular powers
at the maximal proper divisors of $e$.

With $T=16{,}000{,}000$ and stages through $q=127$, there are
141,326 candidates and 35,749 genuine rows in the head census.
A separate prime-first pass recovered the latter count by computing
both multiplicative orders independently. In this window 15,759
rows have more than three extra prime coordinates (including 11 with
six), so they are not covered by the three-coordinate theorem.
The stage sum is at most $4259038389731865/10^{16}$. Add the
base-only bound $569444984779096/10^{15}$ from the earlier exact
forest replay. The total upper bound is

$$
\frac{9953488237522825}{10^{16}} < 1.
$$

For a 127-smooth cover the stages above 127 are absent, so the
strict bound proves the theorem. A positive fraction refers to the
distorted probability, not natural density of exponent pairs.

For comparison, at $T=4{,}000{,}000$ and stages through $q=97$
there are 45,954 candidates and 12,798 genuine rows. The bound
including the base is already $9883029899111682/10^{16}<1$ for
that smaller stage range.

## Why the original schedule did not remove the stage cutoff

Keeping the lower order cutoff $T=4{,}000{,}000$ and summing through 127, the
mod-24, mod-5 and mod-2 geometry calculation gives approximately
0.21119 from known pairs, 0.08632 from known/missing pairs
(counting both orientations), and 0.20523 from pairs of two
missing rows. The comparable unsieved pilot charged about
1.04251 for the last two terms combined; the full wheel lowers
them to about 0.29155. But the base-only charge and the exact
wheel stage charge through 127 still give about 1.07218, before
including any later stages. This is a failure of this particular
upper bound, not evidence for the existence of a cover. The most
valuable next target in this setup is the missing/missing term,
not the already small known-pair term or a proof of convergence.

## Mod-840 refinement

Mode 4 adds mod 7. The odd-stage exception $p=7$ belongs to the
separate base, as does $p=5$. Work over the full monoid of 280
odd residues coprime to 3 modulo 840, retaining residues divisible
by 5 or 7. Positive powers repeat with period dividing 12 (not
including exponent zero at a nonunit); replace each four-term
geometric residue block above by a twelve-term block. The same
mode applies in every exact-complement term. For stages through
127 with cutoff 16 million, the resulting total is
$9664118319554161/10^{16}<1$, with unchanged genuine census.
See the [stage-gap proof](PRIMITIVE_STAGE_GAP.md) for an application
that allows arbitrarily large greatest prime divisors.

A [weighted full-order proof](PRIMITIVE_FULL_JOINT_ORDER.md) removes
the stage cutoff using a nonconstant schedule and a residue envelope.
