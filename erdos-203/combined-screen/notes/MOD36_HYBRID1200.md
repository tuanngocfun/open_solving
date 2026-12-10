# At least 1,200 primes in the finite polynomial-coset hybrid model

**Result.** The 1,200-prime lower bound extends to all finite hybrids
from Theorem 4 of the [paper](../../binomial-hybrids/paper.typ), with no
restriction on the joint orders or algebraic moduli. There is an escape
from any union of at most 1,199 fixed-prime hit sets and any finite family
of admissible factorization cosets. This is not a solution of Erdős #203.

~~~sh
python3 -S -O erdos-203/combined-screen/tools/verify_mod36_hybrid1200.py
~~~

The replay checks the complete 35,000-order census, verifies the
original 3,006-anchor schedule, and evaluates every budget split
with integer upper rounding. The worst bounds are **0.991267629940**
for the noncube case and **0.948316868427** for the cube case.
It checks 12 and 4 offset orbits respectively.

## Algebraic cosets

By Theorem 4, it suffices to avoid the origins modulo each relevant
odd prime $q$ for which $m$ is a $q$-th power, and
$A_4=(2,0)+4\mathbb Z^2$ when $m$ is a fourth power. For a fixed
finite family, select one qualifying modulus for each algebraic coset.
All measures can be constructed on a finite CRT torus whose period
also includes these moduli. This handles $m=1$ directly; it does not
require avoiding infinitely many odd moduli simultaneously.

**Fourth powers.** If $5\nmid m$ and $m$ is a fourth power, then
$m\equiv1\bmod5$. On the full locus $A_4$, the character at $p=5$
has value 2 and $2^k3^\ell\equiv-1\bmod5$. The fixed $p=5$ deletion
therefore already avoids $A_4$. If the prime is absent, use that same
offset as a dummy; if $5\mid m$ there is no hit and the dummy is still
available. Thus we never normalize offsets by assuming that a
translation preserves $A_4$. After the measure is transported back to
the actual (or dummy) offset of $p=5$, it avoids the actual $A_4$.

**Odd moduli $q\ge5$.** All 1,068 coordinates with anchors have at
least one anchor with $v_q(e_p)=v_q(p-1)=1$. In the cyclic group
$\mathbb F_p^\times=\langle z\rangle$, put $h=(p-1)/e_p$. A nonempty hit
has target $-m^{-1}=z^{hj}\in\langle z^h\rangle$. When $m$ is a
$q$-th power, the target is also a $q$-th power and $q\mid hj$.
For a saturated anchor $q\nmid h$, so $j\equiv0\bmod q$ and the
projected deleted line passes through the origin. If an anchor
has no hit, prescribe an origin line as its dummy for active $q$.
There is no need to exclude an additional point at anchored
coordinates. The active origin already has measure zero and is not
charged to Group B; in particular the proof does not use a post-deletion
uniform mass of $1/q^2$. This uses saturation, not just $q\mid e_p$.

At every other odd $q\ge5$, use the uniform local measure conditioned
away from the origin when needed. A line then has mass at most
$q/(q^2-1)$, so the extra inflation is at most $q^2/(q^2-1)$.
For $q\le T=35000$ these unanchored inflations are included in the
same tail-support computation as the anchored ones. For $q>T$ their
total product is at most
$\prod_{n>T} n^2/(n^2-1)=(T+1)/T$ by telescoping. All higher digits
remain uniform. If a polynomial modulus does not divide any order,
its origin can be excluded without altering any hit mass.

## Cube offsets and mod-36 measures

If $m$ is not a cube, there is no $A_3$ to remove. The 12 original
offset orbits still suffice, since the actual fourth-power locus
was already controlled by the actual $p=5$ offset.

If $m$ is a cube, use only translations that are zero in both
components modulo 3, so they preserve $A_3$. The four anchor
characters are computed directly from modular powers. An offset is
allowed if its nonzero target $u$ makes $-u^{-1}$ a cube mod $p$;
empty hits are assigned admissible dummies. This overapproximates
the possible tuples and gives 192 tuples in four orbits of 48:
$(0,0,0,0)$, $(0,0,0,3)$, $(0,0,3,0)$, $(0,0,3,3)$.
For each representative, first transport a pure measure avoiding the
four anchors, then delete $A_3$ and renormalize with nonnegative
integer weights. The transport used to construct a vector is not
asserted to preserve $A_3$.

For each **known** prime with $3\mid e_p$ and
$3\nmid(p-1)/e_p$, the same cyclic-group argument shows that its
projected character on the 3-part is zero modulo 3. On the
mod-$g$ quotient, $g=\gcd(e_p,36)$, take the largest mass only
over offsets divisible by 3. The CRT character remains zero
modulo 3 regardless of the 2-part, and the orbit translations
preserve that condition. Do not impose it when saturation fails
or for unknown tail rows. The verifier checks both a saturated
and an unsaturated example directly by modular powers.

## Independent re-audit priorities

1. Check saturation against actual $e_p$ and $p-1$, and check the dummy
   cases for $p=5$ and for absent odd anchors.
2. Independently enumerate the four cube orbits and check that
   only saturated known rows receive the zero-offset restriction.
3. Recheck the unanchored-prime telescoping factor and exact prefix bounds.
   The first threshold-crossing node must be evaluated before pruning
   in the [pure tail helper](MOD36_CARDINALITY1200.md).
