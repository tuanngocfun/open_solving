# Five anchors on a mod-144 base

**Partial results.** A finite pure cover, or a finite noncube hybrid cover
in the polynomial-coset model of the v9 manuscript, must contain at least
**1,654 distinct fixed primes**. A finite cube hybrid in that model must
contain at least **3,290 distinct fixed primes**. These statements impose
no upper bound on the joint order or the subgroup index of any prime.
The proof is first-moment and does not use the BBMST pair budget.

With the sparse extension explained below:

| Model | Excluded cardinality | Maximum upper charge (scale $10^{18}$) | Same law, next budget |
|---|---:|---:|---:|
| Pure / noncube hybrid | 1,653 | 999943893618623122 | 1000049790618623122 |
| Cube hybrid | 3,289 | 999956527476344708 | 1000031060476344708 |

The last column is a limit of these particular measures and charges, not
an existence claim or an optimality theorem for all measures. Before the
sparse extension the exact same reference laws give 1,595 and 3,101.
For a different kind of limit, see the [2,548-budget noncube
obstruction](NONCUBE_METHOD_LIMIT.md) for the fixed five-anchor scorer.

## Reference measures and algebraic cells

Use the finite product of local exponent-coordinate tori for a proposed
cover, enlarging the moduli to include the base, the deletion coordinates,
and all algebraic cells. Retain the odd line-deletion schedule of the
[mod-36 certificate](../mod36/README.md), and place a law on
$(\mathbb{Z}/144\mathbb{Z})^2$ supported outside the five anchor classes
for (5,7,13,19,17). Their primitive forms have orders (4,6,12,18,16).
If an anchor is missing or has an empty hit class, use a legal dummy
target. When the fourth-power cell is present, the actual or dummy
$p=5$ class contains it before normalization of the offsets. The
reference law is transported back to the original offsets; it is not
necessary that the normalizing translation fix the fourth-power cell.

For an active odd algebraic cell $q\mathbb{Z}^2$, the reference at $q$
deletes the origin modulo $q$. At a scheduled odd coordinate at least
one deleted anchor is saturated, so this origin is already deleted.
At unscheduled coordinates $q\ge5$, the universal inflation is
$q^2/(q^2-1)$. For a cube the origin mod 3 is removed in the base; for a
noncube there is no cube cell. This avoids all polynomial-coset cells
of the specified model, including simultaneous ones. A pure cover with
arbitrary offsets can also be realized by one noncube multiplier via CRT
(add a fresh prime at valuation one), with no algebraic cells needed.

Let $K=\langle(12,24)\rangle$ on the base. Direct evaluation of the
five anchor characters shows it is their common kernel of size 12.
Their unrestricted target tuples form 48 translation orbits. In the cube
case all five anchors are full-order, and the targets for 7, 13, 19
are zero mod 3. Translations by vectors zero mod 3 preserve that
condition and the puncture, giving 16 orbits. The checker partitions
every target tuple and tests all representatives.

- **Cube:** uniform on the safe $K$-cosets, and uniform within each.
  Equivalently, use the flat mod-144 law restricted to the safe set.
- **Noncube:** translate the old mod-36 law to the first four anchor
  offsets, then distribute the mass of each coarse cell equally across
  its safe lifts to mod 144. The new anchor 17 never removes an entire
  coarse cell: adding 36 to the second coordinate cycles four values of
  its form modulo 16. Finally average over $K$. Translations by $K$
  preserve all five anchor classes. The averaging therefore remains a
  legal probability measure. All these operations are rational;
  no numerical LP is used.

## From primitive forms to a global cap

For a row of order $e$, let $g=\gcd(e,144)$ and
$\chi(x,y)=ax+by\bmod g$ be a primitive projected character. Put
$h=\gcd(g,12(a+2b))$, so $\chi(K)=h\mathbb{Z}/g\mathbb{Z}$.
On a $K$-coset compatible with target $t\bmod h$, the fraction at the
required target mod $g$ is $h/g$. The remaining uniform lift in the
2- and 3-primary coordinates gives the rest of the mass; including
nominal odd factors the result is $h/e$ times the mass of those
compatible $K$-cosets. This follows by a primitive coordinate solving
each prime-power congruence and CRT. Multiply by the applicable odd
inflations and maximize over the legal target. A known cube row can be
restricted to targets zero modulo 3 when $3\mid e$ and $3\nmid i_p$;
the restriction disappears if $3\nmid h$. For unseen rows all primitive
types and offsets are allowed.

The complete finite table ends at order 40,000. For unseen orders the
checker scans **integer order shapes**, not presumed primes. If $c_q$
is the universal odd inflation, it checks $c_q^7\le q$ at every
scheduled prime and proves the same for unscheduled primes by the
decreasing cap $q^2/(q^2-1)$. Hence

```math
\left(\frac{\prod_{q\mid e,\ q\ge5}c_q}{e}\right)^7 \le \frac{1}{\gcd(e,144)e^6}.
```

For each $\gcd(e,144)$ and group the finite scan to 600,000 plus
this integer guard covers all larger orders. The smooth group uses
the reciprocal of the least eligible order as its exact relaxed
envelope. The cutoff or rank of an unseen *shape* is never a claim
that a prime really realizes it.

Group A uses orders with only 2 and 3, B uses orders coprime to 6, C
is the rest. The A and B events use disjoint sampled coordinates and
their union masses satisfy the independent-union bound $A+B-AB$.
C is added by a union bound. Take the largest admissible row caps in
each group, allowing copies of the worst unseen cap without assuming
there really are that many primes. For every budget split evaluate the
same bound after upward rounding of every row. For a fixed B count the
forward difference in the A count is nonincreasing, so binary search
finds its maximum exactly; C takes the remaining slots, and the A and B
prefixes are clipped at 1. A strict cap below 1 leaves an uncovered
point for any proposed finite cover with that budget.

## Replay

From this directory, with Python 3.10+ and no third-party dependencies:

~~~sh
python3 -B -S cube_uniform.py > /tmp/cube_uniform.log
diff -u cube_uniform.log /tmp/cube_uniform.log
python3 -B -S noncube_lift.py > /tmp/noncube_lift.log
diff -u noncube_lift.log /tmp/noncube_lift.log
~~~

The [mod-36 inputs](../mod36/) are hash-pinned. The 730-order extension is
regenerated by primitive joint-order gcd stripping in each run. The
package is a proof plus exact arithmetic replay; it is not a full Lean
formalization or a solution of Erdős #203.

## Sparse census refinement

There is no need to factor every unseen order up to the next round-number
cutoff. Lower each typed unseen-order envelope to 90% of its former
value. Scanning relaxed integer orders and applying the same independent
seventh-power guard leaves only **162** exceptional orders across all
types. These are all orders that violate at least one reduced cap, not a
sample. Run primitive gcd stripping and complete progression factoring
only for those orders; 41 genuine primes are found and included as
individual finite rows. The 90% cap is applied only to the remaining unseen
orders. This is a sparse census, not a claim that a longer interval of
orders has been completely factored.

Replay with:

~~~sh
python3 -B -S sparse_rank.py > /tmp/sparse_rank.log
diff -u sparse_rank.log /tmp/sparse_rank.log
~~~
