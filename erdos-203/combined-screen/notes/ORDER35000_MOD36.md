# Bounded pure covers with joint orders at most 35,000

**Result:** No finite pure covering system using one target per prime
$p>3$ can have all joint orders $e_p\le35{,}000$. This is a
bounded pure-cover statement, not an exclusion of hybrid systems and
not a resolution of Erdős #203.

```sh
python3 -S -O erdos-203/combined-screen/tools/verify_mod36_order35000.py
```

The replay uses only the Python standard library. It checks primality
and exact joint order of 5,713 distinct primes. It then visits **every**
$d=1,\ldots,35000$, rather than only smooth values, recomputes
$\gcd(2^d-1,3^d-1)$, and divides out each listed prime with $e_p\mid d$
to full multiplicity. A unit residual everywhere proves completeness;
the replay does not assume an upper bound on the size of an unlisted
prime. As a negative control, removing 107 exposes residual 107 at
$d=106$.

## Reverse peeling

The deterministic peel removes 4,009 rows in two rounds, with
1,065 and 2 active coordinate levels respectively. The remaining core
has 1,704 rows. For each selected $(q,j)$, fewer than $q$ current
rows have $q^j\mid e_p$. Hold the lower $j-1$ digits of both
exponents fixed. Any such row projects to a primitive congruence
modulo $q^j$, since one of the two coefficients is a unit modulo
$q$. On the $q^2$ possible pairs of next digits its forbidden set has
either zero or exactly $q$ points. All those rows can therefore be
avoided at that digit. The choices for different $q$ are independent
by CRT. The rows that survived the round see only the fixed lower
digits at the selected coordinates. Extending an escaping point in
reverse round order thus yields an escaping point for the full pool,
even for rows flagged at more than one coordinate.

## Mod-36 replay on the core

The proof uses the measure from [the bounded 53-smooth certificate](SMOOTH_53_MOD36.md)
with a different, explicitly listed schedule of odd prime anchors.
The largest bound is **0.961318584788** at representative (0,0,0,0),
so the weighted escape mass on the core is at least **0.038681415211**.
The value for each of the 12 offset orbits is recomputed with exact
fractions as $A+B+C-AB$. The replay also tests that a duplicated anchor
direction and a single unit of probability moved onto a forbidden
mod-36 coset are rejected.

For clarity about the digit lift, $H_p=\langle 2,3\rangle$ is a
cyclic subgroup of $\mathbb F_p^\times$. On its $q$-primary
component we use a primitive linear form in the two exponents. Given
a compatible projected offset modulo $\gcd(e_p,36)$, a uniform lift
on the remaining 2- and 3-digits hits exactly the reciprocal of the
size of the quotient of the two primary components by the visible
ones. With uniform odds before their deletion inflations, the complete
lift factor is $\gcd(e_p,36)/e_p$. Neither cyclicity of the quotient nor
the offset translations are assumed for hybrid targets.

The four mod-36 anchors need not actually occur in a proposed cover:
give any missing anchor an arbitrary dummy target. Restricting to
points avoiding the dummy target does not harm the upper bound, and
every completed tuple of offsets lies in one of the 12 verified orbits.

## Separate unrestricted cardinality pilot

Run **pilot_mod36_cardinality.py** in the same tools directory. With
the original odd-anchor schedule selected on the unpeeled 35,000 pool,
the analysis at representative (0,0,0,0) gives an exact cap of
3594049/24000000000 for any one row of order above 35,000. For each
possible gcd with 36 and support among the inflation primes, the
minimum possible tail order is bounded below by the first multiple of
their product above 35,000. This gives a uniform bound without
assuming a cap on the unknown orders or a census beyond 35,000.

That tail estimate is not enough: the known rows alone, at the counts
(19,91,689) in the three blocks, give an upper-bound expression of
1.185327185545 for this schedule. This is a failure of this bound,
not an example of a cover and not a disproof of an 800-prime theorem.
The bounded pool's peeling counts cannot be reused, since unknown
orders can restore enough rows at a coordinate to invalidate a peel.
A possible next test is a count-aware peel: for a known layer with
$c<q$ rows, retaining that layer in a minimal cover would need at
least $q-c$ additional rows in that layer. These budget charges are not additive when one unknown row
touches multiple layers.

### Reverse-peeling re-audit

Counting directly at the start of each round gives 5,713 → 1,723 →
1,704 rows. All 1,067 tested level counts satisfy $0<c<q$ for
$q^j\mid e_p$, not merely for $q\mid e_p$. In particular, the
second round has $(q,j,c)=(3,7,2)$ and $(19,2,17)$.
The escape lift restores round 2 before round 1.

The [later 1,200-prime certificate](MOD36_CARDINALITY1200.md) uses
a different schedule and the full table without peeling.
