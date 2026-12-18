# Erdős #203: Cube-61 audit, stronger ranks, and method limits

## Result and scope

In a **finite standard polynomial-coset hybrid cover with cube multiplier**, assume
every covering prime has index $i_p=(p-1)/e_p\le2$, where $e_p$ is the joint
order of 2 and 3. Write “extra” for an even-order, index-two prime. The previous
Cube-61 stage budgets, with a sharper simultaneous anchor and direction bound
on the outside rows and a verified early finite-charge replacement, give these **nested necessary conditions**:

| Largest order factor > Q | 31 | 37 | 41 | 43 | 47 | 53 | 59 | 61 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Minimum number of distinct extra primes | **326** | **242** | **151** | **97** | **75** | **42** | **19** | **7** |
| New outside-row bounds + full early finite credit through 29 | 325 | 240 | 149 | 95 | 73 | 40 | 18 | 7 |
| Only the new outside-row bounds (no early finite credit) | 224 | 159 | 94 | 56 | 40 | 19 | 7 | 2 |
| Previous Cube-61 | 163 | 122 | 74 | 45 | 33 | 16 | 7 | 2 |

In particular, at least 326 have an order factor at least 37 and at least seven
have one at least 67. These counts do not add. No bound on total cardinality or
orders is imposed. This is **not** a full-family exclusion, an unrestricted
multiplicity claim, a Lean proof, or a solution of #203.

## Why the stronger ranks are valid

1. **Keep the stage law and budgets fixed.** At each chosen Q the actual finite
   CRT-space construction puts old rows and low-largest-factor extra rows in
   distortion kernels; later extra rows are charged individually. The first layer changes only the latter charges; the second layer below replaces finite contributions at q≤29. The eight base anchors were already charged in
   Cube-61. No renormalization on the complement of their union, no new
   subtraction from prior stage charges, and no new restrictions on offsets
   are introduced.
2. **Project an outsider onto the base.** The 3-primary congruence at index two
   is saturated for these even-order outsiders: the index 2 is coprime to 3.
   A cube target has offset 0 modulo 3, so its 3-primary row passes through the
   origin and has exactly 3/4 of its former mass on the punctured uniform
   3-base. Reduce the primitive outsider equations to gcd(e,16) and gcd(e,9).
   Each projected point has the same number of lifts in the original
   congruence; a unit coefficient permits solving one variable for every value
   of the free variable. The deletion of the origin modulo 3 acts on projected
   points, so it does not break equal lift counts within the retained support.
3. **Normalize and minimize the joint union.** Translate by a vector divisible
   by 3 in both coordinates. CRT and primitiveness make it possible to send the
   projected 2-offset to zero (3 is a unit there) and the projected 3-offset
   to zero (it is divisible by 3). This translation preserves the puncture and
   permutes each anchor's permitted cube targets. The anchor primes 73 and 97
   have index 2, so their targets are sixth powers in the ambient group; the
   other six targets are cubes. A missing/empty anchor may be filled by a
   dummy row already paid for. If a fourth-power cell is applicable, choose the
   p=5 anchor target to swallow that cell before translation; allowing all
   cube targets in the minimization is a safe relaxation of that lock. Anchor
   masks are evaluated directly via modular powers on the actual surviving
   projected fibre. For each row, an attainable empty mask may be chosen in
   the minimum, and an equal or larger mask need not be explored. The branch
   search minimizes the number of covered cells over eight independently
   permitted targets. Thus the retention factor is the complement of the
   exact minimum union, not a sum of per-anchor overlaps.
4. **Reverse odds with the unchanged pointwise distortion caps.** For a
   transverse outsider and erased mod-r line, a uniform deeper outsider
   congruence loses exactly 1/r of its points to that line; normalization on
   the reference complement restores exactly its original mass. This applies
   at r=11,23 and to activated fibres at r=7. If an algebraic r-hole is
   present, the erased saturated line already contains the origin, so the
   activated law is unchanged; an unerased saturated row's mass only drops.
   Parallel outsiders retain the standard r/(r−1) factor. For r=7 the
   correction is only $1+\mathbf{1}_{E_5}/6$ on the predecessor fibre.
   If the outsider does not constrain 5, integrating $E_5$ costs at most
   $\lambda_5/5=1/4$, so the factor is at most 25/24. If it constrains 5
   transversely to the trigger, integrate the row and trigger together with
   the same pointwise $\lambda_5$ bound: under flat reference their
   intersection costs 1/5 of the row mass, so the multiplier is at most
   31/30. If punctured at 5, both projected lines contain the origin and
   their intersection disappears, while the row alone decreases. If
   parallel at 5, keep 7/6. All other odds are integrated against their
   uniform or punctured references. These conditional bounds require no
   independence of the actual distorted 5- and 7-coordinates.
5. **Rank with an unseen-order guard.** All eligible primes $p=24n+1$ up to
   $n=65536$ are generated by sieve, exact joint-order tests and distinct
   prime factors of $12n$. Outside this range the unchanged envelope is
   $1/(16n^{3/4})$: discard the anchor gain and use the old $3/(4e)$
   and $\mathrm{cap}(q)^4\le q$. The certificate checks by integer powers
   that this envelope is below the last relevant ranked cap. At Q=31 the
   largest 223 caps (single-row upgrade alone) leave more than 0.0000209363 of the budget; the rank-224
   cap is 75/1987328. Code checks strict positivity for every rank.

The exact-pair puncture story requires care. A real negative control is included:
$p=151,251$ are full-order and an admissible cube multiplier m=t¹⁵ with gcd(m,6)=1 realizes local equations
$20k+\ell=0$ and $10k+\ell=5\pmod{25}$. Their intersection projects onto
the nonorigin point (2,0) modulo 5, and its mass **increases** from 1/125
to 1/120 after deleting the origin. The previous finite scorer never assumes
this monotonicity: transverse mod-r pairs are zero on the puncture, and the
same-direction bound is the mass of a single maximum-depth row (which does
decrease). Future exact odd-depth intersections need separate treatment: for a nonempty affine solution set with projected subspace W mod q, each point in W has the same number of lifts. The exact origin-puncture multiplier is q²/(q²−1) times (1−1[0∈W]/|W|).

## Independent finite replacement at q=5 through 29

The same eight-anchor calculation applies to a retained pair. If the two 2-adic
directions are transverse we retain both equations: their matrix is invertible
modulo 2, so the two affine offsets can be normalized together with equal
lift counts. Otherwise use only the deeper 2-equation. If two 3-directions
are transverse, the puncture makes the intersection empty. Otherwise keep
the deeper 3-equation and normalize its saturated offset as above. These
retained equations yield an upper bound, even when the exact original pair
has additional depth restrictions. A type with projected depths d2,d2',d3
has exactly 256·54/(d2·d2'·d3) cells before anchors, including d2'=1 if
the second equation is dropped.

The replacement is made on the **positive finite mixed and new–new pair
terms only**, with unchanged odd reference and stage factors. In the signed
analytic exterior, leave the original raw live×live subtraction unchanged.
For these eight stages the integer verifier rebuilds the typed census through
order 32,000,000, matches the old finite totals and ordered pair counts, and
rounds each new finite contribution up at the original scale. The exact
reduction of the upper budget is **32489507793984/10^16**. It applies at every
reported Q because every Q is greater than 29. The rank step adds this credit
to the old reserve. A final pass uses only the later q=31 through 61
entries of a separate e≤4,000,000 subcensus (8 stages). It applies the same
positive finite-term replacement and closes the unseen-rank check again.
The full early and partial later sets are disjoint by q; the later credit
through 61 is exactly 1830966112011/10^16, so the two combined add
34320473905995/10^16 to the old Q61 reserve. Do not add the early entries
of the e≤4,000,000 subcensus a second time.

## Bounds on the methods, not on the problem

### Unchanged Cube-61 second-moment tail
At e≤4,000,000 alone, the nonnegative genuine-pair entries of the **unchanged
scorer**, totalling q=67 through q=97, have a downward-rounded floor
10324591066637/10^16 ≈ 0.0010324591. This exceeds the existing Q=61 reserve
0.0009760789 even before any analytic exterior or later stage is charged. Holding the old reserve and old-family charge fixed, even setting the future quadratic factors and predecessor distortion caps above 61 to their individual lower limits of 1 leaves a floor of 9766178307441/10^16 through q=151. This does not rule out reoptimizing the old-family charge or changing the scoring formula.
This is a floor for the upper-bound *formula*, not a lower bound on the true
second moment or true covered mass. Increasing the old census cutoff, by itself,
cannot solve the budget problem under that scoring rule and original reserve. The revised reserve is about 0.00440813, so this old no-go does not transfer to the revised ledger.

### Five-anchor noncube mod-144 LP
The five-anchor quotient has exactly 48 normalized offset orbits and 838–922
safe K-cosets, each of size 12. For the five forms see `check_lp_transport.py`.
Including p=37 as a sixth exact anchor changes this orbit count to 576:
its joint order is 36 and its image on K has size 3. With exactly those five anchors, the cube normalization has 16 orbits: 3,072 admissible tuples divided by the image size 192 of the shifts that preserve the 3-hole. These five-anchor counts cannot be transferred to the current eight-anchor cube proof.

Two *genuine* q=5 index-two rows p=8641,23041 project to a transverse mod-144
pair: every singleton base cell is a possible intersection as offsets vary.
Consequently a single factor β retaining all exact flat pair caps must satisfy
$\mu(x)\le\beta/20736$ pointwise. This forces
$\mu(S)/\beta \le |S|/20736$; on the safe set, the sharp worst-orbit
inflation is 864/419, attained by uniform weighting there. A separate
exact transportation subproblem balances minimal single caps for p=149 and
449, whose projected forms match anchor directions 5 and 17. Its all-orbit
pair factor is exactly 144/55 in the worst orbit. The finite max-flow/min-cut
calculation uses cell capacities proportional to the allowed maximum cell mass.
It is not the full weighted BBMST objective.

For the separate universal single-profile relaxation, an integer feasible construction improves the worst uniform factor from 756/425 to 3420/2087, with an exact all-orbit dual floor of 48/31. This elementary replay is an additional feasible construction, superseded by the exact primal witnesses below. This test does not include joint pair moments or cardinality.

For the separate five-anchor cube single-profile relaxation, the sharp uniform-over-orbits factor is **4/3**: p=5 removes one of four phases, and the integer witnesses in `cube_profile_weights.json` attain the lower bound in all 16 orbits. Neither the floor nor its attaining laws control pair moments. The exact noncube integer witnesses in `noncube_profile_weights.json` attain 3/2 when the normalized t7 phase is 0 and 48/31 when it is 3, matching the dual partitions in all 48 orbits. Thus the generic single-profile LP is settled at these values; the weighted pair and budget LP is a different objective.
The advertised +0.0526 is **not** certified. An exact dual provides a lower
bound on a minimax charge; an exact feasible primal with its rational cap
checks is required to certify an upper bound. Neither can justify inheriting
the old pair prices after changing the base. The index-at-most-two LP and an
unrestricted improvement over 1,200 are distinct aims; the latter also
requires a sharper unrestricted analytic tail.

## Separate unrestricted cardinality consequence

The [40,000-table certificate](mod36/README.md) proves **1,346** fixed
primes for finite pure or noncube hybrid covers and **1,715** for finite cube
hybrids without an index cap. It reuses the pinned mod-36 laws, includes a
complete 730-row extension of the genuine joint-order census, and rounds the
unseen-order denominator up to an actual divisor multiple. The complete
16-orbit replay and its exact next-budget failures are separate from the
326-rank theorem. The [thinning lemma](UNRESTRICTED_THINNING.md) gives a short,
weaker consequence from the old certificate alone.

## Next experiment with a decision rule
Extend the verified eight-anchor mask calculation to the **remaining finite stage pair terms**,
keeping the exact two primitive equations when transverse at 2, retaining
only max depth otherwise, and retaining the old puncture-safe bounds at odd
coordinates. Replace the old base factor, not subtract an unrelated slack.
Check q≥31 and the quantified 67–97 floor slice, then charge any
analytic remainder with a compatible proven majorant. Stop if the revised
finite charge and old tail cannot trade off; next try cellwise or stagewise
weighted pricing, not a flat global multiplier. One alternative for a completely different
incremental scorer is the pointwise inequality for old/extra fibre masses A,B≥0:
`(A+B−δ)_+ ≤ A²/(4δ) + B(A+B−δ)_+/δ`. For B≥δ this is immediate; for
B<δ and A+B>δ it is the square inequality
`(A−2(δ−B))²≥0`. For a fixed earlier reserve it retains the old quadratic
price but charges the mixed/extra part only beyond the activation threshold.
This has not been costed under the typed wheel. No prediction that the full
index-at-most-two family will be excluded is made.

## Reproduction and citations

The prior inputs are the [odd-index-two certificate](https://github.com/tuanngocfun/open_solving/tree/13c5121640b8c70d084457a81f96539b05deb54c/erdos-203/astra63-frontier/odd-index-two)
and the [cube-40 bound](https://github.com/tuanngocfun/open_solving/blob/6d9812ff5674e0a3b10381387673106a1f8aeaec/erdos-203/astra63-frontier/even-index-two/check_cube40.py).
For the original distortion method, see [Balister–Bollobás–Morris–Sahasrabudhe–Tiba](https://arxiv.org/abs/2211.01417).
The original Cube-61 addendum is included separately and is superseded only
in its multiplicity table. The v9 paper and the two existing submissions were
not modified. This package is not a new submission.
