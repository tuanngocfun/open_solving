# Even-order primes of index two: obstruction and diagnostic

Let $i_p=(p-1)/e_p$, with $e_p=|\langle2,3\rangle\bmod p|$. Call a row **extra** if $i_p=2$ and $e_p$ is even. This note concerns finite pure and standard polynomial-coset hybrid covers, with all prime indices at most 2. For this family:

* If $m$ is a cube, at least **40 distinct extra rows** are necessary.
* If $m$ is not a cube, a hypothetical cover with exactly one extra row must use one of **73, 97, 193, 241, 313, 337, 409, 457**.

No upper bound on individual prime orders is assumed in either result. These are necessary conditions, not a proof that all index-two covers fail or a resolution of Erdős #203.

## Marginals for extra rows

Use the reference measures and distortion process in [the odd-order certificate](../odd-index-two/README.md), including its treatment of 23, 47, and 71. Build its distortion kernels using only the old family (index one or odd order at index two), but take the finite CRT period large enough to include the extra rows as well. The initial base and later marginal laws used in the old estimate are unchanged. No extra row is used to compute a distortion kernel, so it cannot raise either the old charge or the trigger cap. Between included stages, pass through unrestricted coordinates by their original reference; coordinates relevant only to extras can be added with no loss and pointwise density factor at most the same $\lambda_q$. Thus bound the extra rows' mass under this **same final probability measure**, using a union bound after the old-family charge.

The square-subgroup filter gives $p\equiv1\bmod24$ and $e=12n$ for an extra row. Each has $p=2e+1$, so at most one prime exists per eligible order. Define

```math
  w(e)=\frac1e\prod_{\substack{q\mid e\\q\ge5}}\lambda_q c_q,
  \qquad c_7=7/6,\; c_{11}=11/10,\; c_{23}=23/22
```

with other $c_q=1$. Reverse CRT integration uses each factor just once. The odd algebraic origin exclusions do not inflate the original marginal of a saturated row, and all $i_p\le2$ here are saturated at odd divisors. When 7 is constrained but 5 is not, one may sharpen $c_7$ to $1+(1/4)/6=25/24$: the higher-coordinate bounds are uniform in the earlier coordinates and the trigger has conditional mass at most $1/4$. When 5 is constrained keep $7/6$. Only the noncube single-row screen needs this sharpening. For cubes, the origin at 3 is removed from the base, reducing the base marginal of every extra row by $3/4$ because $3\mid e$.

We charge extra hits only outside the already counted base anchors. If the extra row's primitive mod-2 form is not diagonal, its 2-primary condition is transverse to $p=5$; within that condition the 5-anchor occupies exactly $1/4$. Otherwise use $p=17$, whose 2-direction is not diagonal, and save $1/16$. Both anchors constrain only the 2-primary coordinate. The uniform density within a transverse fibre follows by solving the invertible linear equations modulo the larger power of 2 and reducing to the smaller powers. The orthogonal 3-coordinate restriction (including on cubes) does not alter this calculation. If an anchor is absent, use its already charged dummy target.

The frozen schedule satisfies $(\lambda_q c_q)^4\le q$ at every $q\ge5$: check 5 and 7 exactly, and use $\lambda_q c_q\le 11/7$ for $q\ge11$. Consequently $w(12n)\le1/(12n^{3/4})$, or $1/(16n^{3/4})$ after the cube factor. These envelopes certify the finite cutoff for each ordered-by-mass list; no numerical roots are needed. For noncubes use the unchanged old-family slack $1-201696613694864069/202500000000000000$; the unsharpened envelope forces $e\le684$ for any single extra row that fills it. Testing exact orders and then the sharpened marginals outside the chosen anchor yields the eight stated primes.

## Strengthening the cube reference without changing the kernels

In the old cube base count replace the marginal-minus-star contribution from the six anchors $5,7,13,17,19,37$ by their exact union upper bound. The old contribution is $95/192$. On the $18,432$ base points modulo 144 remaining off the 3-origin, the maximum union over **36,864** compatible cube target assignments is $8,760$ points, so the saving is $5/256$. Count all cube targets for missing anchors as well; when the fourth-power cell is active the genuinely locked target at 5 is included in this enumeration. Do not move or renormalize the punctured base.

Recompute the loss on the same 112,036 ordered known pairs in the prior certificate, not on the unknown or mixed analytic complements. For each pair let $z$ be its original, nonnegative geometric upper weight. In the 3-primary factor:
* two transverse projected directions meet only at the removed origin, so use multiplier 0;
* with one present direction (possibly supplied by both rows), the smaller marginal bound is at most $3/4$ of the old cap;
* with no 3 constraint use multiplier 1.

Independently on the 2-primary base, charge only outside the chosen 5- or 17-anchor. Use multiplier $3/4$ for no direction or a single direction transverse to 5, $15/16$ for a single diagonal direction (transverse to 17), and 1 if there are two distinct 2-directions. Where two rows have the same projected direction, retain the stronger 2-primary equation, the same cap as in the old term. Multiplying the 2- and 3-factors is valid because this base measure is their product. Use the **same** restriction to the complement of the charged six-anchor union $U_0$ for both the known-pair charge and the extra-row marginal bound. The anchor union is charged once; these two restrictions act on different summands. The sum of $z$ times one minus that product is a new saving from the original known-pair upper sum. It **replaces** the earlier cube pair savings, not adds to them. Neither the signed Euler complements nor the infinite suffix receives a new subtraction.

The exact bounded replay computes a downward bound $6034331840043/64000000000000$ on the pair saving, but uses only $47/500$. The resulting cube budget is $439249602288969640313/4723920000000000000000>0.0929$. The census for $n\le1024$ gives 222 eligible rows. The 39th ranked mass cap is $25/41472$, above the envelope at $n=1025$; thus the largest 39 caps are all covered by the finite census. Their sum is $17608907002343508185523930858695/190137751554876449112500501357568<0.0927$. Thus no cover has 39 or fewer extra rows. Removing either the anchor saving or the pair saving makes this particular 39-row certificate fail its comparison.

## Where the unrestricted noncube certificate needs work

The finite diagnostic holds the wheel schedule and projections fixed. Among orders up to 50,000, for stages 5 through 499, it enumerates 2,658 old and 624 extra rows independently prime-first. The extra terms of the ordered-pair polynomial contribute 0.053043210 (cross pairs, both orders) and 0.019366733 (extra pairs). Applying the two indicated off-anchor savings only to these terms leaves about **0.063565663** in the *finite noncube upper-bound budget*, versus old slack **0.003967340**. Stages 7 and 5 alone account for 0.021899336 and 0.015328248. The largest new row charges split across the two extra endpoints are $241$ at stage 5, $337$ at stage 7, and $313$ at stage 13. In particular $241$ is **not** a base-only row: its exact joint order is 120. The ten extra base rows through order 50,000 separately have unadjusted sum $433/6144$; that is a raw charge before overlaps, not an increment to add to a final optimized bound.

These are terms of a specified upper-bound calculation, **not lower bounds on the true union**. Improving the tail alone cannot make this particular unchanged accounting pass. The next useful computational target is the finite mixed-pair budget, starting at 5 and 7. Any later analytic extension must keep the two even order branches distinct: $p=e+1$ and $p=2e+1$ can both occur when $e\equiv12\bmod24$ (for example $e=36$ gives both 37 and 73), so a single-row-per-order tail argument is no longer sound.

## Replay

From this directory, with Python 3.10 or later:

~~~sh
python3 -B -S check_cube40.py
python3 -B -S verify_small_even.py ../odd-index-two/schedule.tsv
python3 -B -S check_base_rows.py
python3 -B -S diagnose_pair_charges.py ..
~~~

The main cube checker verifies the 39-row gate; the small-row checker additionally cross-checks the anchor union and tests a weaker three-row gate. This note relies on the [pinned underlying C++ certificate](https://github.com/tuanngocfun/open_solving/tree/13c5121640b8c70d084457a81f96539b05deb54c/erdos-203/astra63-frontier/odd-index-two); it is not an all-index-two wheel replay or a Lean formalization.
