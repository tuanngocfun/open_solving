# A sharp ray-cap lemma for follow-up screens

This is a small extension of the doubled-ray construction, not a 53-smooth
exclusion and not an unrestricted tail estimate.

## Lemma (multiple spare directions)

Let `q` be an odd prime. Delete two nonparallel affine lines in
`F_q^2` and translate their intersection to the origin. Of the `q-1`
remaining punctured rays, designate `k` as spare (`1 <= k <= q-1`).
Among all probability measures on the remaining points that cap **every**
line in each nonspare, nondeleted direction by `1/q`, the smallest
possible worst line mass over all directions is `(k+1)/(kq)`.
If `k=0`, the ordinary caps are infeasible.

To prove the lower bound, fix any nonspare, nondeleted direction and
partition the plane into its `q` parallel lines. The cap forces all
`q` masses to equal `1/q`. In particular that direction's zero-offset
line has mass `1/q`. The `q-1` allowed rays partition the support, so the
`k` spare rays carry a total of `1 - (q-1-k)/q = (k+1)/q`. At least one
spare zero-offset line carries at least `(k+1)/(kq)`. If there are no spare
rays, the masses sum to `(q-1)/q < 1`, a contradiction. This lower bound
does not assume the measure is uniform along rays.

For equality, split the spare mass equally and spread every ray's mass
uniformly over its `q-1` points. In a direction with ray mass `x`, the
zero-offset line has mass `x`; every other parallel line meets each
other punctured ray once and has mass `(1-x)/(q-1)`. Ordinary caps are
`1/q`, deleted caps are `1/(q-1)`, and spare caps are `(k+1)/(kq)`.
The spare cap is at least the deleted cap because `k <= q-1`. This also
proves the claim for the original arbitrary offsets by translation.

For primitive normals modulo `q^a`, uniformly lift the local measure to
the higher digits. Each prescribed higher output has exactly
`q^(a-1)` preimages among the `q^(2(a-1))` lifts of a lower-digit point
on the right line. Thus the line caps above divide by `q^(a-1)`.

## What to check before using it

1. Peel the **full** enlarged pool again. Count spare directions among
   all surviving rows to which the line caps will be applied, including
   mixed rows. Do not reuse a direction known to be empty only in a
   smaller pool. For `k=1`, the factor of two is unavoidable if those
   ordinary caps are all to remain `1/q`.
2. If an out-of-table direction is unknown, its cap is the worst case,
   not the ordinary cap. Relative to the uniform `1/q^a` weight, the
   inflation can be `1+1/k`; the lemma alone cannot preserve the
   manuscript's unrestricted tail estimate. It does not replace that
   estimate or control sums of tail weights.
3. A missing direction and no parallel pencil certify only the line
   threshold. To exclude a new pool, one still needs an offset-uniform
   positive escape lower bound, a strictly smaller active-line average,
   and the reverse peeling lift.

Reproduce the local formulas by exact point enumeration:
`python3 erdos-203/combined-screen/tools/check_ray_cap_frontier.py`.

## A conditional geometry bound when a missing direction fills

Let `q` be an odd prime and assume the available rows have
`v_q(e_p)=1` and fewer than `q` rows per direction. Fix an escaping
fiber of the base (all other primary coordinates). Let `N` be its
active-row count and `I_v` indicate whether some active row has
direction `v`. Put `B=3(q+1)/2-1`. If the active lines cover
`F_q^2`, then, for any fixed direction `v`,

```text
N + (B - (q + 1)) I_v >= B.
```

If `I_v=0`, adding the infinity line and dualizing gives a nontrivial
projective blocking set: a finite pencil lacks direction `v`, and an
infinite pencil would require `q` parallel lines. [Blokhuis's bound](https://doi.org/10.1007/BF01305953)
therefore gives `N >= B`. If `I_v=1`, a missing direction elsewhere
still gives `N >= B`; if none is missing there are at least `q+1`
distinct lines. Either way `N >= q+1`. Row counts can overcount
distinct lines, which only weakens these necessary conditions.

Thus on the base escape set, if `M` bounds the conditional mean of
`N` and `H_v` bounds the conditional probability of `I_v=1`, the
strict comparison `M+(B-q-1)H_v < B` excludes a cover. A safe
`H_v` is the sum of the capped activation bounds over that direction,
capped at one. At 47 this compares `M+23 H_v` with 71. The test is
useful only with a verified positive base escape probability and a
small `H_v`; it makes no claim that either is available in a given
enlarged pool.
