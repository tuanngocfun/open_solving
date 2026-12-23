# Incidence corrections at stages 5 and 7

**Status:** a local inequality and a bounded diagnostic, not a new full-family exclusion. For the separate smooth-order theorems, see [smooth exceptions](smooth-exceptions.md). The numerical comparison is only for the added finite ordered-pair terms in the noncube [even-index-two pilot](../even-index-two/README.md). It does not recalculate the entire upper bound or change the schedule.

## Pointwise charge

Fix the earlier CRT coordinates. Write $\alpha$ for the actual hit-union fraction in the current reference and $X$ for the sum of the original nominal row marginals on that fibre. Thus $\alpha\le X$. At 5 these summands are $5^{-j}$, where $j$ is the primary depth. At 7 use $7^{-j}$ on untriggered fibres and $(7/6)7^{-j}$ on triggered fibres. For each law let $1/v$ be the corresponding depth-one nominal marginal: $v=q$ without a trigger and $v=6$ on a triggered 7-fibre.

Let $N$ be the number of active depth-one rows, counted as rows even when they have coincident lines. Let $T$ be the number of **unordered** pairs among these rows whose mod-$q$ lines have distinct directions. For $q=5$ use $\delta=1/5,\ \kappa=4/5$; for $q=7$ use $\delta=19/100,\ \kappa=12/25$. Then

```math
\frac{\max(0,\alpha-\delta)}{1-\delta}
 \le \frac{X^2-\kappa T/v^2}{4\delta(1-\delta)}.
```

We are not substituting intersection densities for the current square. Rather, we lower-bound the deficit $X-\alpha$; indeed

```math
X^2-4\delta(\alpha-\delta)=(X-2\delta)^2+4\delta(X-\alpha).
```

If $\alpha\le\delta$, the corrected numerator is nonnegative because the ordered expansion of $X^2$ contains $2T/v^2$ from these pairs. Deep rows can only increase $X$, and their union is bounded by their sum. For $T>0$ use $N\ge2$ and the following bounds on the deficit.

* **Uniform reference.** Each unordered transverse pair meets in one point. At a point of multiplicity $h\ge1$, the overlap loss in the union is $h-1$ and the number of pairs meeting there is at most $h(h-1)/2\le N(h-1)/2$. Summing gives $X-\alpha\ge 2T/(q^2N)$.
* **Untriggered reference punctured at the origin.** Every depth-one active line is saturated and hence passes through the origin (all prime indices in this trial are 1 or 2). Its marginal is at most $1/(q+1)$ instead of the nominal $1/q$. Thus $X-\alpha\ge N/[q(q+1)]$, even without counting overlaps.
* **Triggered reference at 7.** Remove one line. When the algebraic origin is active this line already removes it. Every depth-one line not parallel to the erased line has marginal $1/7$ instead of nominal $1/6$, a deficit $1/42$. If there are $K$ such rows, every transverse pair has at least one of these as an endpoint, hence $T\le K(N-1)$ and $X-\alpha\ge T/[42(N-1)]$.

In all cases $X\ge N/v$ and $T\le N(N-1)/2$. The accompanying rational check bounds the square and deficit at $N=2,3,4,5$ and uses $2(1-2\delta v/6)^2$ for the normalized square term alone for $N\ge6$. These bounds prove the stated coefficients with no cutoff on the number of active lines. They do not justify a coefficient $1/2$ in the coarse triggered calculation at 7.

## Finite verification

Each selected unordered pair appears twice in the moment expansion. Multiply its two ordered terms by $1-\kappa/2$, i.e. $3/5$ at 5 or $19/25$ at 7. At 7 the factor is valid on either trigger branch, using its own nominal marginals, so the previous integration bound for the trigger is unchanged. We apply the factor **only** to genuine known depth-one pairs of distinct direction at these two stages, with at least one newly permitted even-order index-two row. The unchanged predecessor base bounds, including the two available off-anchor cuts, still apply to these retained terms because their new pointwise coefficients are nonnegative. No old-old, signed-complement, or infinite-tail subtraction is used in this diagnostic.

| Added finite charge | Before | After | Reduced ordered pairs |
|---|---:|---:|---:|
| $q=5$ | 0.015328248474 | 0.012017097975 | 338 |
| $q=7$ | 0.021899336345 | 0.018475786040 | 1,276 |
| All finite stages in the pilot | 0.063565663282 | 0.056830962479 | 1,614 |

The change cuts the combined charge at 5 and 7 by about 18%. It is not enough: the whole finite increment is still much larger than the old noncube slack of about 0.00396734. This is a measurement of upper terms, not a lower bound on the true union. For the next experiment prioritize the heaviest fibres and base overlap rather than rerunning the unmodified infinite suffix. A stronger direction-aware current nominal law can be used in a separate calculation, but does not automatically inherit these incidence coefficients.

## Separate stronger split at 7

Keep the incidence reduction only on **untriggered** 7-fibres. On a triggered fibre use the ordinary quadratic charge with direction-aware marginal bounds: an equation nonparallel to the erased direction retains its original unpunctured marginal (also at greater depth, since lifts are uniform); a parallel equation gets a factor at most $7/6$. Let $h$ be the untriggered ordered-pair factor ($19/25$ or 1), and $g$ the product of the triggered endpoint factors. Do not multiply $h$ and $g$ on the same fibre.

The 5-trigger cap relative to the retained 5-equations is $c=1/4$ when there is none, $c=1/5$ when there is a single retained transverse equation, and $c=1$ otherwise. For the transverse case one can retain the stronger equation if both have the same projected direction. The uniform-reference fraction of its lifts on the trigger is $1/5$; on the punctured 5-reference the two transverse projected saturated lines instead have empty intersection. The pointwise distortion cap at 5 is applied once to the joint event and also once in the old marginal bound. Thus integration gives the safe multiplier $h+(g-h)c$ (since $g\ge h$), without asserting independence of the trigger and the retained equation.

At 2 and 3, drop the weaker equation for matching projected directions and keep both when they are transverse. Project the resulting homogeneous fibre onto mod 16 and mod 9 for the anchor computation. Reduction to the lower powers gives its exact image: in the two-equation case the matrix is invertible mod the prime, and in the single-equation case it is primitive. On the noncube base, compatible affine fibres project to uniform translates of those homogeneous groups. For each anchor whose character maps that group onto the entire target group, its conditional hit mass is the reciprocal of its order for any target. For each pair of anchors the conditional intersection is either empty or the reciprocal of the size of the joint image. Apply the first two terms of inclusion–exclusion to any subset of these anchors and take the largest guaranteed covered proportion. This bounds the fraction of each pair fibre outside the already charged anchor union, replacing rather than stacking the earlier off-anchor shortcut. There is no conditioning of the measure on that complement.

This separate rational pilot lowers the same stage-7 added finite charge from 0.021899336345 to **0.015987345497**. It **replaces** the stage-7 row in the table, not an additional saving on top of it. Combined with the independent stage-5 incidence correction, the residual finite increment is about 0.05434252. It still exceeds the old slack by more than an order of magnitude.

From this directory run:
~~~sh
python3 -B -S check_stage_geometry.py
python3 -B -S pilot.py ..
python3 -B -S check_stage7_split.py ..
~~~
The pilot reproduces the same finite census and earlier charge ledger before computing both reductions with rational arithmetic.
