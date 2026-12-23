# Support- and geometry-aware predecessor pair cap (local theorem)

**Scope:** standard marginal-preserving BBMST clipping on one fresh fibre, with arbitrary finite collection of active bad cells. The result is independent of DP1 and provides an all-offset *formula*, not a globally repriced bound. No numerical saving is subtracted from Wave 29 or 30.

## 1. Exact defect identity

Let `u` be the reference probability law of the fresh block, `B = union_i B_i` its active bad union, and `A` a fixed fresh-fibre target event. Put
`a_i = u(B_i)`, `alpha = u(B)`, `b = u(A)`,
`beta = u(A intersect B)`, `beta_i = u(A intersect B_i)`,
`beta_ij = u(A intersect B_i intersect B_j)`.
Take `0 <= delta < 1`, `d=min(alpha,delta)`, `D=1/(1-delta)`.
For `alpha>0`, the standard kernel has nonhit density `1/(1-d)` and hit density `(1-d/alpha)/(1-d)` relative to `u`. The formula extends with the uniform kernel to `alpha=0`. Thus, writing `phi=d/alpha` (or zero for `alpha=0`),

```math
\begin{aligned}
K(A)&=\frac{b-\phi\beta}{1-d}\\
&=b+\frac{\phi(b\alpha-\beta)}{1-d}.
\end{aligned}
```

In particular `K(A) <= b + D*(b*alpha-beta)_+`; also `K(A) <= D*b` and `K(A)<=1`. This proof holds even for nonuniform reference fibres, provided the actual reference law is used.

Let `R = sum_i 1_{B_i}` and `U=(R-1)_+`; then `1_B = R-U` and the exact defect identity is

```math
\begin{aligned}
b\alpha-\beta={}&\sum_i(ba_i-\beta_i)\\
&+(1-b)u(1_A U)-bu(1_{A^c} U).
\end{aligned}
```

Here `u(f)` denotes expectation. Because all terms being dropped are nonpositive, a safe nonnegative defect upper bound is

```math
\begin{aligned}
T={}&\sum_i(ba_i-\beta_i)_+\\
&+(1-b)\min\left(\sum_{i<j}\beta_{ij},\sum_i\beta_i-\max_i\beta_i\right).
\end{aligned}
```

The maximum and both sums are zero if there are no bad cells. The first alternative follows from `U <= sum_{i<j} 1_{B_i intersect B_j}`; the second is exact inclusion-exclusion for excess multiplicity, since `u(1_A U) = sum_i beta_i - beta` and `beta >= max_i beta_i`.

Combining independent valid upper bounds, safely,

```math
K(A)\le\min\left(1,Db,b+Db\sum_i a_i,b+DT\right).
```

One may also use the sharper pointwise coefficient `1/(1-min(delta,sum_i a_i))` instead of D when the sum is known; the exact formula uses `phi/(1-d)`.

## 2. Unit determinant and direction grouping

For the **uniform** reference on $(\mathbb Z/r^M\mathbb Z)^2$, let the target A specify a single primitive linear congruence at depth v, and let $B_i$ specify a primitive linear congruence at depth w. If their coefficient determinant is a unit mod r, the two forms define an invertible map on the fibre. Hence `beta_i=b*a_i` exactly, including arbitrarily deep congruences. The first-order defect vanishes regardless of offsets.

If every active B_i has this property relative to A, only the overlap excess inside A can inflate its mass. With one transverse bad cell, $K(A)=b$ **exactly**, whether $\alpha\le\delta$ or $\alpha>\delta$.

More generally, partition the active bad cells into groups such that each group's union is measurable in one common primitive linear functional independent of A. Then each group is itself independent of A; apply section 1 to these group unions. The pair penalty is now only cross-group. Over $\mathbb F_r$ one may group by slope. At higher depth, agreement of slopes mod r alone is NOT sufficient: on (Z/9)^2 let A be x=0 mod 9, B1 be y=0 mod 9, B2 be y+3x=0 mod 9. Both B1 and B2 are individually transverse to A and share their slope mod 3, but $\alpha=15/81$, $\beta=1/81$, and $b\alpha-\beta=2/243>0$. The replay includes this regression.

Over $\mathbb F_r$, suppose n distinct active bad lines are all transverse to the target line A, and their intersections with A occupy k distinct points. Then

```math
\begin{gathered}
b=1/r,\quad\beta=k/r^2,\quad\alpha\le n/r-(n-k)/r^2,\\
b\alpha-\beta\le (n-k)(r-1)/r^3.
\end{gathered}
```

The union bound sharpened by excess multiplicity on A proves the inequality. Equality in the defect holds for distinct transverse lines all concurrent at one point on A. This is a sharp local obstruction to any claim that multiple transverse deletions are individually independent as a union.

## 3. Integration over the predecessor law

Let $E_0$ be the predecessor projection of the target pair, and $I_i$ be the activation event of predecessor bad row i, with fixed fresh congruence cell $B_i$. For each predecessor x, replace $B_i$ by empty unless $x$ is in $I_i$. Write $d_i=(ba_i-\beta_i)_+$, and use the pair-overlap branch of T. Integrating the preceding inequalities against `1_E0 mu_<r` yields

```math
\begin{aligned}
\mu_{\le r}(E_0\times A)\le\min\bigg(&Db\mu(E_0),\\
&b\mu(E_0)+Db\sum_i a_i\mu(E_0\cap I_i),\\
&b\mu(E_0)+D\sum_i d_i\mu(E_0\cap I_i)\\
&\quad+D(1-b)\sum_{i<j}\beta_{ij}\mu(E_0\cap I_i\cap I_j)\bigg).
\end{aligned}
```

The target A is a fixed CRT fibre projection (including the empty set), and coefficients are constant for a fixed offset profile. For varying or nonuniform reference use justified pointwise caps; no unit-determinant independence is automatic for a nonuniform reference. Independently upper-bounding every nonnegative factor over common offset assignments is conservative. Recursive upper bounds for predecessor intersections are well founded because they involve only earlier blocks, exactly as in the Wave 28 pairlaw lemma. If the target pair has rank one at r, every transverse row has $d_i=0$. If rank two, no such guarantee exists: the q11 genuine fixture has A={(0,0)}, one bad line excludes A, and actual multiplier 11/10 >1.

For a global ledger, all predecessor rows (including the infinite tail) must be covered by valid positive majorants of the single-activation and double-activation sums, and the original joint 5/7 support convention must be preserved. Apply any improvement by taking minima of valid *positive genuine-pair caps*, not by subtracting arbitrary local or signed aggregate estimates from the global score. The pair branch introduces quadruple predecessor events, so it is an algorithmic research direction, not an established global improvement.

## 4. Cheap exact regression

`python3 -B -O verify_geometry_cap.py` tests finite-field line subsets and high-depth congruences with exact rational arithmetic, the q11 no-overlap fixture, the mod9 wrong-grouping counterexample, and a two-prefix nonuniform predecessor integration fixture. It compares exact normalized clipping, both defect inequalities, and the pointwise and integrated bounds. No package dependency or bare assert is used.
