# Four necessary non-full-order primes for a finite pure cover

A finite pure covering system has at least four primes with joint order $e_p<p-1$. The prescribed polynomial-coset hybrid is treated separately in [hybrid-saturation.md](hybrid-saturation.md). Neither result resolves Erdős #203.

## Restrict the accounting, not the measure

Retain the verified distortion kernels, analytic complements and infinite suffix of the [309-pair replay at a02e1ae](https://github.com/tuanngocfun/open_solving/commit/a02e1ae85a86ef8a0c30145d391daa7a713b0ac7). Let $U_0$ be the union of the six anchor cosets used there. As in the proof at a02e1ae, replace their connected subtree by its actual union, and integrate all odd-stage charges outside $U_0$. Because the initial base determines $U_0$, the BBMST inequality holds pointwise on these fibres before integration. There is no renormalization. Write $x=|U_0|$ on the mod-144 base, and $y$ for the smaller intersection size of $U_0$ with either $k$-parity class.

Look only at known full-order pairs from rows of order at most 50,000, with stage $5\le q\le499$. For each ordered pair at the same stage use the exact weight of the published known-pair upper majorant: the current fibre factor $1/(u_i u_j)$, the charge coefficient $1/[4\delta_q(1-\delta_q)]$, and the CRT factors. On earlier odd coordinates include the existing cap $\lambda_r$ once and the larger primary index unless known transverse. The base rule is the same with no distortion. Do not change the unknown-order or mixed-order pair bounds.

For pairs of the same mod-2 direction use these disjoint deductions:
1. If both $2,3$-primary indices are 2, an active base condition is one $k$-parity class (the full-order residue filter forces that direction). If the offsets disagree, the intersection is empty; otherwise restriction deletes at least fraction $2y/20736$ of the original base majorant. Sum the full weights of this group into $J$.
2. For every other pair whose common direction is different from that of the 5-anchor ($k+\ell$ mod 2), keep the stronger base 2-primary equation and drop the weaker. This uses the same upper density $2^{-\max}$ as before. Its intersection with the 5-anchor is exactly a quarter of that density, by transversality at 2. Keep every other CRT upper factor; contribute a quarter of the pair weight to $U$.
3. For a pair in the 5-anchor's mod-2 direction, use the 7-anchor (transverse at 2). When the set of present 3-primary slopes is empty or consists of a single slope different from 7's, drop the weaker 3-equation if both are present. The surviving product base condition meets the 7-anchor in a fraction $1/6$ of its original majorant. Contribute one sixth to $H$. Other pairs get no deduction.

With the same earlier kernels, their bounds can be integrated in reverse CRT order uniformly at every base point. Any later projection cap or conditional-71 factor multiplies the odd factor by a number at least one, independent of the base once earlier odd coordinates have been bounded. Thus the reduction by the *unmodified* known-pair deduction remains valid. Equivalently one can retain the full old upper bound on each nonnegative incremental charge and deduct only from the baseline known part. The analytic complements, later upper bounds, optional forest leaves and direct exceptional costs stay unchanged. These deductions **replace**, not add to, the two improvements at a02e1ae.

The independently enumerated subset has 2,201 rows and 82,135 ordered within-stage pairs. Downward floors at scale $10^{12}$ are 32517165945, 23660176241, and 6597330669 for $J,U,H$. Exact enumeration of all 124,416 anchor configurations gives

```math
 \frac{953}{1728}-\frac{x}{20736}+\frac{2y}{20736}J+U+H
 \ \ge\ \frac{64449557}{10^9}.
```

The minimum for the lower-rounded weights is at $(x,y)=(11080,5428)$. This uniform replacement saving is valid for the unmodified, conditional-71, and projection recipes used in the old ledger.

## Reduce arbitrary orders to five primes

Let $w(e)=e^{-1}\prod_{q\mid e,\ q\ge5}(1-\delta_q)^{-1}$ be the ordinary row mass cap. The frozen schedule gives $w(e)\le e^{-3/4}$ (each factor is at most $q^{1/4}$). In each of the old pair recipes any third row's mass can additionally grow by at most $5/3$: the largest simultaneous deletion cap is two lines at 5; distinct projections cost less, as do the conditional-71 recipes.

There is now a uniform pair reserve
$\eta=80262102074309019/2000000000000000000$.
For pairs in the 309 ledger, subtract the new saving from the original upper bound (the column *before* the two previous deductions). For pairs rejected by the predecessor directional or ordinary mass gates, the selected old bound was below 1. For a pair with a light row outside the old weighted census, use the old uniform single-exception gap $69/50000$ for the other row, then add at most $7/6$ times the light row's weight. This gives an upper bound at most 1 before the new saving, using one of the same-base reference measures. Thus in every case the same new reserve applies.

For exactly three exceptions, apply this to each of their three pairs. The third must satisfy $w(e)\ge3\eta/5$, hence $e\le143$. Direct GCD residual checks for the 52 orders meeting the weight test (largest 70) give five possible primes: 23, 47, 71, 73, 431. Using the ledger's pair recipes and adding the last row with only the projection factors that actually divide its order excludes all ten triples. The worst is $(23,47,71)$,

```math
\frac{4084538683538884227961}{4100250000000000000000}
=0.996168205240871\ldots<1.
```

The cases of at most two exceptions are excluded at a02e1ae. This establishes the stated pure-cover result, with no cap on the joint orders of the full-order background.

Run from this directory: python3 verify_four_nonfull.py. This uses the pinned old ledger, recomputes the new rational saving and census, and checks all ten upper bounds. The earlier diagnostic verify_three_exception_reduction.py uses only the a02e1ae savings and thus leaves 537 triples; it is not the final gate.
