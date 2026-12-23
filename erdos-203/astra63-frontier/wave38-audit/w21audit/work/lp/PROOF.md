# Independent replay and tighter joint(5,7) survivor-law LP

Scope: pure finite-periodic index ≤2 model, with the B0b eight-anchor survivor set
of minimum size 9028 on the 144×144 base. This is a local bound, not a closure
of Erdős #203. It uses the same BBMST joint block and same downstream distortion
schedule as Wave 21 Model B.

## Replay of W20A-08

The original producer runs all 8,064 product states (7×9×8×4×4). At each
of the nine deltas, an exact dual was reconstructed independently from
the supplied code and inputs, and the rational objective matched the
producer's exact fraction. A separate standard-library-only consumer
checked all state constraints, all nonnegative inequality dual multipliers
and the total. The shipped original JSON alone includes neither the vector
nor the constraint matrix and is therefore not independently pointwise
checkable without regeneration. New replay.json retains the vectors.
The W20 bound at delta=3/20 is approximately 0.664923, worse than the
already-available W18 Scarf bound 0.563918; optimal local delta=3/5 cannot
be transferred downstream without repricing distortion.

## Conditional-law LP

Let $U$ denote uniform measure on $(\mathbb Z/144\mathbb Z)^2$; let $S$ be the complement of the
eight B0b anchor hit sets, with $U(S)\ge\eta=2257/5184=9028/20736$.
For each base point, record the 5-tuple T of active top-prime counts.
The five groups are pure 5-depth1 (6 rows), pure 7-depth1 (8 rows),
mixed 5×7-depth1 (7 rows), pure 5-depth2 (3 rows), pure 7-depth2 (3 rows).
All 27 rows have a≤4,b≤2, so the local base grid resolves their activity.
Let $p_s=U(T=s)$, $c_s=U(T=s\mid S)$. Define masses $u_s=\eta c_s$, $v_s=p_s-u_s$.
Since $U(S)\ge\eta$,

```math
U(T=s)\ge U(T=s,S)=U(S)c_s\ge u_s.
```

Thus $u,v\ge0$, $\sum u=\eta$, $\sum(u+v)=1$. In particular v need not be the exact complement law:
the construction merely uses the valid lower bound η. No independence
of survival and occupancy is assumed.

Unconditional moments of u+v satisfy the old 5-group LP constraints:
the mean of each group is its sum of uniform per-row probabilities;
degree-2/3/4 binomial moments are bounded above by the zero-offset
joint kernel counts, since each subset's affine solution set is either
empty or a translate of the homogeneous kernel. For transverse pairs
at a prime r, determinant a unit mod r guarantees all affine offsets
are compatible and joint density $1/(r^a r^b)$; in the parallel case
zero remains a safe lower bound. These yield the 133 signed inequality
constraints and 6 equalities.

Add 5 conditional means and 15 conditional second moments directly to u.
For each single or pair homogeneous projected intersection $H=H_2\times H_3$,
let M(H) bound the proportion of H that can survive all anchors. To
compute it safely, drop anchors whose image on H is not surjective.
For the remaining anchors, enumerate their possible offsets modulo
simultaneous translations by H, orbit by orbit using the stabilizer
of earlier anchors; count the minimum union. Translation of an affine
intersection changes offsets only, so the same M(H) applies to all
offsets. Dividing by $|S|\ge9028$ gives conditional density at most
$D_0M(H)|H|/20736$, where $D_0=1/\eta$. When H is the full base group,
the conditional density is exactly 1 (and source routine returns
η, whose product with D0 is 1). This full-group special case is
safe without treating η as the maximum survival fraction. For all
higher-depth rows in the extra term, lifts from the projected kernel
are equally distributed under a base-supported indicator, and the
same bound is $D_0 M(H)/e$ for full row density. Add over rows/pairs to
upper-bound each relevant conditional moment. In the LP this yields
linear inequalities on u with right-hand side η times these caps.
No global rho lookup is needed.

On state s, bound top union within the uniform q5,q7 block by
$A(s)=\min(1,1-(1-a_5)(1-a_7)+h_m)$, where
$a_5=\min(1,h_5+h_{5,2})$, $a_7=\min(1,h_7+h_{7,2})$. Here h are maximum subset Hunter bounds on
the corresponding group at fixed occupancy; each MST subtracts
lower intersections only. The pure-5 and pure-7 unions depend
on distinct CRT coordinates and are independent in the uniform
block reference conditional on base. The mixed union is added with
a union bound (no independence assumed for that union).
Define $g(s)=(A(s)-\delta)_+/(1-\delta)$. The top charge is bounded by $\sum_s c_sg(s)=\sum_s u_sg(s)/\eta$. The optimization is over all 16,128
nonnegative entries u,v with the constraints above. An exact dual
certifies the upper bound: let y be free on equalities and nonnegative
on all upper-bound inequalities; require both columns of each state to dominate $g(s)/\eta$ and 0, respectively. Weak duality gives objective $\le b^Ty$.
Solver output is used only as heuristic, rational quantization followed
by an exact shared normalization-intercept shift restores every
constraint, and the consumer verifies each inequality using Fraction.

The remaining 201 genuine rows (68 tiny plus 133 rest) and all omitted
rows use first moments. Shape-tail reciprocal sum comes from
$(11/8+1/4+1)(5/4\cdot7/6-1)=77/64$; candidate row enumeration below 1,000,000
is subtracted with downward 10^18 rounding, making the residual an
upper bound. Multiply tail by D0, add affine-only per-row upper bounds,
giving exactly 290773518482846745258036851/4536893791335937500000000000.
Since $x\mapsto(x-\delta)_+/(1-\delta)$ is monotone D-Lipschitz with $D=1/(1-\delta)$, the extra
charge ≤D times this first moment. This does not rely on older rho
single-row bounds or a precomputed rest JSON exact moment.

At $\delta=3/20$, $D=20/17$ is unchanged, total joint q=5,7 cap is
487510572404618631002368736981/987228088994700000000000000000
= 0.4938175664157342..., versus 0.563918123605296 of the W18 Scarf.
This saves ≈0.07010056 locally. The corrected wave-21 partial Model B
can substitute this head cap without changing the joint block's
pointwise density cap; if all other existing bands retain their
validity, this is an additional conditional global reduction. No
claim that the total is below 1.

## Reproduction
Run from the Wave21 audit LP directory:
  OPENBLAS_NUM_THREADS=1 python run_lp.py
  python -O verify_lp.py
  python extra.py
  OPENBLAS_NUM_THREADS=1 python survivor_lp.py
  python -O verify_survivor.py

Dependencies: pinned earlier W15 affine solver and W18 enumeration code,
W18/W19 reference JSONs. New exact survivor-law consumer does not load
SciPy or NumPy, but consumes generated rational constraint data; validation
of the geometric constraint producers is the corresponding separate layer.
