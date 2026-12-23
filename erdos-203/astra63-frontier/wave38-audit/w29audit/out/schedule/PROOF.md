# Adaptive clipping and support-preserving block laws
## Scope and notation
Two abstract finite-fibre optimization lemmas. Both apply to an arbitrary finite periodic covering problem when the indicated reference laws and constraints hold. No global Erdős #203 bound or genuine-row numeric improvement is asserted. All finite profiles in a real certificate must come from the relevant common offsets, not from an average or a hand-picked profile.

Let the predecessor state be x, fresh coordinate z have uniform law u, and B(x) be the union of the active bad cells. Put $\alpha=u(B)$. For $0\le\delta<1$, a d-clipping kernel with $0\le d\le\min(\alpha,\delta)$ has density $(1-d/\alpha)/(1-d)$ on B, and 1/(1-d) off B (the alpha=0 case is just u). The density cap is $D=1/(1-\delta)$, independent of the chosen d.

## Lemma 1: finite-horizon Bellman clipping
Fix subsequent kernels or an admissible continuation policy. Let f(z)≥0 be the corresponding conditional expected *sum* of subsequent charges, or a valid pointwise upper bound for that quantity. Write $F=E_u f$ and $F_B=E_u[1_Bf]$. For $\alpha>0$ the expected immediate hit charge plus continuation cost under d-clipping is

```math
V(d)=\frac{\alpha+F-d(1+F_B/\alpha)}{1-d}.
```

This follows by multiplying the density into $1_B+f$ and summing. Its derivative has the constant sign of $\alpha+F-1-F_B/\alpha$. Thus a minimum on the allowed interval is attained at d=0 or d=min(alpha,delta). Full clipping wins if $\alpha+F\le1+F_B/\alpha$ (tie at equality); otherwise skip clipping. The formula also holds if f is an upper envelope, in the sense that optimizing the envelope guarantees a valid upper bound on true expected future charge provided the envelope remains valid for the chosen continuation policy. For a finite tree of fibres, backward induction with this local minimization constructs a marginal-preserving law whose total charge is no larger than the full-clipping law for that fixed offset profile and terminal cost. Every kernel retains the original D cap. This is a policy, not a single scalar choice of delta, and the cost of certifying it robustly across offsets is an open computational problem.

**No-go check.** If 0≤f≤1 pointwise, then $F\le1-\alpha+F_B$, implying $\alpha+F-1-F_B/\alpha\le0$. Full clipping is already optimal. Uniform scalar terminal f also gives no improvement. Thus this path only improves the usual additive charge majorant where subsequent conditional risk can exceed 1 and varies over a fibre. It cannot improve a correct exact probability-of-union calculation by this argument alone.

**Exact abstract fixture.** Two equally probable predecessor states. In both, X=F5² and B is a line of mass 1/5, delta=3/20. In state H let $f=2\cdot1_{B^c}$; in L let f=0. These can represent additive subsequent charges, not a probability of one event. Full clipping gives $V_H=33/17$ and $V_L=1/17$, mean 1. Skipping H and clipping L gives mean (9/5+1/17)/2=79/85<1. This is a numerical demonstration on abstract fibres, not a genuine arithmetic construction.

## Lemma 2: optimize a block without increasing prior-support caps
Fix a contiguous block of stages $I=\{r_1,\ldots,r_k\}$ and a predecessor state x. On the product of fresh coordinate groups $Z_I$ take reference $u_I$=product of their uniform laws. Let $B_I(x)$ be the union of all bad sets charged in that block, including activation dependencies within it. Let the inherited per-coordinate caps be $D_r\ge1$.

A joint law $K_x$ on $Z_I$ is admissible if nonnegative, normalized, and for every nonempty subset $T\subseteq I$ and point $z_T$ of $Z_T$ it satisfies

```math
K_x[Z_T=z_T]\le u_T(z_T)\prod_{r\in T}D_r.\tag{1}
```

In particular T=I bounds joint density. Each constraint is linear in the law, so minimize $K_x(B_I(x))$ by a finite linear program. The original sequential law is feasible: integrate its conditional transition kernels backwards, ignoring all future coordinates after the latest constrained one. At each constrained r apply its pointwise D_r density cap and sum unrestricted earlier coordinates with normalized kernels. Iterating gives (1), even when each transition depends on every earlier coordinate. Therefore the LP optimum is at most the sequential probability of B_I, itself at most the additive old block charge. Unlike clipping with just the full-density cap $D_{\mathrm{block}}=\prod D_r$, this LP respects every marginal support cap. Restricting to the full-density cap alone attains minimum $\max(0,1-D_{\mathrm{block}}u_I(B_I^c))$, but that relaxation is in general UNSAFE for downstream pair estimates that depend on only some of the stages.

### Why (1) is enough to preserve the old *generic* CRT pair budget
For a downstream prime or pair of primes, their full intersection condition in the exponent lattice factors into local congruence conditions over its prime-power coordinate blocks. On a given block I, a pair with both orders coprime to r imposes no condition on that coordinate. Let T⊆I be the union of their constrained coordinates. Its event on the block is $A_T\times Z_{I\setminus T}$, possibly empty. Summing (1) over A_T gives

```math
K_x(A_T\times Z_{I\setminus T})\le u_T(A_T)\prod_{r\in T}D_r.
```

The RHS is constant in x when the local congruence cells and uniform reference are fixed by the offset tuple. It is a generic domination bound uniform over x. When multiplying such CRT bounds across earlier and later blocks, work backward from the latest coordinate and integrate each unconstrained suffix away; apply the uniform conditional bound to the relevant event in each constrained block. This requires no independence of block transition laws or of activations. Thus the inherited product-of-support distortion factors remain valid for the generic pair law. If a pre-existing block has a *pooled* cap, such as one cap D for either 5 or 7 (not D²), treat that block as an indivisible coordinate or enforce its exact pooled support map in (1), including internal subsets. Do not split a pooled block and replace its cap by an ordinary product.

This preservation does NOT justify using any more refined inherited estimates that depend on exact sequential clipping transitions, q/r direction-specific predecessor geometry, or a nonuniform reference. The true block law may change all such specialized estimates; recompute them or revert to a valid generic cap. For a nonuniform reference, (1) must use the true reference marginals and any generic CRT-factorization argument must be independently justified; pair intersections cannot just be evaluated as uniform counts. A uniform cap also does not let one subtract a computed mean from a worst-offset global ledger. The LP is adaptive to predecessor states and actual offsets, and a certificate must bound the worst legal offset configuration and use consistent head/tail envelopes. It is a promising block optimizer, not by itself a global proof.

### Exact abstract LP fixture
Use X=F11², Y a uniform finite grid. Let B1 be one X-line and B2 the cylinder over a disjoint parallel X-line (when that prior line is hit, B2 covers all Y). D=20/17, delta=3/20. The sequential algorithm deletes B1 and then charges the B2 fibre, giving total block hit 1/10.

A different joint law is uniform conditional on the three X groups: B1 mass 0, B2-line mass 7/187, and the nine remaining X-lines total 180/187. Let Y be uniform independent. X density on the nine safe lines is D; on B2 it is 7/17≤D; Y density is 1 and joint density≤D≤D². Thus all subset marginal caps hold. The hit mass is 7/187, optimal since the nine safe lines have reference mass 9/11 and capacity D*(9/11)=180/187. This improves even the sequential union mass, not just double counting. This is an abstract finite profile, not an arithmetic claim that such activation cylinders can be forced by genuine prime rows.

## Practical priority / stop rule
1. First generate a complete same-law Heavy-16 positive pair partition and hard gate the current corrected ledger. This has concrete data and avoids extra global assumptions.
2. For a promising adjacent pair q,r (e.g. q=11,13), extract *actual* conditional profiles on a verified finite head; compute exact robust LP duals with (1), compare to old block hit and document largest fibre benefit. Preserve all prior-support costs and certify the omitted tail under the same reference. Abort if no material gain across all relevant offset phases or if the needed conditional tail envelope costs more.
3. Bellman clipping becomes relevant only after a nonconstant pointwise continuation envelope is available. A scalar tail bound makes the policy gain zero. Avoid sweeping more scalar delta values with the same generic product caps.

Reproduce both fixtures and the derivative/no-go assertions with:

    python3 -B -O verify_schedule.py

