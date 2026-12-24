# Four non-full-order primes are necessary even in standard hybrids

**Claim.** Every cover using finitely many fixed-prime hit classes and the standard polynomial-factorization cells defined in [hybrid.md](hybrid.md) uses at least four distinct primes with joint order $e_p<p-1$. This includes noncubes and cubes; the algebraic cells need not be essential. It is not a claim about arbitrary factorization or a resolution of Erdős #203.

The [pinned hybrid certificate](https://github.com/tuanngocfun/open_solving/blob/aac781275212262d00219a777f82d7e2ec1577b4/erdos-203/astra63-frontier/hybrid-saturation.md) already proves the claim for cubes by changing the initial 2,3-reference. The new argument handles *noncubes* by transferring the off-base saving from the [pure four-prime lower bound](four-nonfull.md). Do not combine the two savings.

## Local conditioning and fixed-prime exceptions

Use the whole complement of the origin mod $q$, not a chosen nonzero residue class, at every active odd coordinate $q$ in the period. The finite-period reduction in [hybrid.md](hybrid.md) handles the other odd moduli. For a nonempty saturated hit (meaning $q\nmid(p-1)/e_p$ when $q\mid e_p$), its projected line passes through the origin. Its marginal is $q/(q+1)$ times the unconditioned marginal, its intersection with a transverse saturated hit is empty, and any nontransverse pair is bounded by the smaller marginal. These statements compare the **majorants**, not every pair's actual before-and-after intersection. The argument works simultaneously for all active odd moduli by reverse CRT integration. For an unsaturated row retain the upper factor $q^2/(q^2-1)$ and the telescoping product bound $3/2$.

Use the outsider census and special-deletion recipes for 23, 47 and 71 in the pinned hybrid certificate, including the $20/71$ trigger cap at 5. Those parts of the cube argument do not require $m$ to be a cube: the cube assumption was used only for its improved base bound. In particular each of the six surviving outsider rows is saturated at its odd divisors and constrains none of 7, 11 or 23. The rows 191 (order 95) and 601 (order 75) do depend on coordinate 5. But 5 only triggers the deletion at 7, and neither row constrains 7. Integrating the conditional probability measure at 7 therefore gives a factor of 1 on every fibre of 5, and the marginal at 5 is not inflated. Here the baseline base is uniform because 3 is inactive. If the fourth-power cell is active, it is already contained in the locked $p=5$ row or its dummy replacement. This row is included in the base and is not charged separately. Normalizing anchor offsets by a translation for the finite base count does not translate the algebraic cell in the cover argument.

## Carrying over the off-base saving for noncubes

Let $U_0$ be the union of the same six base anchors as in [four-nonfull.md](four-nonfull.md), inserting dummy target classes for missing rows. Keep the same initial uniform base and put no new conditioning on it. We charge $U_0$ once, bound the other base rows as in the forest proof, and integrate the odd-stage BBMST loss only over base points outside $U_0$. The charge remains a pointwise upper bound on a base fibre. This is a restriction of the integration domain, not a renormalization or a change of the odd distortion kernels.

For each known ordered pair selected in the pure off-base argument, let $b$ be its old base cap and $d\in[0,b]$ the guaranteed deduction in the same fixed anchor configuration from one of the exclusive $J,U,H$ cases. Let $M\ge0$ be the old odd-coordinate factor, including the current-stage marginals and charge coefficient. By the saturated bounds above, the modified odd integration is bounded by $M$ pointwise in base points for the undeleted reference. For special deletions, include the old nonnegative enlargement factors, which can be bounded uniformly in the base. If that recipe uses a multiplier $F\ge1$ for this pair's majorant, we may bound the restricted term by

```math
    FM(b-d)\le FMb-Md .
```

Equivalently, subtract from the old known baseline pair sum only and keep the old upper bounds for all nonnegative excess terms. A missing or empty hit has zero actual term and obeys the same cap. The partition $J,U,H$ assigns at most one deduction to each ordered pair in the expanded second moment. The deducted sets need not be disjoint *between* pairs: the original upper sum counted that same multiplicity. No saving is taken from the signed analytic complements or infinite suffix, and none is added on top of the older pure pair savings.

All these base deductions are uniform over offsets and use the same unconditioned mod-144 base. The exact replay of 124,416 anchor configurations and the selected known full-order pair weights thus supplies the unchanged saving $s_*=64449557/10^9$, including the change from the anchor subtree charge to the exact union.

## Exact gate

Retain the same five upper routes $B+3O$, $D+2O$, $D+\tfrac{11}{10}(E-B)+O$, $G+\tfrac76(D-B)+O$, and $G+\tfrac76(D-B)+\tfrac{77}{60}(E-B)$ from the pinned hybrid certificate. They use the same stage-increment bounds relative to $B$ and cover the possible subsets of special rows. For noncubes subtract $s_*$ instead of the cube base saving. The worst is the no-special route and its exact bound is

```math
 \frac{35340450446307000671}{35690000000000000000}=0.990205952544326\ldots<1.
```

For cubes the original bound still applies: $16823445012698022905798327/16859670480000000000000000<1$. Every route for at most three non-full-order primes therefore leaves a positive residual. The usual finite-period argument gives uncovered integer pairs; it does not make the integers at those pairs prime.

## A second obstruction: the three special primes are not enough

Every such hybrid also needs at least **two** non-full-order rows outside $`\{23,47,71\}`$. Apply all three special deletions, whether or not their rows are present; extend the auxiliary period at 5, 7, 11 and 23 if needed. A missing or empty special row may use a dummy projection through the origin at the deleted coordinate (and homogeneous mod-5 and mod-7 lines for the 71 recipe). This keeps the reference supported outside every active algebraic cell. All direction and trigger caps are uniform in offsets, so the same three-special bound applies. If there is at most one outsider, add at most $O=100/3569$, by the same enlarged census.

For noncubes, the existing three-special upper bound after subtracting $s_*$ suffices even after adding $O$. For cubes, keep the cube base saving and remove only the $p=11$ stage-5 diagonal's contribution inside the union of the 5- and 7-anchor rows. Insert the 5- and 7-anchor rows into this base union before restricting the $p=11$ diagonal, even when one or both are absent or divide $m$. Use an allowed dummy target (a cube target for 7, and the locked fourth-power target for 5 if applicable). The cube base bound already charges their union of mass $11/32$; enlarging the base union with these rows both preserves an upper bound on the true base hits and permits omitting their union in the later integral. There are 16 base configurations to check on mod 12 off the 3-origin: four 5-targets, two cube 7-targets, and two $k$-parities. The least mass of that parity intersected with the anchor union is $5/32$. Equivalently, the parity meets the 5-row in mass $1/8$, the 7-row in $1/16$, and the common mass is at most $1/32$. The $p=11$ diagonal has current-stage factor at most $1/25$, including when the stage-5 reference is conditioned off the origin. The latter can only lower its marginal, and the later special cuts cannot change this stage-5 cap. Thus the diagonal deduction from the old majorant is at least

```math
(5/32)\frac{1/25}{4(29/100)(71/100)}=125/16472 .
```

The base-tree calculation and this diagonal concern different summands. No part of the noncube off-base saving is used in the cube argument. With one outsider added, the cube gap is exactly $110989350836218198762389743/173570307591600000000000000000>0$. These are two different necessary conditions (at least four in total and at least two outside the special set), not a lower bound of five in every cover.

Run `python3 verify_hybrid_four_nonfull.py` from this directory. This replays the local conditioning checks, forest and off-base computation, outsider and cube checks, and both final rational gates. It uses the pinned full-order arithmetic constants, not a new replay of the underlying C++ infinite-tail certificate. For that certificate and the pure ledger, use `replay_three_nonfull.sh` as documented in [three-nonfull.md](three-nonfull.md). No Lean formalization is asserted.
