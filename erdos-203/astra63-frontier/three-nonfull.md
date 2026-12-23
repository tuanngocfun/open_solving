# At least three non-full-order primes in every finite pure cover

Let $e_p=|\langle 2,3\rangle\bmod p|$ for $p>3$. Under the finite pure-cover model (one affine hit coset per prime), there is no cover with at most two primes satisfying $e_p<p-1$. This does not exclude arbitrary finite pure covers, nor settle the existence of $m$ in Erdős #203. It does not cover the polynomial-coset hybrid model. The argument combines exact replays with an explicitly stated mathematical reduction; it is not Lean formalization or external review.

The pinned predecessor [d4597fd](https://github.com/tuanngocfun/open_solving/commit/d4597fdf43f03af44c96cf48bbca7fa2e7794646) excludes zero and one exception and proves that exactly two would lie in a 309-pair census. The pinned [projection pass 242f74a](https://github.com/tuanngocfun/open_solving/commit/242f74ae19913171e30bfe515d35a0167cda8e41) supplies exact upper bounds, with 64 at or above 1. Retain all its measures, pair complements, schedules, infinite tail, and incremental projection caps. Change only the accounting of the union of the charged events, as follows.

## 1. Replace a connected part of the base forest

Use the same uniform base on the 2,3-primary components. For the anchors $5,7,13,17,19,37$ their period is 144; higher digits do not affect their hits. The images of the simultaneous translation map on the 5 and 7 offsets have all $4\cdot6=24$ states, so set both anchors to offset 1 without loss. Enumerate the other four offsets, $12\cdot16\cdot18\cdot36=124416$ cases, on the full $(\mathbb Z/144)^2$ torus. The maximum union contains 11080 of 20736 points.

In the old guaranteed-overlap forest, these six anchors form a connected subtree. All five selected internal edges have larger weight than any edge involving a later vertex. The exact check reconstructs all 14 base primes through order 4,000,000, the old rounded base bound and a maximum-weight tree; the old tree bound for these six vertices alone is $953/1728$. Contracting their subtree and taking their union first preserves the deductions along external forest edges, because at each subsequent step its parent has already been added. The same argument preserves any base-only exception attached as a leaf; dummy anchors are allowed. Thus the uniform base union upper bound decreases by

```math
\frac{953}{1728}-\frac{11080}{20736}=\frac{89}{5184}.
```

The unchanged base-only analytic tail is still counted by the old upper bound. Apply this saving to all 309 old bounds; it removes 62 of the previously open 64 cases.

## 2. Charge the p=11 diagonal only off the base union

For the two residual pairs, the winning old recipes are conditional $5\to7$ for 71 plus the projection of 23 at 11, and the uniform projection of 23 at 11 plus a base-only leaf for 73. Neither changes the uniform reference at stage 5. Write $U$ for the full-order base union and $E$ for its complement. The event $E$ is measurable before stage 5. For full-order stage events $A_q$ the accounting identity used is the inclusion

```math
U\cup\bigcup_{q\ge5} A_q\ \subseteq\ U\cup(A_5\cap E)\cup\bigcup_{q>5}A_q.
```

A base-only exceptional row may still be attached as a leaf to $U$ in the union charge. No restriction involving that row is needed for the step-5 gain. In bounding the union of all hit events, the cost of the stage-5 hits can be bounded by their probability restricted to $E$; we may still bound all later hit costs unconditionally. The BBMST stage-5 charge bound on that restricted event is the **unnormalized** integral of its squared density majorant against $\mathbf 1_E$, divided by $4\delta_5(1-\delta_5)$. The BBMST argument is pointwise on the earlier-coordinate fibre, so restricting the set of fibres does not change the kernel.

Take just the diagonal for $p=11$ in that second-moment sum. Its order is $10$, and its base parity condition is $k$ mod 2. On the base, it intersects the 5-hit and 7-hit with masses $1/8$ and $1/12$ respectively; their mutual intersection has mass $1/24$. Consequently the base mass of the $p=11$ activation lying in $U$ is at least $1/8+1/12-1/24=1/6$, for **every** offset combination. The independent gate enumerates all $4\cdot6\cdot2$ offset triples on the full mod-12 base, obtains the same minimum, and verifies loss of that guarantee under a parallel-direction mutation.

The current $5$-fibre density of this row is $1/5$. Its diagonal appears once in the old known-pair sum, and neither the 71 conditioning at step 7 nor the extra projection at step 11 can affect its stage-5 reference. With $\delta_5=29/100$ the additional saving is

```math
\frac{1/6}{25\cdot4(29/100)(71/100)}=\frac{50}{6177}.
```

Only this diagonal is tightened. All other majorants, the signed-complement construction of the old pair sums, the later marginal bounds and the full infinite suffix are unchanged.

## Double-counting checks

- Both savings hold simultaneously for every allowed offset choice. The base bound maximizes over the anchor offsets; the diagonal saving is a uniform lower bound applying to each of those same choices and both p=11 parity offsets.
- The first saving is exclusively inside the base union of the six anchors. The second is exclusively from the p=11 diagonal of a **different** stage charge, screened to occur outside that base union. p=11 is not a vertex in the base-only forest. None of the six anchors has $5\mid e_p$.
- No new conditioning, normalization, or additional distortion factor is applied to the full distribution. Multiplying the stage-5 integrand by an indicator only changes how the union is counted. The (23,71) schedule, later distortion, and tail bounds are not recomputed or improved.

The largest of the resulting 309 upper bounds is at $(23,71)$:

```math
\frac{333243038461954816120199}{333558000000000000000000}
 =0.999055751809145085\ldots<1 .
```

Its exact reserve is $314961538045183879801/333558000000000000000000$. Removing the base saving reopens the old 64 (with both savings disabled), and retaining only the base saving reopens exactly the two holdouts. These are verifier controls, not conjectural evidence.

From the repository root run:

    sh erdos-203/astra63-frontier/replay_three_nonfull.sh /tmp/erdos203-three-replay

The command recompiles the integer wheel, regenerates the unit-shift, conditional-71 and pair traces, rechecks the two local improvements and emits the exact 309-row table (also checked into this folder as three_nonfull_pairs.csv). The Python verifier rejects the baseline if its fresh table differs from the pinned predecessor. This package is separate from the established preprint and does not submit anything to an external tracker.
