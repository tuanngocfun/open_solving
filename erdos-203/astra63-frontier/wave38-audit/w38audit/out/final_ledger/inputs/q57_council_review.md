# Independent q5/7 all-offset council

**CONDITIONAL PASS.** Regenerated all genuine core groups by elementary prime trial tests and exact joint-order checks. The new verifier imports neither profiles.cpp nor refine_fast.py; it uses exact Python sets of actual union masks and Prim's tree in place of Kruskal.

## Geometry

For any active shallow subset, translate the first strip to offset zero; if another direction is represented, translate the first transverse strip to zero simultaneously. The determinant of their coefficient normals is nonzero modulo the relevant prime, so the two affine translations are jointly solvable. If all strips are parallel just fix the first. Free offsets are otherwise unconstrained, including equal offsets of same-direction strips. All actual unions are represented, not only disjoint parallel strips.

For a depth-two row on (Z/q²)², its normal modulo q is nonzero. For every coarse point on its projection, its primitive linear equation leaves q exact lifts out of q² possible lifts. Thus the surviving depth-two row measure outside the shallow union is bounded by R_h/q³, R_h the maximum uncovered coarse cells on a line of its normal direction h. Summing largest residual capacities for the given deep occupancy is safe even if the separate maximum offsets are incompatible. Taking a minimum with the union Hunter cap is safe; no extra intersection charge is subtracted.

Mixed rows have fresh product coordinates, so their conditional survivor measure against pure q5/q7 strips is bounded by the product of the two conditional survivor caps times 1/35. This is product uniformity of the fresh reference coordinates, not an assumption that the predecessor activations or chosen offsets are independent. If occupancy forces a transverse active row, its conditional hit fraction is exactly 1/q^depth by determinant invertibility. The minimum of this extra survivor cap and the shallow-profile survivor cap is sound. Mixed residual rows are charged only outside pure unions; adding their largest caps and taking min with mixed Hunter cap does not subtract overlap twice.

The pure product part and mixed residual cap are monotone in each profile coordinate; componentwise dominated profiles can therefore be dropped safely. Maximizing over all remaining profile pairs and taking min with the old pointwise cap preserves an all-offset upper bound even for arbitrary coincidence patterns.

## Independent replay

Run from audit root:

    python3 -B -O w38audit/out/q57/council/check.py

This independently checks 8064 prior caps from Prim, profile counts [1,5,3,22,35,62,49] and [1,7,3,72,145,561,1214,2372,2218], Pareto cap totals 448 and 1598, and 8064 exact refined caps matching the supplied JSON. Relative to W33, 6492 states improve. Recomputed all 195 dual coefficients, requiring nonnegative multipliers beyond seven equality rows, and all 16128 inequalities in exact Fraction with minimum slack zero. Recomputed total ceiling and debit from exact Wave33 prior and inherited archived moment and extra bounds:

* new ceiling 480823850855173426192699 / 10^24;
* net debit floor 4803419529813617986858 / 10^24.

These are alternative same-law replacements, not an additional debit to W35's literal [A] or claimed [B]. The geometric caps and dual arithmetic are independently reproduced; the inherited B0b survivor law, 195 moment RHS and extra-row/analytic-tail bounds remain premises. No claim concerning general cover impossibility or Erdős #203 solution.
