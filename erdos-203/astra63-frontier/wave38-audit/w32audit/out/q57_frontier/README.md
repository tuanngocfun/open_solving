# Statewise joint {5,7} objective refinement

Scope: same conditioned B0b base law from W23C02, same reference measure u on the fresh CRT product block, exact same five occupancy count groups and inherited moment caps. No change to the 201 excluded genuine rows, omitted tail or clipping rule.

**Pure rows:** in each q-coordinate (q=5 or 7), form a single Hunter maximum-spanning tree over selected depth-1 and depth-2 rows together. The gain across an edge is the product of individual masses if their primitive normals are transverse modulo q, otherwise zero. The determinant is a unit modulo every q-power for a transverse pair, so the lower pair intersection is exact even for differing depths. Use sum of individual masses (not n times a common mass), minus the Hunter tree weight, and maximize over all subsets for the specified occupancy counts. Take min with the prior separate-group bound. This is an upper bound for every offset.

**Mixed rows:** for a mixed $C=L_5\times L_7$ with individual mass 1/35, let $b_q$ be the maximum $q^{-h}$ over depths h=1,2 for which active count $n_h$ exceeds the total number of nontransverse pure group rows relative to C's q-normal. Any active subset with that count has at least one transverse row. Its conditional intersection density inside Lq is exactly $q^{-h}$; the whole pure union therefore has conditional density at least $b_q$. Uniform CRT reference gives

$$
\Pr(C\text{ outside }A_5\cup A_7)\le(1/35)(1-b_5)(1-b_7).
$$

This remains true regardless of dependence among offsets or active predecessor rows, since it is pointwise for fixed activation sets. Add the largest c residual caps over the seven eligible mixed rows and take minimum with the earlier mixed-only Hunter bound (survivor mixed union is a subset of the full mixed union). Then

```math
\alpha\le1-(1-\mathrm{upper}_{A_5})(1-\mathrm{upper}_{A_7})+\min(\mathrm{old\_mixed\_Hunter},\mathrm{sum\_c\_largest\_residual\_caps}),
```

clipped at 1. The product formula uses independence only of the uniform fresh q=5 and q=7 CRT coordinates, not of activations.

Exact replay tightened 4,670 of the 8,064 count-state objective caps; maximum absolute drop 21752/300125. The inherited degree-3 moment constraints remain unchanged, and the clipping transform is monotone. Any new LP result requires exact dual verification; the statewise improvement alone does not certify a numerical ledger deduction or solve the original problem.

    python3 -B -O w32audit/out/q57_frontier/tighten.py

Optional --solve uses scipy floating point as a discovery method only, followed by rational sign and all-column verification. Existing historical source dependencies are kept by the prior audited workspace.

## Exact new candidate
Optional solver discovery completed; rational certificate `dual.json` independently replayable with stdlib:

    python3 -B -O w32audit/out/q57_frontier/verify_dual.py

All 16,128 exact dual columns passed, minimum slack zero, inequality multipliers nonnegative. New same-law total ceiling 485627270384987044179557/S versus old 492946469420970724022189/S; conservative net debit 7319199035983679842631/S. This is an independently generated conditional candidate using the inherited moments and same-law clipping; second-agent proof audit not yet completed, so do not silently incorporate into global release or call the original Erdős question solved.
