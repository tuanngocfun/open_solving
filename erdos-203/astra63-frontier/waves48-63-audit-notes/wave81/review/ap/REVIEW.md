# Wave81 T05 independent audit — scoped PASS, global HOLD

Pinned input HEAD d8b90c1ecadac036fc0fdc9e2e0626ac85fd5b8e. Actual source command:
```sh
ERDOS_REPO_DIR=<pinned-checkout> python3 -B -O <source>/w81_t05_ap_2040_and_q17_audit.py
```
Exit 0, complete JSON t05_live.json; 28 base cases, 2,040 AP configurations, 92 necessary-consistent, zero full covers; 224/224 q17 modular contradictions, 20 deletion lower bounds, explicit 23-slot mixed witness covers 99/99 pairs. Classification 8/9/3 is arithmetic of pinned prior search summaries, not a fresh exhaustive unrestricted witness optimization. The mandatory-C modular contradiction and deletion bounds remain sound: any extra C slot at a projected label removes that label's constraints from the necessary system; consistency after deletion does not construct a cover. Distinct local C/D replacement searches do not prove optimality. Using q17_independent.py, independently verified all 224 listed cover rows partition exactly into the 20 disjoint dilation orbits and all 20 historical pure-C witnesses directly modulo289.

## New: two-new-residue extension and exact construction

Executed two_residue_extension.py against the T05 exact sparse solver; independently generated options from all pairwise choices of *two distinct previously absent projected residues*, in C and/or D, all nonzero slope digits. Each candidate has fixed singleton A/B lifts and fixed singleton output projections; retained original C/D residues. Results:

| q,k | configurations | mandatory system consistent | actual full cover |
|---|---:|---:|---:|
|13,4|180|108|0|
|17,2|1456|400|0|
|17,3|1456|0|0|
|17,4|1456|0|0|
|19,1|2754|594|18|
|19,2|2754|0|0|
|19,3|2754|0|0|
|19,4|2754|0|0|
|total|15564|1102|18|

For each branch the exact solver recursively either imposes a previously consistent linear option or rejects all options; constraints are preserved under strengthening. At each SAT result, extracted actual digit assignments by back-substitution and verified all 121 original input pairs. This uses the same finite solver as T05 but independent two-residue input generation. No additional proof certificates for UNSAT exported.

**Analytic witness, arbitrary depth:** for any proper prime q>=19, any r>=1, and any slope m congruent to -1 modulo q, use A=B={-5,...,5} modulo q^r. For k=1 take C={-8,...,10}, adding residues 9 and 10 to the old interval [-8,8]. C has exactly 19 distinct projections for every q>=19. Only sums -10 and -9 lie outside the integer interval C, and the three associated input pairs are (-5,-5),(-5,-4),(-4,-5). Define D to consist of the three actual values a+m b modulo q^r. Their projections mod q are 0,-1,+1 respectively, so D retains exactly the old k=1 projection with distinct singleton lifts. Thus all pairs are covered, for any such m and any depth. Total output slots 22, versus 20 original. The 18 SAT cases at q=19,k=1 are supplied by this single projection pair with every nonzero slope digit; W81's zero/one-extra obstruction proves two distinct newly added residues are necessary and sufficient in that specific fixed-singleton nontrivial-digit q=19,k=1 model. This does not address duplicated projected labels or alternate input projections, and is not a global arithmetic covering theorem. Live bridge_construct.py verifies 60 q/r/m examples; construction proof is general.

B1–B5 and Issue #4 remain OPEN; hold PR #2/default merge. Source replay verifies local obstructions, no overall Erdős #203 resolution.
