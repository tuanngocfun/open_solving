# Wave 79 T02: complete independent local replay and strengthened C-fiber multiplicity bounds

Pinned repository: `70c6167b38ffe2e745abfa824d304f129e0824e9`. Actual source replay: `ERDOS_REPO_DIR=/tmp/repo_w79 python3 -B -O w79_t02_q17_224_covers_and_mod289_lift.py`, exit 0 in 393 ms. All six declared checks pass; source reports 224/224 strict-C contradictions, 20 dilation orbits.

## Independent enumeration and obstruction

The new `independent_q17.py` does not import the supplied solver. For centered C of size 15 in F17, its omitted pair is {r,−r}, r≠0; scaling normalizes to {1,−1}. For each centered A and B, build the subset of mandatory D residues from pairs whose sum is ±1. These are the only candidates not covered by C; enumerate every centered D of the prescribed cardinality containing this subset. Expand the eight omitted pairs and canonicalize under all 16 dilations. This reverses the supplied A×D enumeration strategy.

| Shape; slope | Normalized omissions ±1 | All centered covers | Dilation orbits |
|---|---:|---:|---:|
| (9,11,15,3); 12 | 15 | 120 | 10 |
| (10,11,15,4); 4 | 13 | 104 | 10 |

For a lift of every original projected slot to exactly one element of Z/289, write x' = x+17α_x, y' = y+17β_y, c' = c+17γ_c. Every strict-C pair (x+y=c mod17 and x+my not in D) forces α_x+β_y−γ_c = −floor((x+y)/17) modulo17. This is independent of both the unknown slope digit and all D lift labels. Reverse-pivot modular elimination returns an explicit modular linear-combination contradiction for every cover. The compact JSON lists each original cover, strict-C count, and the coefficients [x,y,c,weight] of each contradiction. The independent non-solver verifier recomputes the original equations and checks zero left-hand coefficients and nonzero right-hand residue; 224/224 certificates valid. All disjunctive choices at doubly-covered pairs are irrelevant because the mandatory system is already inconsistent. This obstruction extends to every higher prime power by reduction mod289.

A proof caveat for the supplied script: it measures the strict-C-only count and independently requires combined strict inconsistency; its PASS condition alone does not require strict-C-only inconsistency 224/224. Live and independent results verify that stronger assertion anyway. Retained projected D with more than one label at existing D slots does not change the strict-C classification.

## New partial extension: duplicate C labels

Allow repeated labels at some C projected residues while retaining exact projected sets A,B,C,D. Drop all mandatory equations on those C residues; any actual lift must satisfy all remaining equations. This is a relaxation (a consistent system does not imply a feasible lifted cover). Extra A/B labels cannot evade a lower bound because one can select one arbitrary representative per original projected slot. Extra D labels at retained projected residues cannot change the strict-C incidences.

Exhaustive deletion subsets of size 0 through 4 on the 20 canonical dilation orbit representatives give:

| Shape | Number of orbits by required minimum extra C labels |
|---|---|
| (9,11,15,3) | 6 ≥5, 3 ≥4, 1 ≥2 |
| (10,11,15,4) | 8 ≥5, 2 ≥3 |

For example, a lower bound ≥5 means every pattern of up to four C residues allowed repeated labels still forces an inconsistent retained mandatory system. To obtain K extra labels, at most K projected residues can be repeated, so the bound is directly on number of additional C labels. This holds for every cover in the represented orbit because dilation by a unit lifts to a bijection of the higher ring that preserves all covering equations. It is not an exact minimum for actual lifted covers, and does not cover added/replaced C/D projections. See `extra_c_bound.py/.json`.

As a complementary constructive check, scan circular cuts and unit scalings of A/B, then use their entire ordinary mod289 sumset as C', D' empty. Directly verified pure-C replacement witnesses exist for all 20 orbits, with 19–25 total outputs. These are upper witnesses only, not sharp minima. Their existence cautions against generalizing the retained projection result.

## Governance
T02 PASS in its strictly scoped finite model; PR #2 HOLD and #4 OPEN. The new bounds do not establish any B1–B5 bridge condition, and these local covers are not global arithmetic witnesses.

`COUNCIL_CENTERING.md` separately records acceptance of the H3 balanced-shape centering theorem after checking the exact coefficient recurrence and determinant identity, with explicit proper-prime/degenerate-slope caveats.

### Completed exact relaxation classification (not exact lift minimum)

The conflict-support search in `exact_relaxation.py` finished all 20 orbits. An incompatible retained system supplies a verified linear-combination support on C residues; every deletion subset disjoint from that support is also incompatible and may be pruned. Every subset of smaller cardinality is either checked directly or pruned by one of these verified supports; a first consistent deletion subset establishes the exact **relaxation** minimum. Independent checking re-tested these reported consistency witnesses with the simpler sparse linear solver. The final necessary extra-C-label bounds are:

| Shape | Orbit histogram by exact deletion-relaxation minimum |
|---|---|
| (9,11,15,3) | 1 at 2, 3 at 4, 2 at 5, 4 at 6 |
| (10,11,15,4) | 2 at 3, 3 at 5, 4 at 6, 1 at 7 |

These are exact for deleting mandatory constraints, not for the actual lifted-cover minimization: assigning the repeated labels to deleted incidences, satisfying D constraints and covering doubly projected pairs may demand more. The projections must remain fixed. The orientation-preserving unit dilations used in the orbit reduction preserve this exact relaxed minimum.
