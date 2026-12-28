# Wave 76 T05/T06/T07 independent review

**Verdict: scoped PASS for geometry, singleton lifting, and toy bridge examples; global HOLD.** All three submitted scripts ran under Python `-B -O` against the clean pinned repository, exit 0. Logs `t05.log`, `t06.log`, `t07.log`. We additionally established an exact stronger scoped minimum-inflation result and identified a mischaracterized M6 cofactor witness. No global #203 result follows.

## T05 finite-field geometry

The W75 equality proof carries forward: at size n=q−2+t, normalize the maximal nonaxial slope to 1. Missing origin line would have q−1 torus points while only q−2 nonparallel lines remain; therefore intercept set S contains 0. Each nonparallel line must meet all unused intercepts once, pairwise disjointly. The admissible extras number t(t−1) (two families of axis lines of size t−1 plus off-origin obliques indexed by ordered distinct nonzero intercepts). For every such extra, at most t−2 origin-pencil slopes are compatible on unused intercept lines. Intersection intercept c(e−1)/(e−d) is injective and excludes 0,c,c/d for oblique nonparallel e; the parallel e contributes at most one. Then all nonpencil-containing covers have at most t²−2 lines beyond slope-1 class, insufficient if q>t². This is valid for finite fields including prime powers.

T05 replay verified 41 normalized S on seven fields, true GF(9),t=3 sharpness example, both CE-A/B, positive saturated transfer examples and MODE-3. Caveats:
* `verify_sharpness_boundary_q9_t3` returns a printable boolean, not a fail-closed assertion. Live value True; fix missing require if used as certificate.
* CE-A demonstrates global irredundancy without local torus witnesses; CE-B duplicates projection. MODE-3 is two overlapping lines and one point, demonstrating masking across fibers, not itself a complete globally irredundant cover. All are toy examples, not realized affine prime-order families.
* Interiority and projection exclusivity are sufficient: if each projected line has a global witness in the preimage of the torus whose projected point lies on no other projected line, removing it loses that point. Global irredundancy alone supplies a point not in other classes, not a point whose entire fiber avoids them. Saturated classes plus an interiority witness are an easy sufficient special case, not proved in the unrestricted arithmetic model.

## T06 singleton lift audit and exact new minimum inflation

Submitted T06 is now fail-closed for listed keys, counts, orbit closure and consistency. Replayed exactly 552 covers, 43 dilation orbits, 22 complement-reduced classes. All 546 strict systems inconsistent; on six q=13 covers all 384 choices of disjunctive branch inconsistent. Full inverse images (52,143,91,78) cover mod169. This fixes the W75 print-only output checks.

The submitted `single-equation relaxation (|C'|=8 or |D'|=7)` is not a general cardinality test: deleting one strict row is not equivalent to adding one lift element, since a second lift of an existing residue can serve many constraints, including double pairs; adding a new base residue alters the projected cover. The source's actual one-row-relaxation calculation passes but needs more precise interpretation.

**New exact result restricted to unchanged projections:** For the canonical q=13,m=2 orbit, any mod169 lift with projections exactly the original A,B,C,D and any m'≡2 mod13 requires at least **four** total extra elements beyond base cardinalities (4,11,7,6), and four suffice. This is not a statement about allowing new base residues or about arbitrary global systems. Independent executable `check_extra_min.py` and `extra_min.log`. There are six base covers, exactly one common dilation orbit; multiplying all lifted elements by a unit lifting any nonzero field scalar preserves the slope and covering relation, so one representative suffices.

Let base sets be A=(1,2,11,12), B=(0,1,2,3,4,5,8,9,10,11,12), C=(0,1,2,6,7,11,12), D=(4,5,6,7,8,9). For any putative inflated A',B', choose one lift per projecting element of A,B; the selected subset is still covered by the original C',D'. Thus to rule out total extra <=3 in all four sets, it suffices to test singleton A/B and up to 3 total additional C/D lifts.

For each number n of extra C/D lifts enumerate all combinations with replacement of 13 possible base residue/family pairs. There are C(12+n,n) such multisets: 13,91,455 for n=1,2,3. This covers all distributions, even multiple added digits for the same residue, simultaneous C/D inflation. Each base element has an unknown lift digit; extra elements have independent additional digits. Permitting duplicate digits is conservative and can only enlarge feasibility. For each (x,y) in A×B a cover chooses some matching C-digit variable for x+y mod13 or D-digit variable for x+2y mod13. With m'=2+13h the exact equations mod13 are

```
u_x + v_y − w_(x+y mod13) = −floor((x+y)/13)
u_x + 2v_y + h y − z_(x+2y mod13) = −floor((x+2y)/13)
```

For each possible digit selection, sparse Gaussian elimination discards inconsistent rows; no pruning of any consistent choice. A single-option pair first supplies its equation; then exhaustive DFS tests each remaining option. Every full model is a solution of at least one of these systems, hence no surviving system is exact infeasibility.

| Added C/D lifts | Multisets tested | Incremental branch nodes | Outcome |
|---:|---:|---:|---|
| 1 | 13 | 82 | no lift |
| 2 | 91 | 1911 | no lift |
| 3 | 455 | 34820 | no lift |
| 4 | first 565, until witness | 102682 | explicit lift |

Four added C residues (1,2,11,12) work with m'=2; explicit representative modulo 169:

```
A'={2,24,92,103}
B'={10,21,43,66,77,100,122,133,145,156,167}
C'={0,11,12,45,67,79,90,102,124,157,158}
D'={9,20,44,99,123,134}
```

All 44 A'×B' pairs pass direct exact membership, cardinalities (4,11,11,6), projection same base sets. This meets the lower bound. Allowing inflated A/B cannot beat it by the subset argument. This is a local combinatorial lemma only; arithmetic density and singleton/projection necessity B2 remain open.

## T07 models and precise M6 limitation

All seven models replayed and B1–B5 remain explicitly OPEN. M1–M5 as in W75. M7 typo: base product 4×11=44, not printed 42/42. Equation `(-(x+y)//q)%q` differs from intended `(-((x+y)//q))%q` by −1 for a nonzero target residue. For consistency alone this is an invertible change of corresponding C/D digit variables, so not an invalidation of the 0/64 conclusion; nevertheless correct exact carry equations before extracting any solution. T06 and new independent verifier use correct carries.

M6 source calls one multiset satisfying only three selected cofactor conditions `joint_valid`; it is not a witness for the full maximal-prime-power cofactor constraints. Compute exact width-eight capacity map for q=13 using product of smallest possible distinct congruent prime factors:

59:0, 60:8, 61:0, 62:0, 63:0, 64:2, 65:0, 66:3.

At K=769 cap-maximizing multiset [2,42,47]+8[60]+2[64]+3[66]+753[67] has charge 465312669/38795680, satisfies the specifically checked divisibility requirements (2²,3,5) and proves the naive penalty subtraction lower than that **relaxed** witness by 1/708. But maximal cofactor multiplicities for r=7,11,47 are 1,3,1 < 7,11,47 respectively. The multiset is therefore not generally feasible for every top-digit count. It is correct to warn against additive penalties, but this toy demonstrates no-double-counting only for the selected three-condition relaxation; it does not prove a valid tight full joint bound or an unconditional global certificate. B5 must remain OPEN as the archive itself states. A full joint model must include all introduced maxima, including new large primes such as 47.

## Reproduce

```sh
export ERDOS_REPO_DIR=/path/to/pinned/repo
b=erdos-203/astra63-frontier/waves48-63-audit-notes
python3 -B -O /path/to/source/02_geometry_hensel_and_bridges/w76_t05_geometry_q_gt_t2.py
python3 -B -O /path/to/source/02_geometry_hensel_and_bridges/w76_t06_hensel_and_inverse_lift.py
python3 -B -O /path/to/source/02_geometry_hensel_and_bridges/w76_t07_bridge_b1_b5_analysis.py
python3 -B -O check_extra_min.py "$ERDOS_REPO_DIR/$b/wave67/review/derived-h3/small_geometry.log"
```

The original sources stay untouched. Keep #3/#4 OPEN and PR#2 HOLD; no unconditional transfer to prime-order/global covering systems.
