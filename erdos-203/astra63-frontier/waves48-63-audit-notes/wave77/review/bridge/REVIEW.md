# W77 T05 projection-relaxed lift audit

**Scoped PASS and new sharp local results. Global HOLD.** Submitted T05 direct replay completed successfully: 3,654 multisets below four, no feasible solution, 154,749 DFS nodes, six projected base covers in one dilation orbit, 44/44 direct pairs in fixed-projection four-extra witness. Independent dense/highest-pivot Gaussian elimination (different from T05's sparse/lowest-pivot solver, with shortest disjunctions first) independently exhausted the same 3,654 patterns with matching stratified counts. Two additional local results follow.

## Precise minimum with original projections retained

Let q=13, m=2, Q=169, and the representative be

```
A=(1,2,11,12)
B=(0,1,2,3,4,5,8,9,10,11,12)
C=(0,1,2,6,7,11,12)
D=(4,5,6,7,8,9)
```

A lifted cover uses the relation `x'+y' in C' or x'+m'y' in D'` modulo 169, with m'≡2 (mod13). If the four lifted projections contain the four base sets (without deleting any original base residue), then selecting one actual element per residue of A and B gives subfamilies A',B' with singleton projections. Removing other A/B elements preserves the covering implication for the selected pairs. Thus to rule out total extra count ≤3, it suffices to check singleton A/B and ≤3 total additional C/D elements. This also independently proves |C'|+|D'|≥17 under these retained-projection assumptions, whether or not A/B are additionally inflated, and total cardinality at least 32.

Model each retained C/D residue by one lift digit and each possible extra occurrence by an independent new digit. All 26 **labeled** family/residue slots are permitted, including 13 previously absent slots. The count for r extras is binomial(25+r,r), giving 1,26,351,3276 for r=0,1,2,3. Every actual family has a representation among these multisets (duplicates in digit values enlarge feasibility, which is safe when proving infeasibility).

Write x'=x+13u, y'=y+13v, m'=2+13h. The exact two covering equations have forms

```
u+v−w = −floor((x+y)/13) mod13
u+2v+yh−z = −floor((x+2y)/13) mod13
```

where w or z ranges over all digit variables projected to the appropriate respective residue. For every base pair branch over all valid labeled digit memberships. Every actual lift determines one consistent branch; linear row elimination discards inconsistent branches only. The dense independent solver reproduces all T05 negative cases (see independent_four.log). A complete branch solution can be extracted by making free variables zero and triangular substitution, then directly verifying modular memberships. Unit dilation mod 169 corresponds to the base-field dilation mod 13, preserves projected support and cardinality, and leaves m' fixed. Thus the six base tuples, which are the single dilation orbit directly verified from the pinned historical log, share these results.

### New result: exact four extras possible for each new-label count 0,1,2,3,4

T05 supplies the fixed-projection witness at s=0. Independent constructive search found witnesses with exactly four added elements and s=1,2,3,4 **distinct new labeled C/D projection slots**. All four outputs have distinct actual elements and 44/44 direct memberships. Full lists and m' are in independent_four.log. One example s=2:

```
m'=106, extras=(C0,C1,C3,C10)
A'=(1,2,63,64)
B'=(0,1,2,3,60,61,62,63,121,122,168)
C'=(0,1,2,16,62,63,64,65,66,123,124)
D'=(44,45,108,150,151,152)
```

This adds new C projection slots 3 and 10, and increments two existing C slots. The exhaustive negative results below four thus give exact minimum four not only over all retained supports jointly, but also conditionally on each number s∈{0,1,2,3,4} of new labeled C/D classes.

## NEW boundary of theorem: if C/D residues may be replaced, sharp minimum is 15, not 17

Keep the canonical A/B projections (or supersets), while C/D projections may be *arbitrary*: dropping original C/D classes is allowed. Let G be the bipartite graph with 13 C-residue vertices and 13 D-residue vertices. For each pair (x,y) in A×B put the edge (x+y mod13,x+2y mod13). C/D projected supports cover this graph. Every such vertex cover contains an inclusion-minimal vertex cover. Enumerating all 8192 choices C0, the unique least D0 is precisely the neighbor set of the omitted C vertices; keep the choice only if each selected C vertex has an incident edge whose D endpoint is absent. Every inclusion-minimal vertex cover occurs exactly once this way.

Direct exact enumeration finds 399 inclusion-minimal covers by size:

| projected cardinality sum | count |
|---:|---:|
| 13 | 3 |
| 14 | 7 |
| 15 | 35 |
| 16 | 54 |
| 17 | 157 |
| 18 | 138 |
| 19 | 5 |

There is no projected cover below 13. The enumeration permits all three size-13 minimal supports, not just the original support. For a mod169 lift with at most K C/D elements, choose one lift for each residue in an inclusion-minimal projected cover C0,D0 of size n≤K, and place all other lifted C/D elements among the K−n extra slots. To exclude ≤K, allowing repeated values in the additional slot solver is conservative (pad with repeated values if fewer than K), so all possibilities are covered. The same A/B singleton-section restriction and exact linear disjunction solver apply after replacing C,D by C0,D0.

Results: K=13 tested 3 patterns, no feasible; K=14 tested 3×26+7=85 patterns, no feasible. At K=15 an explicit witness appears:

```
m'=2
A'=(1,2,167,168)
B'=(0,79,80,81,82,83,164,165,166,167,168)
C'=(1,2)
D'=(156,157,158,159,160,161,162,163,164,165,166,167,168)
```

All 44 pair memberships checked directly, with arbitrary C/D projections of sizes 2,13. Exactly |C'|+|D'|=15, total cardinality 30. This does NOT retain the original C/D projected sets and therefore does not contradict W77 T05. The retained-projection lower bound 17 cannot safely be transferred to a model where C/D classes can be replaced. This is a necessary scope warning for B2/B4, and evidence that generalizing fixed-projection obstruction can lose force. No unrestricted global model is certified here.

## Bridge wording and gate limits

- B1: LCM periodicity is elementary for a finite system of modular affine lines whose moduli divide L, with all extra escape predicates also periodic modulo some divisor of L. Add those periods to the LCM if necessary. The unsupported part is normal-form equivalence from the original arithmetic question to such a finite family with the needed density/irredundancy/depth constraints, not finite LCM periodicity itself.
- B2: full inverse-image lifts are trivial feasible lifts and do not satisfy the sought necessary bounded inflations. Retained-projection assumptions are essential; see explicit sharp arbitrary-C/D example above.
- B3/B4: new labeled projection class cost s/13 measures a sum of normalized occupied family slices, **not** the measure of the set union C∪D or a sum of global coset densities without additional disjointness/CRT hypotheses. The phrase “saving 0” is valid only as comparing the minima in the retained-projection local model: the new independent witnesses above establish sharp minimum for each s≤4. Actual global irredundancy transfers only with additional interiority/exclusivity properties, not from the bare fact of global irredundancy.
- B5: “No cutoff-free uniform finite obstruction exists across arbitrary q” is unwarranted; replace by “has not been established.” T05 does not prove nonexistence of such an obstruction.

All five bridge obligations remain OPEN. No implication of a global cover or solution, no merge/issue closure.

## Reproduce without Git writes

```sh
export ERDOS_REPO_DIR=/path/to/pinned/repo
B="$ERDOS_REPO_DIR/erdos-203/astra63-frontier/waves48-63-audit-notes"
python -B -O /path/to/source/02_tail_m6_and_mod_q2_lifts/w77_t05_bridges_b1_b5.py
python -B -O check_projection_relaxed.py "$B/wave67/review/derived-h3/small_geometry.log" --four-new
python -B -O check_arbitrary_cd.py
```
