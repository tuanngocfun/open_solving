# W82 T01 independent specialist review

## Replay and independent coefficient oracle

The submitted T01 was run at pinned PR head 914d2112fdab9a8c60398037a4931aeabf639b46:

```sh
python3 -B -O w82_t01_78roots_and_8exceptions_closure.py --repo CHECKOUT --out t01_replay.json
python3 -B -O independent.py --repo CHECKOUT --out independent.json
python3 -B -O rank2_search.py --out rank2_search.json
python3 -B -O verify_results.py --dir .
```

Source replay PASS all ten checks in 15,976 ms, 74/2/2 and 4/4/0 respective partitions. Independent alternate coefficient extraction uses the binomial formula for the coefficient of `(1+x)^c(1+mx)^d`, dense polynomials modulo q, forward elimination with back substitution, and exact recurrence for reciprocal coefficients. It matches all 74 and 4 nonzero-v2 elimination weights, not just their sums: 2 at W4, 56 W6, 8 W7, 7 W8, 1 W10; 4 at W12 for eight exceptions.

**Scope tightening:** Source T01 normalizes h2 to a nonzero vector and only proves inconsistency on that locus. Independent alternate computation also tested h2=0. When the M3 kernel is nonzero, its dimension is one for these rank3 candidates; normalization over the algebraic closure is valid by cubic dilation. All 21 such nonzero-h3 branches on the 78-set and both on the 8-set are eliminated. When M3 rank is full, no nonzero h3 is possible. For h2=h3=0, the moment recurrences with full active rank force all coefficients zero (hence repeated roots, invalid for distinct local sets) in 72 of the 74 eliminated candidates and all eight exceptions. Two rank3 cases eliminated on nonzero-h2 locus at W4 have an additional rank defect when h2=h3=0: (4,11,9,4), q=73,m=57; (4,11,7,6), q=4859273,m=4178242. Both M4 nullities are exactly one. If h4=0 all later active matrices have full rank, giving all roots zero; if h4 is nonzero, fourth-root dilation over the algebraic closure normalizes its scalar to one and the independent recurrence gives inconsistency at W8 in both cases. The two rank3 cases with genuine covers need no impossibility argument. This continues to rely on the inherited centering/necessary moment theorem. It is a statement about local sets in those finite fields, not arithmetic realizability.

## New closure of both rank2 undecided cases

A different algorithm searches a direct bipartite incidence graph, whose vertices are C-residues and D-residues and whose edges are A×B pairs. Integer bitsets encode adjacencies; recursive exact branching chooses one endpoint of an uncovered edge subject to separate cardinality budgets. Candidate A,B were centered with zero cubic power sums as a search heuristic; because we exhibit actual covers, no assumption on completeness of this filter is needed.

- `(4,11,8,5), q=19, m=2`: A=[1,3,16,18], B=[0,2,4,6,8,9,10,11,13,15,17], C=[1,3,5,7,12,14,16,18], D=[0,2,4,15,17]. 44/44 pairs covered, 0 uncovered.
- `(4,11,7,6), q=17, m=9`: A=[1,2,15,16], B=[0,2,3,5,6,8,9,11,12,14,15], C=[0,1,4,7,10,13,16], D=[2,5,8,9,12,15]. 44/44 pairs covered, 0 uncovered.

This makes the scoped 78-candidate local existence partition 74 eliminated, 4 explicit covers, 0 undecided (instead of submitted 74/2/2). The eight W4/W6 exception partition remains 4 eliminated, 4 explicit covers, 0 undecided. Direct verification of all eight local cover witnesses checks cardinalities, ranges and every pair against the original sum/difference condition, recorded in direct_cover_verification.json. These are two ledgers, not necessarily disjoint counts; do not add without key deduplication.

## Governance

HOLD. The finite classification is not a global counterexample or arithmetic proof. Further local identity checks cannot eliminate the new true covers. Arithmetic-prime compatibility, non-singleton lifting, other generic rank2 loci and Issue #3 remain outstanding. Source/gate should distinguish the v2≠0 locus from complete local elimination, and explicitly record the separate zero-v2 reasoning and direct rank2 witnesses.
