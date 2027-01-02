# Independent Lean 4.19 CRT-primary abstract peeling check

**Scoped result: RELEASE** the finite combinatorial counting and extension theorem. **HOLD** the arithmetic linkage (CRT map and uniform cyclic subgroup images have not been formalized here).

File `CRTPrimaryPeel.lean` uses only `import Std` and proves:

1. `count_or_le`: number of hits of the Boolean union on a finite list is no larger than the sum of individual hit counts.
2. `union_bound`: finite-family union bound (the summed integer hit counts dominate all hits).
3. `hitCount_lt_exists_miss`: a count strictly less than the list length implies existence of an element not hit.
4. `strict_sum_avoids`: strict inequality for summed counts implies simultaneous avoidance.
5. `no_hit_of_any_false`: simultaneous avoidance is equivalent in the needed direction to each relevant Boolean predicate being false.
6. `primary_peel_step`: for each residual state, suppose the available list of primary-coordinate extensions has total affected-hit count strictly below its length. A residual state avoiding unaffected predicates then admits an extension avoiding the affected predicates as well.

The last statement formalizes the logic of one peeling step conditional on a finite cardinality inequality over every fiber. For the actual Erdős setting, the independent mathematical proof must still show the arithmetic uniformity of varying one CRT-primary coordinate pair, translate the exact rational density condition into the integer hit counts, and justify the period and unaffected predicates. The formalized statement does not establish those arithmetic facts, does not authenticate the computational ledger, and does not itself prove an order cap or Erdős #203.

## Replay

Executed twice with Lean 4.19.0, both exit 0. See version.log, compile.log and compile2.log for actual version and axiom audits. All 6 declarations have only standard Lean axioms (propext, Classical.choice, Quot.sound; subsets vary) and no sorryAx. No sorry/axiom/native_decide declarations. The standalone earlier W105 repaired Lean source was also recompiled on the same toolchain (exit 0, no output, checksum recorded, source already retained at W105 review/lean).
