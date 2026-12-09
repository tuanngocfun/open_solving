# Lean foundations for the 43- and 47-smooth exclusions

These proofs formalize reusable implications from the manuscript, not the
end-to-end exclusions for either prime pool. The existing 473-prime
arithmetic certificate is unchanged.

## Replay

From this directory, with the pinned Lean 4.19.0 toolchain:

```sh
bash check_lean_bridges.sh
```

Set `LEAN_BIN` to the path of a Lean 4.19.0 executable if not using elan.
The script builds with an isolated import path and warnings as errors,
then checks printed theorem dependencies against the standard axiom
allowlist (`propext`, `Classical.choice`, `Quot.sound`). None of the new
proofs uses `native_decide`, `sorry`, or a project-specific axiom.

## What is formalized

- [WeightedFiberBridge.lean](WeightedFiberBridge.lean) proves the identity
  between the weighted sum of active row counts and the sum of row
  intersection masses. If the finite escape set has integer-scaled mass
  at least `L > 0` and the unconditional cap for a row is `c`, it proves
  the division-free form of the bound
  `P(row active | escape) <= min(1, c/L)`. A strict bound below the
  required number of rows gives a positive-weight escaped base point
  with an uncovered fiber, assuming the geometry lower bound for
  covering fibers. No independence of individual rows is assumed.
- [ReversePeeling.lean](ReversePeeling.lean) proves that fewer than
  `q` graphs of the form `x = f(y)` or `y = f(x)` cannot cover a
  `q × q` digit layer. It proves the strict bound is sharp using
  `q` parallel graphs. Normalized mod-`q` affine equations with a unit
  coefficient written as one give such graphs; appending a new digit
  preserves all lower divisors of the step modulus. The reverse-round
  and induction theorems then construct an escaping lift for every
  escaped core point, with per-round compatibility hypotheses
  (`stable`: old-row hits pull back; `charged`: a new hit forces a
  graph hit on some block). The proof is pointwise, not a theorem about
  pushing an entire probability measure through the lift.
- [SmoothFiberInterface.lean](SmoothFiberInterface.lean) identifies
  escape by a Boolean test against the old rows, and interprets an
  uncovered fiber as a point missing both old and new rows. It uses
  cross-multiplied integer budgets, and checks the two published
  fractions against 65 and 71 by kernel reduction. Those constant
  comparisons **do not** certify the row caps that produced them.
  Its `escape_full_of_capped_certificate` theorem composes the finite
  core escape with the verified reverse ledger. It assumes a
  `coreHit` compatibility proof transferring hits between these two
  models, not the existence of an escape in the full pool.

## Remaining application obligations

1. For **each arbitrary offset vector**, encode the original prime-hit
   events and the CRT fiber over the other primary coordinates. Identify
   the surviving old and new lists with one occurrence per prime.
2. Prove pool completeness and connect arithmetic data to that
   encoding. Establish, for each fixed offset vector, the actual product
   measure, the positive escape floor, and every old-coordinate
   activation cap (including mixed rows). Clear a common denominator of
   all weights, the floor, and the caps. Show the finite weighted sums
   satisfy the exact hypotheses of the interface. A Python table replay
   does not discharge these Lean propositions.
3. Prove the geometry hypothesis: the active rows become affine lines
   with the verified normals and multiplicities, and adding the line
   at infinity and dualizing gives a nontrivial blocking set. Import or
   formalize the applicable [Blokhuis theorem](https://doi.org/10.1007/BF01305953)
   before claiming an end-to-end Lean theorem. It is not declared as
   a project axiom here.
4. Connect reverse peeling to the recorded rounds: justify the primitive
   congruence on each digit layer (including division by the lower
   power and normalization of the invertible primitive coefficient),
   construct the CRT lift, and supply the preservation and charging
   implications for every ledger round, including previously restored
   rows. Then transport the resulting CRT escape to the original
   variables.

Review checklist: the inequality must be strict; the escape floor must
be positive; the geometric threshold must count the same rows as the
weighted sum; and a round must preserve the avoidance of every row
already restored. Compile and examine `#print axioms` on the final
statement, not only on helper lemmas.

The two existing numerical certificates, `Period19.lean` and
`OrderCap10000.lean`, also build with the pinned toolchain. They
continue to use `native_decide` and report `Lean.ofReduceBool`
where applicable. That trust boundary is separate from this replay.
