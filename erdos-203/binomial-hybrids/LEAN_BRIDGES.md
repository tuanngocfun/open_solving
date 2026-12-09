# Lean foundations for the 43- and 47-smooth exclusions

These proofs formalize reusable implications from the manuscript, not the
end-to-end exclusions for either prime pool. The existing 473-prime
arithmetic certificate is unchanged.

## Replay

From this directory, with the pinned Lean 4.19.0 toolchain:

```sh
bash check_lean_bridges.sh
python3 replay/verify_peel43_rows.py
python3 replay/verify_peel_higher_rows.py --fixtures
python3 replay/verify_peel_two_rounds.py
python3 replay/verify_smooth43_fiber_bridge.py
```

Set `LEAN_BIN` to the path of a Lean 4.19.0 executable if not using elan.
The script first checks the generated survivor list against the pinned JSON
certificate, then builds with an isolated import path and warnings as errors,
then checks printed theorem dependencies against the standard axiom
allowlist (`propext`, `Classical.choice`, `Quot.sound`). None of the new
proofs uses `native_decide`, `sorry`, or a project-specific axiom.

## What is formalized

- [lean/WeightedFiberBridge.lean](lean/WeightedFiberBridge.lean) proves the identity
  between the weighted sum of active row counts and the sum of row
  intersection masses. If the finite escape set has integer-scaled mass
  at least `L > 0` and the unconditional cap for a row is `c`, it proves
  the division-free form of the bound
  `P(row active | escape) <= min(1, c/L)`. A strict bound below the
  required number of rows gives a positive-weight escaped base point
  with an uncovered fiber, assuming the geometry lower bound for
  covering fibers. No independence of individual rows is assumed.
- [lean/ReversePeeling.lean](lean/ReversePeeling.lean) proves that fewer than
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
- [lean/SmoothFiberInterface.lean](lean/SmoothFiberInterface.lean) identifies
  escape by a Boolean test against the old rows, and interprets an
  uncovered fiber as a point missing both old and new rows. It uses
  cross-multiplied integer budgets, and checks the two published
  fractions against 65 and 71 by kernel reduction. Those constant
  comparisons **do not** certify the row caps that produced them.
  Its `escape_full_of_capped_certificate` theorem composes the finite
  core escape with the verified reverse ledger. It assumes a
  `coreHit` compatibility proof transferring hits between these two
  models, not the existence of an escape in the full pool.

## First actual instance: the (43, 2) peeling block

[lean/Peel43Layer.lean](lean/Peel43Layer.lean) instantiates the local argument
on the six rows in the first round with joint order divisible by
`43²`: `22189, 73961, 77659, 96149, 355009, 576889`. Their normalized
second coefficients **mod 1849** are `328, 1158, 1103, 294, 1603, 776`.
The [independent data check](replay/verify_peel43_rows.py) matches all six
rows to the start-of-round ledger, tests primality and exact joint order,
and recomputes the projected discrete logs. Prime `90989` was removed in
the same round at `(23, 2)`, not in this block.

Lean checks the projected bases: raising 2 and 3 to `e/1849` gives
`g` and `g^s` modulo the row prime; `g^1849=1` and `g^43!=1`.
The formal argument derives the exact-period equivalence from those
two tests, not from unverified enumerated offsets. A quotient-and-carry
calculation sends any hit in a mod-`q²` congruence to an affine equation
in the next two digits; an explicit inverse of either coefficient
solves that equation as one graph. The six concrete rows already have
first coefficient one. In an incompatible lower cell the row has no
hits, so charging at most one graph is still sound.

The headline theorem `six_original_prime_targets_missed` applies to
**every** lower exponent cell and **every** choice of six targets,
including zero. It chooses an upper cell modulo 1849, retaining both
coordinates modulo 43. Any nonnegative exponent pair completing
that cell avoids the six original equations `2^A * 3^B = target (mod p)`.
It does not assert that an exponent pair simultaneously meeting all
other prescribed primary coordinates has already been constructed.

Failure checks: removing the `73961` row breaks the Lean row-count
proof; changing its slope from `1158` to `1201` (with the same slope
mod 43) breaks the Lean mod-1849 power check. The Python data check
rejects both mutations too.

## CRT milestone: assemble the (23, 2) and (43, 2) blocks

[lean/PrimeSquarePeeling.lean](lean/PrimeSquarePeeling.lean) shares the
quotient/carry, period, projection and avoidance arguments across both
blocks. [lean/Peel23Layer.lean](lean/Peel23Layer.lean) applies them to the **21**
rows of the first-round `(23,2)` block. For `90989`, the joint order is
`90988` and the normalized second coefficient is **110 modulo 529**.
The separate data replay now independently verifies both row lists and
all 14 upper moduli against the JSON first-round ledger.

[lean/PeelRoundCRT.lean](lean/PeelRoundCRT.lean) proves CRT for an arbitrary finite
list of pairwise-coprime moduli using an integer Bézout proof and
nonnegative representatives. Its `actual_round_one_grid` theorem
combines the two actual blocks: for arbitrary targets and lower
23-/43-adic cells, there is **one** exponent pair that avoids the 27
rows, preserves both lower cells, and realizes any supplied residues
for the **other twelve recorded upper moduli**. The coprimality of
those particular moduli is checked in Lean, not assumed by that
headline theorem. In particular, the other coordinates may be supplied
by positive-digit lifts rather than frozen at an old value.

The other twelve local avoidance arguments are **not** proved by this
assembly. Their residues are inputs, and the theorem does not assert
they avoid their own rows or preserve residues below their local
thresholds unless those conditions hold for the supplied choices.

Mutation checks: dropping `90989`, changing its slope by 23 (same
direction mod 23 but wrong mod 529), or replacing the `41²` upper
modulus with a conflicting `43²` are all rejected by both the Lean
build and the independent data check.

## All five prime-square blocks on the same CRT grid

[lean/PeelSquareBatch.lean](lean/PeelSquareBatch.lean) verifies the three remaining
prime-square blocks: `(31,2)` has **15** rows, `(37,2)` has **11**,
and `(41,2)` has **8**. The exact mod-`q²` projected power
certificates and local proof use the same coefficient-one argument
as for 23 and 43. The Lean build checks that the five block lists
contain **61 distinct primes**; the Python data replay rebuilds them
independently from the certificate (including their exact joint
orders and normalized slopes).

The theorem `actual_round_one_square_batch` ends in **one** exponent
pair: for arbitrary lower digits and targets it preserves the five
lower residues, misses all 61 original prime targets, and realizes
any prescribed residues at the other **nine** upper moduli. It composes
via `assemble_local_blocks`, a generic interface that can later
admit larger prime powers without replacing the CRT argument. It
does not assume simultaneous avoidance at the five verified blocks
as a separate premise: each supplies its own formally checked lift.

Mutation checks: both Lean and the data replay reject omitting the
`5477` row, changing the `44207` slope from `909` to `940`
(same normal mod 31, wrong mod 961), or replacing `29³` with a
conflicting `31³`. A separate direct-power smoke test also checked
30 seeded examples with independently chosen targets and nine other
cell residues; this is supplementary testing, not the proof.

The unresolved cells are `2^16, 3^9, 5^6, 7^5, 11^3, 13^3, 17^3,
19^3, 29^3`. Their local avoidance proofs and the later rounds remain
outside this result. The `(29,3)` block is a small next test of an
arbitrary-power lemma: its only row is `p=48779` in the recorded pool.

## First-round milestone: all fourteen local lifts

[lean/PrimePowerPeeling.lean](lean/PrimePowerPeeling.lean) generalizes the digit
carry from `q²` to `lower*q`: it preserves the residue modulo
`lower` and chooses one digit modulo `q` in each coordinate.
It accepts either primitive orientation, using projected base 3 when
base 2 does not generate the full subgroup. The divisor check tests
both factors of every sufficiently small factor pair; the general
power lemma then derives exact order from a period at `lower*q`
and a non-period at `lower`.

The documented pilot is the `(29,3)` row `p=48779`, joint order
`48778`, normalized slope **17444 mod 24389**. Its theorem
`avoid_48779` lifts every mod-841 cell and avoids any prescribed
target at that prime for every completion. The same construction
checks all nine higher-power blocks in
[lean/PeelHigherBatch.lean](lean/PeelHigherBatch.lean), including the swapped
orientation at `65537`.

The theorem `actual_first_round_avoids` combines all **14** lower
cells with no extra input cells. For arbitrary targets, there is
one exponent pair which preserves every first-round lower residue
and avoids all **89 distinct removed primes** (61 square rows and
28 higher-power rows). The coprime CRT grid and counts are also
checked in Lean. The independent replay rebuilds the orders, orientations
and slopes; the optional direct-power fixtures test 30 independently
chosen cells and target lists.

Mutation checks rejected a slope shift by 841 at `48779`, an incorrect
base-2 orientation at `65537`, and dropping `353737`.

### Round 1: preservation of the concrete survivors

[lean/SurvivorPeriods.lean](lean/SurvivorPeriods.lean) proves that equality at
every lower modulus implies equality at their LCM. Its binary modular
exponentiation computes one square per digit with a proved connection
to ordinary natural powers. If a row's period divides the LCM and both
bases have that period modulo the row modulus, equality at the LCM
implies equality of the original hit values.

[lean/PeelRound1Rows.lean](lean/PeelRound1Rows.lean) contains the **2,067** survivor
rows exported from the pinned 43-smooth certificate. Lean checks the
row count, period divisibility, and both modular-power identities by
kernel reduction in small batches. The bridge checks that the certified
period equals the LCM of the real fourteen lower moduli. In
[lean/PeelRound1Preservation.lean](lean/PeelRound1Preservation.lean),
`actual_first_round_preserves_and_avoids` proves that for arbitrary
input exponents and targets, one pair preserves **every** survivor hit
value and avoids **every** one of the 89 removed prime targets. The
adversarial row `(p=5, e=2)` passes divisibility but fails the
modular-power check.

The Python generator's `--check` mode binds both Lean round tables to the
exact reviewed JSON bytes and peel ledger. This is reproducible source
provenance, not a Lean proof of pool completeness. The local theorem
needs valid common periods, not primality or minimal orders.

### Round 2 and composition of both lifts

[lean/PeelRound2Blocks.lean](lean/PeelRound2Blocks.lean) verifies the four local
blocks `(3,8)`, `(5,5)`, `(7,4)` and `(29,2)` (27 removed primes)
and the full CRT grid, including these ten untouched moduli:
`2^15, 11^2, 13^2, 17^2, 19^2, 23, 31, 37, 41, 43`.
For each untouched modulus, both residues of the original pair are
prescribed as extra CRT cells. The `round2Core` list is formed by
filtering the already verified Round 1 rows, not by copying them.
Lean checks its count (**2,040**) and both base-period identities at
every core row using the actual Round 2 lower LCM.

[lean/Peel43Restore.lean](lean/Peel43Restore.lean) proves
`actual_second_round_preserves_and_avoids` for arbitrary exponents
and targets, and composes the two concrete lifts in reverse order.
The theorem `restore_full_pool` takes **one provided core-escaping
exponent pair** and constructs an escape for the whole listed pool
(**2,040 → 2,067 → 2,156**). An arithmetic negative control confirms
that omitting mod 43 breaks the certificate at `(p,e)=(431,43)`.
The independent Python test additionally exhibits a change in the
original hit at that prime and checks 20 full two-round lifts using
direct modular powers.

### Concrete weighted interface for the mod-43 fiber

[lean/Smooth43FiberCaps.lean](lean/Smooth43FiberCaps.lean) checks that the 185
exported rows are exactly the 43-divisible rows of the actual
2,040-row Lean core. It recomputes the capped sum and the count of 21
capped terms, using the common denominator 118020076416648806400000.
The ratio is exactly 78759170127806510076987 / 1530065992539070604047,
strictly below 65. The table is reproduced by
`python3 replay/gen_smooth43_fiber_caps.py --check` from the unchanged pinned
JSON and the Python replay. These row data and exact arithmetic do not
prove that the exported bounds hold for all target choices.

[lean/Smooth43CoreBridge.lean](lean/Smooth43CoreBridge.lean) uses a real pair of
CRT coordinates: the base period is the Round 2 lower period divided
by 43, and the final fiber is `Fin 43 × Fin 43`. Lean proves that each
old core hit is independent of the fiber. For a fresh row, the base
event is the original equation raised to the 43rd power: Lean proves
that an original hit at any point of the fiber implies this projected
event. The model does not assume that the converse holds for a given
fiber point. The theorem `escape_listed43_of_bounds` applies the
checked capped sum to those actual predicates and calls both reverse
lifts. The mass scale is an arbitrary positive multiple of the
certificate scale, so actual point weights may use a larger common
denominator.

### Offset-uniform primary cap certificate

[lean/LocalOffsetCaps.lean](lean/LocalOffsetCaps.lean) proves the normalized
line parametrization, the unique dependent digit above any compatible
lower cell, translation of line offsets, and an exact Cartesian event
mass identity. The two small weighted grids use weights in integer
units (256 and 108 total respectively). The odd grids delete the
normalized one or two zero-offset lines.

[lean/Smooth43PrimaryData.lean](lean/Smooth43PrimaryData.lean) certifies all
offsets at **164 low profiles**. Its **543 primary factors** match all
**185 actual fiber caps** by prime, order, and scaled bound. It checks
each local full-power slope directly by binary modular exponentiation,
its reduction to the low profile, the product of the primary moduli,
and the cleared-denominator cap inequality for each row. For example,
the mod-4 slope `(1,3)` has masses `[0,64,128,64]` in the 256-unit
measure, and lowering the cap from 128 to 127 fails the kernel check.

The independent `python3 replay/gen_smooth43_primary_caps.py --check` rebuilds
the full primary histograms by enumeration, not just the low tables.
For each primary modulus it checks every offset, verifies the uniform
lifting factor, and tests that translated support only permutes the
histogram. It does not enumerate the giant Cartesian product.

[lean/Smooth43CapApplication.lean](lean/Smooth43CapApplication.lean) replaces
the 185 activation-cap hypotheses by one family of primary-coordinate
factorizations of the actual projected events. The concrete CRT product
measure and that factorization are still to be connected in Lean; the
generic Cartesian identity does not establish them for this pool.

## Remaining application obligations

1. For each arbitrary target vector, construct the actual complementary
   measure and prove that the actual projected events factor into the
   certified primary equations, including the anchor translations and
   uniform lift weights. Then prove the positive escape floor for the
   1,855 old predicates under that same measure. The theorem
   `escape_listed43_of_primary_factorization` leaves this factorization
   and floor as explicit hypotheses; the cap budget is discharged.
2. Prove the geometric cover implication for the actual fresh hit
   equations: connect them to affine lines with the verified normals
   and multiplicities, then add the line at infinity and dualize. Import
   or formalize the applicable [Blokhuis theorem](https://doi.org/10.1007/BF01305953)
   before claiming an end-to-end Lean theorem. The cover threshold of
   65 is an explicit hypothesis, not a project axiom.
3. Prove pool completeness and connect the pinned list to the
   mathematical universe of 43-smooth orders at most 100,000. The
   conditional Lean theorem concludes avoidance of the listed pool.

Review checklist: the inequality must be strict; the escape floor must
be positive; the geometric threshold must count the same rows as the
weighted sum; and a round must preserve the avoidance of every row
already restored. Compile and examine `#print axioms` on the final
statement, not only on helper lemmas.

The two existing numerical certificates, `lean/legacy/Period19.lean` and
`lean/legacy/OrderCap10000.lean`, also build with the pinned toolchain. They
continue to use `native_decide` and report `Lean.ofReduceBool`
where applicable. That trust boundary is separate from this replay.
