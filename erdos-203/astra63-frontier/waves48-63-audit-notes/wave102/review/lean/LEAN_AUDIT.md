# Wave 102 independent Lean 4.19.0 audit

**Original compile: FAIL.** An exact, unedited copy of the submitted Lean file (SHA-256
`beffd21d57e04864693ba73a39afe6624671c61855baa7b9f93d1835e6cf3eda`)
was checked with the official native Linux x86_64 Lean 4.19.0 binary, commit
`6caaee842e94`. See `toolchain.log` for origin/hash/version and
`exact_compile.log` for the actual compiler output, including exit status 1.
A token scan for no `sorry`/user-defined `axiom` does not establish elaboration.

Two proof sites fail:
* Line 69, `filter_length_mono`: the simplifier rewrites nested filters to a
  conjunction but the induction hypothesis retains an incompatible expression;
  the four Boolean cases each leave an unprovable arithmetic goal.
* Line 221, `fan_upper_bound_sound_pool`: simplification rewrites Boolean
  membership to propositional membership without deriving the latter's
  negation.

**Minimal separately stored repair: PASS.** `W102FanBound_repaired.lean` and
`W102FanBound.patch` change only proof bodies, keeping definitions and theorem
statements unchanged. For the first use the standard List sublist filtering
lemma followed by length monotonicity; for the second use the actual Boolean
case equation rather than broad simplification. The repaired file (SHA-256
`43ba784de577db1ebdbe7e238f7f6ba9a39432b10d7ae46e4bee0cfa903f520d`)
compiled with exit 0 and no warnings. Appending `#print axioms` to a separate
temporary copy found only standard Lean dependencies `propext`,
`Classical.choice`, and `Quot.sound`; no `sorryAx`.

## Semantic scope

The abstract inequality is sound. For a center choice let M be the union of
center-covered witness indices and U its complement. Any full covering
assignment would require every index in U to lie in a fan coverage set.
The union bound gives |U| <= sum over each fan's actual coverage inside U,
which is <= the sum of each fan's maximum attainable coverage. Hence
|M| + sum of the maxima cannot be less than the witness-list length if a
full cover exists. Duplicate witness points are handled by counting their
indices; repeated fan moduli may overcount but cannot make the bound
unsound. Center moduli outside the nominal pool only strengthen the assumption
and do not invalidate the implication.

Independent tiny set oracle: all 32,768 pairs of Boolean coverage relations
at two and three residue choices on a 3-point witness set, 196,608 complete
assignments; no inequality or false strict-bound violation
(`check_fan_semantics.py`, `abstract_semantics.log`).

Important boundaries:
* The specialized statement assumes a positive modulus list and an already
  universally strict fan bound. It proves existence of a witness not
  divisible by any listed modulus for any natural m; no numerical GCD,
  complete factorization, primality, order, certificate-value, or specific
  period is verified inside Lean.
* The general hBound quantifies over unbounded center assignments; reduction
  to the finite residue search used by the C++/Python computational verifier
  needs separate theorem/instantiation. For the concrete modular predicate,
  congruence makes this reduction mathematically natural, but W102 does not
  formalize a checked bridge from its JSON witnesses.
* No global Erdős #203 result, hybrid/out-of-pool exclusion, or H3 theorem
  follows. The repair is a checked conditional finite-cover lemma, not a
  formalization of the 32 numerical certificates and not a reason to close
  Issues #3/#4 or merge the entire PR.

Recommendation: accept the mathematical lemma only under its stated
preconditions and incorporate the compiling patch on the review branch;
retain the submitted Lean file unchanged as provenance.
