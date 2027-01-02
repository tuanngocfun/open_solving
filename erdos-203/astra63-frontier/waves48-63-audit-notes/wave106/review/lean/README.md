# W106 Lean audit

The source contains nine theorem declarations: union/counting, avoidance, peeling and scaled integer density. It contains **no H3BalancedObstruction theorem at all** despite the opening comment promising square completion and 2x2 determinant exclusion. It imports `Std` only, no number-theoretic CRT/cyclic subgroup link, no arithmetic H3 model. No `sorry` or `axiom` declarations; this is not evidence of kernel acceptance. Prior W105 abstract lemmas are reused, with strengthened conditional peeling and new density bridge.

Compilation logs below distinguish stock and repaired files if a toolchain is available.

## Actual kernel result

Official GitHub release Lean 4.19.0 (commit 6caaee842e94) downloaded successfully, installed in a temporary path, no repository changes. Stock SHA256 4081962b97ce91568ce49c8b5647efa07612b931c461f9166640bdd6e443d387, compiler exit 1, eight error diagnostics:

- line 31: four induction cases use unfolded goal but folded IH.
- line 43: union-bound simplification likewise conceals relationship with IH.
- line 55: arithmetic tactic does not unfold the hit-count premise.
- line 72: List.any simplification yields universal proposition, not the Boolean equality expected by IH.
- line 102: rewriting the divisibility equation backwards rewrites numerator inside division, giving unintended expression.

Separate repaired file uses previously kernel-tested W105 abstract proof bodies and a congruence step for the Nat divisibility equation; all nine theorem statements remain equivalent. Two kernel runs exit 0 and their axiom reports match byte for byte. Allowed foundational axioms are propext, Classical.choice and Quot.sound only, no sorryAx. Concrete Smoke.lean examples instantiate exact density strict escape and conditional peeling with an empty fiber at an already-hit residual state. Both compile exit 0. No H3 arithmetic theorem, no actual CRT mapping theorem; repair does not change that scope.

Replay using Lean 4.19.0:
```sh
lean W106CRTAndH3Extensions_repaired.lean
lean -o W106CRTAndH3Extensions_repaired.olean W106CRTAndH3Extensions_repaired.lean
LEAN_PATH=. lean Smoke.lean
```
Do not publish the temporary compiler archive or generated olean.
