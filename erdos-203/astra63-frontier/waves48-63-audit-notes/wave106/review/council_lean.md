# Independent council verdict — Lean

**RELEASE repaired abstract lemmas only; HOLD original file and arithmetic/formalization claim.**

Fresh independent invocation of official Lean 4.19.0: original source exits 1 with eight error diagnostics; repaired source exits 0. See council_lean_stock.log and council_lean_repaired.log (both actual kernel invocations).

Independently parsed theorem declarations before proof bodies, stripped comments and normalized whitespace: **9/9 declaration statements identical**, no stronger assumptions or weaker conclusions inserted. The patch improves induction and divisibility proof bodies, adds axiom print commands, and leaves definitions unchanged. All nine axioms lists use only propext, Classical.choice, Quot.sound. There is no sorryAx.

Independent concrete smoke code in council_lean_smoke.lean compiled against a newly generated .olean from the repaired source (Lean exit 0). Tested a strict-density escape on a list with duplicates and peeling with an empty already-hit fiber, ensuring the actual declarations admit the intended abstract scope.

The header promises H3BalancedObstruction, but the source has no such declaration. There is also no finite-field model or CRT digit-lift theorem. A list count lemma and an abstract conditional bound do not establish those arithmetic hypotheses. Do not cite the Lean file as proof of global Erdős #203 or the named numeric pivot results. Issue #4 remains open; Lean correction is not grounds for merge.
