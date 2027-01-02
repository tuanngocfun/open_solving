# Wave 105 Track 10 — independent red-team contract audit

**PASS: synthetic mathematical contract checks. HOLD: production proof-carrying release, PR #2 and Issues #3/#4.**

Independent executions of `python3 -B w105_redteam_gate_v5.py` and `python3 -BO w105_redteam_gate_v5.py` both exited 0. The reports are byte-for-byte JSON-equivalent to the corresponding root replay outputs. Both verify 10/10 declared mutations killed, 10 unique error codes, 3/3 supplementary H3 index toy cases, baseline clean, exact flags propagated to a real child interpreter, and AST tuple (0,0,0,0). The reported guardrail correctly says **Unit/contract mutation checks only**.

## What the tests actually exercise

The mutation loop operates on `copy.deepcopy(make_clean_state())`; each mutator edits a fabricated dictionary and calls only its paired internal predicate. No production component is imported in this module. The single subprocess call probes interpreter flags, not any verifier or Lean. The Python warning case actually compiles a generated source string; the AST scan is restricted to this script. Thus the advertised ten live mutations are executed, but they are not end-to-end tests of ten production changes.

| Mutation | Actual exercised scope | Independent production evidence / unresolved gap |
|---|---|---|
| 77 | Boolean/type metadata about center count | Receipts team passed 12/12 actual fixtures and 144/144 independent arithmetic comparisons. Proof hashes/completeness declarations do not authenticate actual evidence. |
| 78 | Hard-coded 5+1 versus 5+2, B=7 | Actual finite-list rule now passes. Do not confuse a relaxed upper envelope with union coverability. |
| 79 | Comparison with supplied 1 and 2 constants | Actual fixture gate distinguishes nonempty and all-center, scope labels must stay bound to the center domain. |
| 80 | Separate toy H3 selector parser | Actual H3 specialist ran 26/26 invalid selections and full 48-row replay. Good closure of selector defect, not mathematical completion. |
| 81 | Hard-coded B75=2000 and Kmax=74 | Cutoff team independently scanned 5005 center assignments, reproduced all eight bound pairs. Stock receipt only checks witnesses; no proof of complete external K ceiling. |
| 82 | Simple prime-power predicate | Independent fixed-row theorem confirmed 25,347 cases and actual 165 size-three reciprocal sequences; transfer remains open; broad c+d<=10 claim across slopes fails (m=7/8) but all-slope balanced 5+5 exclusion independently holds. |
| 83 | Rational comparison to one using supplied numerators | Stock joint-order wrapper permits mismatched reference to return PASS; density accepts nonminimal order values and returns success even on a reproduction mismatch. Their specific genuine numerical results are independently corroborated. |
| 84 | Repair flags in a dictionary | **Actual Lean 4.19.0 original fails** one proof at line 979. A separate minimal proof-term repair compiled; 63 declarations, standard axioms only. This directly demonstrates failure of the synthetic check to witness production kernel validity. |
| 85 | Generated invalid-escape Python source, real compile | Root independently compiled ten package Python sources with warning-as-error: clean. The test proves this local warning detection. |
| 86 | Hard-coded governance values and a tamper flag | No Git query in mutation suite. Root independently checked all nine checkpoint ancestry edges; history 748 remains UNKNOWN_UNSUBTRACTED. |

## Gate improvement / next-wave acceptance

Retain current checks as cheap unit smoke tests, change wording in WAVE105_EXECUTION_PLAYBOOK.md / summary to distinguish these from entrypoint tests. Pair each with actual component acceptance tests: authenticated evidence and exhaustive numerical replay for receipt, actual CLI selector negatives, exact independently checked K/prime/support inputs, strict reference agreement, mathematical scope binding, and Lean kernel compilation. No generic negative response or exit code alone establishes correctness. Keep source-level tests' original bytes and separately record product-check results; do not delete failed evidence.

The original test suite's own guardrail is accurate. No evidence supports general proof of Erdős #203 or closure/merge; the existing finite registers are unchanged.
