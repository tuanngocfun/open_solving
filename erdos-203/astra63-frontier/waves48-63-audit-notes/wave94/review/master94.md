# Wave 94 master regression: conditional replay and gate counterexamples

**Verdict: HOLD for release and Batch 1B.** The original source archive was not modified. Native `gmpy2` was installed into an isolated dependency directory. The W92 reference fixtures came from the pinned review checkout. All malicious modifications below were made to disposable copies only.

## Independent executions

| Command / setup | Observed result |
|---|---|
| `python -B -W error::SyntaxWarning test_w94_real_cert_regression.py --selftest`, no default fixture directory | exit 1, child 9/10, inventory and five mixed-CLI probes pass |
| Same, with pinned W92 direction/fold/batch/join staged in the hardcoded default fixture directory | exit 0, child 10/10 |
| `python -BO -W error::SyntaxWarning test_w94_real_cert_regression.py --selftest` | exit 1, explicit `E_PYTHON_OPTIMIZATION_O_FORBIDDEN` |

Clean fallback failure is deterministic: `w94_real_cert_verifier.py:run_selftest` stores `directional_known=bound=1/3`, margin `2/3`, but for `L=12`, selected prime 5 and stripe normal (1,1) modulo 2, neither 7 nor 13 is parallel. The two retained terms are `1/6+1/12=1/4`, margin `3/4`, so the expected `E_DIRECTIONAL_KNOWN_MISMATCH` occurs before the missing-factor control. Correct those fixture literals and require explicit fixture modes. The staged PASS is valid as a **different setup**, not clean package portability.

## Confirmed adversarial cases

Each probe is reproducible with `master94_probe.py SOURCE_DIR W92_FIXTURE_DIR`; it reads original files, then mutates disposable copies and prints JSON receipts. The script does not stage default fixtures itself. When fixtures are explicitly staged, all four countermodels below return exit 0; staging is not required for the first, second, or fourth.

1. **P0: Real join ignored.** Keep direction, fold and batch bytes unchanged, replace only `join.json` with the line `not JSON; no joins verified`. The original unmodified master `--verify-live-bundle` accepts it with exit 0/PASS and both checks true, 768 incidences, 6 bins, bound 209171/234600. It checks the join path exists, but neither child invocation reads the join. Although its docstring names `w94_gate_peer_validator.py`, the live path never invokes that validator. Thus this PASS does not certify join semantics, census/cohort identities, or gate peer checks.
2. **P0: Status-only live child acceptance (integrity boundary).** In an otherwise separate package copy, substitute real-cert child with a process printing `{"status":"PASS","all_passed":false,"errors":["arithmetic skipped"],"periods_verified":0}`; provide four regular files containing `NOT A CERTIFICATE`. The master reports both checks true and exit 0. No child inventory or script pin check in live mode; only the status property matters. This is a mock of compromised source/interprocess evidence, not a false certificate accepted by the genuine arithmetic checker. Use code pins and strict per-mode result schemas; require all fields, exact count, no errors, actual arithmetic and gate replay.
3. **P1: Status-only child self-test.** With all genuine Batch 1A fixtures staged, replace just the Exp3 child with a syntactically valid regular file printing `{"status":"PASS","all_passed":false,"checks":{"x":false},"actual_replay_run":false,"case_count":0}`. Master inventory/AST remains green, all 10 child booleans true, whole self-test exit 0. Without fixture staging this child's status is still green but the overall pre-existing L12 failure remains. Child result structural semantics are unvalidated; absent errors default to empty. This test does not claim Exp3 itself accepts this artifact.
4. **P1: Gate peer no-fixture false test completion.** `w94_gate_peer_validator.py --selftest --real-dir /nonexistent` returns exit 0 and `SELFTEST_NO_REAL_DIR_NEGATIVE_ONLY`; code returns before even running negative probes. Distinguish SKIP from PASS and require fixtures explicitly when doing full gate tests.
5. **P2: Strict JSON finite overflow.** `parse_strict_json('{"n":1e99999}')` accepts positive infinity. The implemented constant hook rejects bare NaN/Infinity and duplicate keys as advertised for those tests, but exponent overflow converts an otherwise legal JSON numeral to a nonfinite runtime value. Use an explicit integer-only `parse_float` rejection (or exact finite parsed representation with downstream type constraints) in all strict evidence paths.

## Release conditions

Keep actual eight-period arithmetic results separate from verifier completeness. Do not infer mathematical promotion from the staged regression. Require explicit fixture arguments, hash and actual semantic join checks, native fresh GCD and residual-bin derivation; fail closed if any child is skipped, mocked, missing a schema field, or reports contradictory results. The AST audit is narrow syntax lint, not a sandbox or proof of computation. Preserve issue #3 historical provenance and issue #4 original theorem gaps independently. No new certified IDs are asserted here.
