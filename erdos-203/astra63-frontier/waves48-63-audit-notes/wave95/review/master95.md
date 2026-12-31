# W95 independent master-harness audit

**Scoped PASS for genuine package self-test and pinned live input; HOLD general authenticated proof gate.** W94's portability failure is genuinely repaired; W95's stronger structured headers are real improvements but remain insufficient evidence of executed arithmetic. No original source or Git branch was modified.

## Native execution

Using the 15-file extracted W95 source, native gmpy2 dependency and pinned W92 four-file bundle:

```sh
python -B -W error::SyntaxWarning test_w95_real_cert_regression.py --selftest
python -BO -W error::SyntaxWarning test_w95_real_cert_regression.py --selftest
python -B -W error::SyntaxWarning test_w95_real_cert_regression.py --verify-live-bundle PATH_TO_W92_REVIEW
```

- Both clean source-only self-tests exit 0, byte-identical JSON (SHA-256 b8e61c23148733189d8f2647fd57777416b57d2ddf68b57a571b5c2cb688818e); all 11 child self-tests and all 5 reported aggregate check flags pass. No fixture staging needed. Missing-gmpy2 import-resilience flag passes in the actual harness.
- Genuine live entrypoint exits 0, all four reported checks pass (residual peer, gate, 11-mutation child, corrupt join negative).
- Master -BO passes but launches every child with -B without -O. Thus this is not evidence that all 11 child self-tests actually run under optimized Python. Tests under -BO must explicitly forward optimization or invoke each child separately under both modes.
- The self-test receipt is copied as `master95_selftest.json`, and the live receipt as `master95_live.json`.

## Independent adversarial probes

Run `python -BO master95.py W95_SOURCE W92_REVIEW` from this review directory. The probe log is `master95.log`. Script copies the source only into disposable scratch copies for the controlled source-compromise mocks; no W95 original is modified.

### Child JSON validator: actual function against crafted subprocess receipts

The master `validate_child_json_output` uses ordinary json.loads and checks only exit code, status, strict all_passed true, strict actual_replay_run true and positive integer case_count. Explicit FAIL, case_count 0 and boolean case_count all reject, as intended. Six adverse receipts return true/OK:

1. Duplicate status keys, first FAIL then PASS.
2. Unused field 1e99999, parsed as positive infinity.
3. Unused NaN.
4. Contradictory errors=["ARITHMETIC_SKIPPED"], checks.arithmetic=false, periods_verified=0.
5. Invalid schema_version and mode.
6. Nonempty stderr "fatal arithmetic error" with valid header.

This contradicts the claim of strict per-child schemas and strict float-overflow rejection on the master boundary. Several genuine child verifiers independently use strict JSON; those individual parser improvements should not be conflated with this master result parser. The master self-test reports no explicit overflow or component-wise symlink test flags despite its docstring. It checks symlinks at direct package files, not package ancestor components.

### Controlled source-integrity mocks (not an unmodified arithmetic failure)

Three verified cases exit 0/PASS:

- Keep exact 15-file filenames and replace all 11 children with tiny synthetic scripts that emit self-issued positive-count PASS, plus errors=["NOT_RUN"] and checks.arithmetic=false; stub the missing-gmpy import self-test accordingly. Inventory, AST and all 11 children still reported PASS.
- Add a dynamically looked-up float call via getattr(builtins,'fl'+'oat') to a mock child. AST 0/0/0 gate still reports PASS because it detects only literal floats or direct Name("float") calls; this is a syntactic lint rather than a guarantee of exact arithmetic.
- In a copied package, provide three live child stubs; gate stub reads only join remaining count and returns exit1 for the deliberately corrupted copy. Feed three files containing "not a certificate" plus tiny fabricated join. Master reports all four live checks PASS, without actual certificate arithmetic.

All these are deliberately compromised-subprocess/source mocks, not a counterexample accepted by genuine unmodified W95 arithmetic. Nonetheless they falsify authentication by status headers and show why reviewed source pins and observed expected outputs matter. The incoming W95 ZIP digest and exact file hashes should be authenticated independently before execution. A trust boundary cannot be established by unsigned self-issued receipt fields.

### Unmodified malformed-input failures

Missing expected Python source, missing join.json, or non-JSON join all give nonzero exit1 but traceback and no structured JSON. Inventory detection doesn't short-circuit before AST open; master live corrupt-join test unconditionally copies/parses input after actual children fail. This is fail-closed (not false PASS), but breaks the machine-readable contract. Catch/report as explicit failure and do not count arbitrary crashes as a successful negative test. The corrupt-join check simply uses nonzero exit; require expected diagnostic/schema/error type.

## Recommendation

Pin original code and trusted inputs, run actual children and verify each unique mode-specific exact output contract (not just generic PASS); reject duplicate keys, overflow/nonfinite and wrong types, require exact expected counts, empty errors and true mandatory checks, distinguish skipped/fail from verified. Add negative controls for status contradictions, correct forwarding of optimized mode, malformed JSON/files, and authentication-level source modifications. Higher-level production claims still require native exact GCD and factor proof binding, authentic provenance, original H3, and genuine cohort membership. No new period certified; do not clear Batch 1B or merge merely on these scoped PASS results.
