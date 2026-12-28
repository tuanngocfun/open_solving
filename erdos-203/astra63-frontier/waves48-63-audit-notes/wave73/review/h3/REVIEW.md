# W73 H3 independent validation (Issue #4)

**Decision: scoped PASS; Issue #4 and draft PR #2 remain OPEN/HOLD.**

Live replays against repository head 327c643a show 48/48 rows, 366/366 actual labelled factor-input integers reproduced from pinned W65 arithmetic, 523/523 candidate (row,q) incidences, 269 root-bearing and 254 zero-admissible-root incidences; 511 admissible roots agree with W66 historical cache. Independent W73 polynomial root count using gcd(f,m^q-m) gave zero identically-zero cases, 449 excluded-slope roots over 318 incidences. These are exhaustive *for the pinned resultant/content support generator*, not a proof of original necessary-support lemmas. R4 witness residuals are intentionally composite/unfactored in 39 rows; subsequent branch-union support is factored. This is not a claim that every R4 integer is fully factored.

170 distinct moduli; the 18 moduli >=2^64 equal exactly the 18 previously certified root-bearing moduli. All 152 smaller moduli pass original deterministic seven-base MR64. Fresh strict W70 replay verified 17/17 Pocklington targets (97 nodes) and 23 ECPP links, including 9/9 strict-ECPP controls. All new zero-root-only moduli are below 2^64.

## Reproduced gate defects and addendum

Original support checker accepted deleting row 1's `fp_LC` factor input (PASS with 365 inputs), and accepts multiplying its original integer 168 by two while incrementing the exponent of two in the factor witness. This demonstrates self-consistent factor metadata is not equivalent to the claimed arithmetic provenance. Original root checker also returned exit 0 and PASS for an empty ledger. The authentic unmutated artefacts do pass.

- `verify_all48_scope.py` requires exact 48 indices, canonical integer keys, unique JSON keys, mandatory factor labels and exact aggregate scope.
- `replay_factor_inputs.py` validates the pinned W65 source hash, re-executes its exact polynomial/resultant construction, consuming each expected factor witness in order and independently computing the R4 small-prime split. It checks originating integers, product, valuations, and support. This is source-arithmetic reproduction, not an independent derivation of the underlying mathematics.
- `test_scope_regressions.py`: 8/8 new malformed fixture checks rejected, including altered integer substitution accepted by old support gate. Tests use disposable generated mutations rather than altering original evidence.
- Existing W73 root verification and fresh W70 primality replay remain necessary companion checks; scope wrapper alone is only structural.

## Remaining proof work

Do not close #4. Full finite support provenance is resolved, but the necessary-support reduction (including denominator/rank exceptions, zero/nonzero branches, all-field scope) remains separate, as do local cover algebra and admissible global lifts. Existing historical cache classification is not itself a new exhaustive cover proof. Keep mathematical claims scoped, preserve original bytes separately, and add the verified derived replays rather than rewriting history.
