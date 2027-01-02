# Independent Wave71 gate audit

Actual execution of the supplied `run_w71_unified_gate.py` from source root under `python3 -B -O`, with `--pkg-dir . --zip-path <original supplied ZIP> --release`, exited zero:

- Python AST 6/6, no bytecode; selected-token scan 13/13.
- Manifest 13/13, exact disk-vs-ZIP file set and bytes 14/14.
- Supplied seven archive negative controls 7/7 rejected.
- Mandatory archive release check PASS (duplicate-member warning occurred in the intended negative fixture only).

The name *unified gate* must not be read as all-track mathematical replay. W70's combined gate called four mathematical tracks; W71 calls solely the archive integrity checker after static scans. It has no mathematical dependency arguments, does not call the corrected D1/full GMP or primality/geometry modules, S18 producer, 50M census, or validate the delta ledger's mathematical entries. The synthesis explicitly describes an archive gate, so its scoped claim is supported, but a green gate cannot substantiate mathematical release claims without the independently executed mathematical tracks. Archive checks can be skipped intentionally outside `--release`, with a PASS marker; the release flag correctly requires the ZIP path. The token scan skips its own filename to avoid reporting its literal constants and checks only selected text suffixes/tokens; AST checks are not proof of transitive input identity or sound arithmetic.

**Disposition: scoped archive integrity PASS, overall PR HOLD; issues #3 and #4 remain open pending full mathematical scope, support and provenance.** Keep the exact supplied files and report each genuine check's actual scope. If a future claim requires an all-track release command, restore explicit pinned mathematical-track invocations or separately document all recorded executions in a mandatory summary.
