# Council: W106 order-gate scope and release decision

**PASS scoped repair; HOLD Issue #3 and PR #2.** The original specialist review manifest independently verifies 12/12. Its stock file is byte-identical to the anchor's actual gate. The candidate W106 toy validator passes its own tests but is not the production gate. The repair is a minimal predicate requiring exact Python int type for the four previously lax metadata keys. Other checks preserved.

I independently invoked actual stock and patched CLI on the complete pinned 5M TSV (not the toy). The seven tests below were repeated under -B and -BO: 14 real executions, identical outputs across flags. See council_gate.py and council_gate_B/BO.json.

| Input | Actual result |
|---|---|
| Completely hand-constructed, correct-shaped density metadata | PASS, explicitly report_computation_independently_verified_by_this_gate=false |
| Exponent literal 6e1 instead of integer 60, stock | PASS (bug reproduced) |
| Same exponent literal, patched | FAIL ORDER_GATE_REPORT |
| Duplicate JSON key | FAIL ORDER_GATE_REPORT |
| JSON NaN | FAIL ORDER_GATE_REPORT |
| Nested array replacing stats object | FAIL ORDER_GATE_INPUT |
| Mathematically equal noncanonical bound fraction (numerator and denominator doubled) | FAIL ORDER_GATE_REPORT |

The specialist's 900 independent oracle / 24 prior CLI regression evidence also matches byte-for-byte under both flags. The gate intentionally checks report syntax and consistency, not the underlying proof. The first test makes this limit reproducible with no producer execution. The gate's reference census is scoped by explicit finite prime limit; cannot turn it into unrestricted completeness. Historical archive hashes and Batch 1B provenance remain unresolved; no grounds to close #3. Do not label this as fixing production until the reviewed patch is actually integrated into the intended gate and rerun from the final checkout.

Run from review: python3 -B council_gate.py and python3 -BO council_gate.py. Paths in the script are anchored to the source checkout for this audit; to use elsewhere set S to its wave105/source directory.
