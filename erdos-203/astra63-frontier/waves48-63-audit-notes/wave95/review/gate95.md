# W95 real certificate and gate red team

**Scoped PASS for genuine stored eight; HOLD for general gate and Batch 1B.** Tested unmodified W95 source, copies of pinned W92 public fixtures. No source edits, no new exclusion. Reproduce with `python -BO gate95.py W95_SOURCE W92_REVIEW`. The probe intentionally expects the observed vulnerable behavior on certain inputs; successful reproduction does not mean a release gate passed.

## Actual tests

| Input | w95_real_cert_verifier.verify_bundle | w95_gate_peer_validator.validate_real_dir |
|---|---|---|
| Genuine W92 tuple | PASS, 8/6 | PASS, 8/6 |
| Coherent truncated GCD, rehashed fold/batch and direction | **PASS** (false) | **PASS** (false) |
| Wrong, count-consistent canonical join and batch metadata | **PASS** (false) | **PASS** (false) |
| direction census SHA changed to 64 zeros | **PASS** (unauthenticated) | **PASS** (unauthenticated) |
| Duplicate GCD row, rehashed | FAIL | FAIL |
| Missing batch.tsv | FAIL | FAIL |
| join replaced with header-only PASS | FAIL | FAIL |

These are actual direct function calls against complete disposable four-file directories, not mocked subprocesses. The first three accepted attacks execute arithmetic; they do not attack or replace the Python code.

### P0: exact GCD still not proven

In the row L=10,920,000, replace GCD by 7, known with [[7,6,1]], residual 1, bins empty, q=3,k=1, normal=[1,2], selected=[7], global known mass 1/6 and directional mass/tail/bound=0, margin=1. Set direction census hash to zeros. Keep all eight IDs and original join. Recompute fold and batch contents and direction gcd_sha256. W95 reports actual_replay_run=true, eight certificates and six bins, no errors, in both direct verifier and gate. The actual fold records many prime factors and valuation 2 for 7; even without trusting the original file, pow(2,L,49)=pow(3,L,49)=1, hence 49 divides the actual GCD, disproving claimed GCD 7. The falsified bundle reports fold digest fa05a6e8c62855d4e435ed07a8c590e99e8de4b855235083a160b7c5bf532dad, in place of authentic 631291e7bee16b1e83bbb9297ab4260a3e113746772d7c0976737b32c0ed96f9.

Root cause: verify_bundle only cross-checks a provided GCD against another provided GCD and self-issued hash. Exact stripped factor arithmetic and bin support prove completeness relative to this **assumed** GCD, not the period GCD itself. Neither full nor folded GCD is recomputed. The stock truncated_gcd mutation deletes a complete ledger row while leaving its direction row, i.e. checks a mismatched count, not a coherent numeric truncation. Even 11/11 mutations killed do not establish native GCD replay.

### P0: unauthenticated cohort

Replace the first outside ID (10002960) with 1 simultaneously in outside_claims, remaining and canonical, retain counts and disjointness. Add duplicate entry to batch1A, set batch1B=[1], batch1C and tail empty, scope to forged, largest_prime=1. Both verifiers still pass. verify_join_json checks counts and unions but not authentic canonical IDs or the full partition of pending claims. Batch1A is converted to a set (duplicate not rejected); other batches and metadata are unchecked. The gate checks live rows belong to the supplied cohort rather than an independently authenticated cohort. This is not a new 557 census; canonical 557 remain as before. The direction census digest is entirely ignored; zero hash alone passes.

### Manifest metadata helper (not independently exposed as a production CLI)

validate_record_manifest also returns true, no errors for:
* live PASS actual_replay_run=true and case_count=1 claimed by caller, no arithmetic proof;
* live FAIL actual_replay_run=false;
* live period=1 supplied with cohort_ids=None and self-declared PASS/actual_replay_run=true.

The live gate constructs its own records after calling the arithmetic verifier, so this helper is not by itself a live CLI bypass. But its claimed semantic validation scope is overstated; it cannot authenticate externally supplied records. Correctly refuses strict boolean/unique-ID/outside-cohort controls when context is supplied.

## Required remediation

Reuse W94 bounded native independent replay (fresh full and folded GMP GCD, regenerated 22M census, direction, independently authenticated join), integrate these as prerequisites to multiplying factors. Require trusted canonical typed ID list/partition, exact Batch 1A list uniqueness and pending split including rank order as appropriate; bind the actual census file against an independently anchored expected digest, not a field in untrusted direction. Distinguish verified portable and bounded arithmetic from complete historical provenance or theorem obligations. Add coordinated forged-GCD and count-preserving rehashed-cohort attacks to the production regression tests. Never advance Batch 1B on a live proof return code alone.

No replacement period is certified and no historical subtraction. Preserve 160/557, 397 unresolved, Issue #3/#4 OPEN, PR #2 DRAFT/HOLD.

## Full stock master confirmation

Combined both coherent truncated GCD (G=7, rehashed tables and all arithmetic fields, census digest zero) and wrong count-consistent join into one four-file copy. Invoked the actual unmodified `test_w95_real_cert_regression.py --verify-live-bundle` CLI under `python -BO -W error::SyntaxWarning`. Observed exit **0**, all_passed=true, actual_replay_run=true, case_count=4, all four checks true: live_residual_order_peer, live_gate_peer_validator, live_11_mutations_killed and live_corrupt_join_rejected. No stderr. The master therefore positively releases a coherently wrong GCD and false cohort *even while all its own 11 mutations reject*. This is a production entrypoint countermodel, not merely a permissive helper or mock. Exact receipt is the last line of gate95.log.
