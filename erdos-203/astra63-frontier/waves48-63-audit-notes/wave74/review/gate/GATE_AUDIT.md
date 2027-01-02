# Wave 74 archive and unified gate audit

Input SHA-256: `a50edfa2068efe4c0a84245edc116e9b5503288a235512b19d3df42e275a4eb8`. Reviewed upstream checkout: `be0d85bf9246c50c3a071b29ce710a47349868df`.

## Verified directly

- Independently checked all 10 ZIP-member names unique, CRC clean, ZIP/extracted files identical byte for byte, all actual entries ordinary permission-mode records (no explicit special file modes), and all 9 manifest rows unique with matching hashes.
- Executed submitted archive verifier in optimized Python with expected digest, extracted package, and `--run-neg-tests`: 13/13 exact-code negative controls PASS. The duplicate-name warning is from its intentional negative control, not the original archive. See `archive.log`.
- Executed actual AST/hygiene checker: 6/6 Python scripts PASS. Actual ledger metadata guardrail and empty-ledger rejection PASS.
- Tested unified mode reporting with expensive mathematical track invocations mocked only; authentic archive binding and genuine empty-ledger replay still executed. DEV without ZIP and DEV with ZIP correctly report unbound, release without arguments correctly fails; release with ZIP reports 8/8 in this **mocked mode test**, not a mathematical replay. See `preflight_modes.log`.

## Remaining verification limitations

1. The unified gate runs its archive-checker script from the package before proving that its bytes agree with the authenticated archive. A trustworthy independent preflight should compare all expected bytes before invoking any package scripts, including those that do the binding. The caller also supplies the expected archive digest, so the gate is not an external attestation.
2. Authentic original data is sound as archived, but generic archive validation is weaker than Wave 73: duplicate manifest records are not rejected (dictionary assignment collapses them), a bare carriage return is not detected, explicit empty directory records are not represented in tree comparison, and nonregular archive file-mode metadata beyond symlink mode is not rejected. Confirmed using inert text-only fixtures; no actual original members exhibit these issues. Package-directory symlink metadata and empty-directory tree equality are likewise not checked.
3. AST and hygiene rules apply to package files, not transitive repository code. The gate does not verify the actual repository HEAD or a clean checkout. Ledger SHA values are compared to constants as metadata, not observed Git state. Track 01 pins the Wave65 generator and Wave66 cache but separately invokes unpinned Wave73 scope, factor replay, and regression helper scripts. Track 04 invokes an unpinned upstream pin script, so its output is useful within the authentic pinned repo checked externally but is not complete transitive binding.
4. Track 01 replays W73 structural/source-factor and regression checks and a local geometric/K0 partition plus one exact cover. It does not independently execute the new W74 144/768/39 symbolic identity, 39/39 branch-union and characteristic-prime proofs advertised in the synthesis.
5. Track 02 runs a live C++ program and requires 54 distinct parsed keys, but only 25 result tuples are explicitly matched against the expected dictionary. Duplicate keys are overwritten. The remaining 29 are not independently matched by that wrapper, and the full exact key set is not established. The escape geometry toy tests establish counterexamples to full-plane rules on a restricted square, not a proof of the claimed sharp strengthened exclusion.
6. Track 03 runs pinned 192-order certificate and exact Fraction arithmetic about selected cases. This does not itself connect every mathematical premise of the stronger claimed cutoff-free proof to the original geometric theorem. Track 04 executes four toy-model arithmetic checks (the CRT example only checks the sum) plus explicitly PIN_ONLY upstream checks; it does not close the five general bridge obligations or produce a global proof.
7. The new gate's success labels should be interpreted only as passing these scoped checks. No issue closure follows from archive integrity, syntax, local toy examples, or matching reported integers.

## Recommendation

Preserve the original ZIP contents unchanged as historical evidence and separate independent corrections. Use an external trusted archive and repository revision binding prior to execution. Bind transitive helpers and data and tighten archive schema before considering a proof-level gate. Maintain HOLD on draft PR #2 and keep Issues #3/#4 OPEN.

## Full original entrypoint rerun

After independent archive/checkout verification, root executed the actual release CLI (no mocks), with the original ZIP digest and the pinned repository content. Exit 0, all eight steps passed; see original_gate.log. This does not override the mathematical/scope defects above. Reproduce with `python3 -B -O source/05_byte_bound_gate_and_synthesis/run_w74_unified_gate.py --pkg-dir source --repo-dir REPO --zip-path ORIGINAL_ZIP --expected-zip-sha256 a50edfa2068efe4c0a84245edc116e9b5503288a235512b19d3df42e275a4eb8 --release` from the Wave74 directory.
