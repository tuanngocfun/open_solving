# W106 provenance and execution gate — source integrity PASS, release gate HOLD

## Verified facts
- Incoming archive 93,607 bytes, SHA-256 8dc15c7f7ed26a5d503f50d940f99e2c65981f21c798e66b282a752dafdf2670; 26 unique ZIP members, all extracted bytes match.
- JSON and text manifests agree with all 24 non-manifest files; all 11 Python files have zero AST Assert and bare ExceptHandler nodes.
- Fresh git checkout exactly 917b5fc3f89fa7e310a70389b9968a7c980f1ccf; prior W105 follow-up manifest 193/193 SHA256 passes (see parent_manifest.log). Remote HEAD still b4437020f3761252f5f7538008176fa3496f2009 at audit time. No claims about unattached original W105 ZIP hash beyond earlier attestation.
- The package is an intact candidate, not independently authenticated proof by its own manifest.

## Actionable issues
1. **P1 incorrect dual-mode label.** In run_w106_cleanroom_check.py main(), subprocess launches every child using [sys.executable, "-B", script] regardless of the outer flags. Our temporary copy of the actual master with seven diagnostic children emits child_opt=0 for both -B and -BO, yet returns ALL_PASS. Use "-BO" when sys.flags.optimize==1, and "-BOO" for 2; alternatively execute explicitly in both modes and compare all named outputs.
2. **P1 missing manifest fails open.** check_manifest() returns SKIPPED_PRE_MANIFEST; master nevertheless emits ALL_PASS. Our temporary master and seven diagnostic children with no manifests passes. Direct check_manifest() on a directory containing an empty JSON manifest reports PASS/0, and adding nonsense MANIFEST_SHA256.txt does not change this. Require exactly the pinned 24-file set, both manifest formats agreeing, external SHA pin or independently trusted manifest, no extras/symlinks/duplicates, missing manifest is fatal. A development bypass must not certify.
3. **P1 incomplete replay coverage.** Seven children only. Stock master skips h3_fast.cpp, h3_slope_probe.cpp, h3_verify_ext.cpp, h3_large_c.py, h3_mixed.py, h3_mixed_large.py, and W106CRTAndH3Extensions.lean. Seven arbitrary JSON child outputs with exit 0 are accepted; no semantic expected schema/status check. Playbook section 2 omits h3_fast.cpp, which actually supplies the lower part of the claimed combined exhaustive interval. Explicitly label smoke scope; execute all required scripts, independently validate exact results and compile Lean. No stock master pass establishes closure by itself.
4. **Unsupported W106-C4 claim.** The literal coupled M=60 + odd-prime anchors reaches 4000 (0.998440) appears only in CLAIMS.json; grep for 0.998440 found no match in the prior repository. No runner/receipt/anchor schedule at that endpoint supplied. HOLD this subclaim pending an exact certificate. It is distinct from W106 named pivots and prior stronger mod-36 cap35,000.
5. **Governance unchanged.** Original historical archives remain UNKNOWN_UNSUBTRACTED and Batch 1B NOT_EXECUTED. PR #2 HOLD, Issues #3/#4 OPEN; no new verified canonical IDs solely by this package.

## Reproduction
python3 -B audit.py > audit_B.json
python3 -BO audit.py > audit_BO.json
cmp audit_B.json audit_BO.json

Scripts use /tmp/w106/input and /tmp/w106/repo as the read-only audit source; mock files exist only in TemporaryDirectory. No repository edits. The mock exercises exact stock gate mechanics, not actual arithmetic.
