# Reproduce Wave 85

Use a clean checkout at the pinned W84 base, Python 3, g++ and GMP, with the Wave 85 source and review directory kept separately. Required source files were preserved unmodified. Archive digest is in VERDICT.md; check SOURCE_SHA256SUMS.txt from the source directory. The new review SHA256SUMS.txt checks published review files.

Original run from the extracted packet (replace placeholders with paths):
```sh
python3 -B -O SOURCE/external_preflight_w85.py --zip ORIGINAL_ZIP --repo CHECKOUT --run-neg-tests
python3 -B -O SOURCE/run_w85_unified_gate.py --repo CHECKOUT --src-dir SOURCE --out-dir LIVE --out unified_replay.json --timeout 600 --workers 3
python3 -B -O REVIEW/gate/check_semantics.py --live-dir LIVE --out semantics_all.json
```

Recorded actual results: static 15/15, 871/871, 17/17 and standalone live 9/9 tracks in 220343 ms. See preflight.log and unified_replay.json. Original outer combined dispatch was not tested in this review. Track JSONs in live/ preserve values with compact whitespace. Source preflight intentionally emits a duplicate-name warning while testing that a malformed archive is rejected. Independent replay commands in each group's REVIEW.md and in council reports. Fresh independent direct and modular GMP checks were run on all four promoted periods, not simulated; source/mock counts are separate.
