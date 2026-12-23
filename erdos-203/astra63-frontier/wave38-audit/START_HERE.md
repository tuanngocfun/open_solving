# Wave 34–38 independent audit
Read Erdos203_Wave34_38_Independent_Audit.md first. All named period results have finite pure-cover scope; global ledger conditional, Erdős #203 OPEN. No external submission or claim of full resolution. The 31-agent roster is in SWARM_ROSTER.md. Previous Wave29–33 dependency trees are included for exact replay in the same relative paths. Extracted Wave34–37 supplied source is under w38audit; original archive checksums are recorded in ORIGINAL_ARCHIVES_SHA256.txt; historical verifier PASS does not certify the false line-count argument.

From this extracted root, verify the outer digest list before executing reviewed scripts:
```sh
sha256sum -c SHA256SUMS.txt
python3 -B -O w38audit/out/registry/verify_registry.py
python3 -B -O w38audit/out/final_ledger/verify.py
(cd w38audit/out/fibre && python3 -B -O verify_exact.py)
(cd w38audit/out/overlap/council && python3 -B -O replay.py)
python3 -B -O w38audit/out/target_core/check.py
(cd w38audit/out/factorfree && python3 -B -O verify_exact.py && python3 -B -O verify_exact.py --extra)
(cd w38audit/out/factorfree/council && python3 -B -O check_repair.py)
(cd w38audit/out/h_theory && python3 -B -O verify_counterexample.py)
(cd w38audit/out/sparse_improve/council && python3 -B -O check.py)
(cd w38audit/out/final_ledger && python3 -B -O test_mutations.py)
```
The factorfree quick replay uses pinned exact G_L caches: reproduce GMP direct GCD as documented in its PROOF.md for independent completeness. Full producer and independent council replays (GCD producer, 50M schedule, q57 profile LP, 5M moments, q3 and H histograms) are individually documented in out folders. Optional discovery may use scipy/sympy, accepted arithmetic is exact. Some producer paths from earlier supplied archives are historical only; current source-bound verification scripts use the included relative layout. C++17 and GMP needed for compiled producers, optional scipy for LP discovery. All archived manifests checked before packing; do not run mutated/unreviewed source as a proof.

See w38audit/out/strategy/REVIEW.md for ranked next work. The registry is a finite keyed list: never infer interval coverage.
