# Wave 31–33 independent audit
Read `Erdos203_Wave31_33_Independent_Audit.md` first; see SWARM_ROSTER.md for actual contributors. All global numbers are *conditional*: no proof of Erdős #203, no external submission. Replays are local, safe canonical data only. Historical dependencies from the Wave29–30 audit are included under original relative paths for portability; the earlier report and START_HERE_W29_30.md remain as historical context. Original Wave31–32 inputs under w32audit/src. New artifacts organized by mathematical role in w32audit/out.

From this extracted root, verify the outer manifest before running reviewed scripts.

```sh
sha256sum -c SHA256SUMS.txt
python3 -B -O w32audit/out/ledger/verify_scope.py w32audit/src/ledger/wave32_tiered_ledger.json
python3 -B -O w32audit/out/ledger/council/pinned_consumer.py w32audit
python3 -B -O w32audit/out/global_scope/reconcile.py
python3 -B -O w32audit/out/global_scope/final_with_q57.py
python3 -B -O w32audit/out/core_lp/solve_core.py
python3 -B -O w32audit/out/q23lp/optimize.py
python3 -B -O w32audit/out/q57_frontier/verify_dual.py
python3 -B -O w32audit/out/gate/test_gate_v4.py
python3 -B -O w32audit/out/indexfree/directional_capacity.py --q 11 --M 1 --B 88
python3 -B -O w32audit/out/indexfree/directional_capacity.py --q 13 --M 1 --B 116
```

For heavier producer replays, follow each folder README or PROOF. E.g., full variable schedule + suffix in out/delta, all 21 stages in out/midregen, four-divisor 40-row producer in out/sieve_release, new affine census in out/peeling or out/peel_scale. Explicit rho table path for independent tail:
```sh
python3 -B -O w32audit/out/lambda/independent_tail.py w28audit/deliver/prior_w21/w17audit/deliver/rho_table.json
```
C++17 compiler required for native kernel; optional scipy/NumPy for discovering duals, not exact dual checking. Replays may emit new files or logs, so check hashes before execution. Baseline historical reports and tools are kept for transparency; do not infer validity just from SHA-256, a PASS line, or a numerical optimum.
