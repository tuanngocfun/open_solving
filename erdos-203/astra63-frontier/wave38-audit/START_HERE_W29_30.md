# Wave 29–30 independent audit and extensions

Read `Erdos203_Wave29_30_Independent_Audit.md` first. Pure finite periodic covering model, not a solution of Erdős #203. Global candidate is conditional/HOLD. Original inputs copied under `w29audit/in`, `Wave29`, `Wave30` and relevant prior dependencies; archive-level SHA-256 is not a mathematical proof. Audit files grouped under `w29audit/out`. Use Python 3.11+; selected replays require `sympy`/`numpy`/`scipy` and C++17 compiler. Original archived source includes producer-specific working paths; audit copies are rebased to this layout. Run all commands from this extracted bundle root. Never run an unreviewed or mutated producer; treat data as untrusted. New gate assumes an independently trusted hash policy and immutable extraction.

Quick exact checks (no global certificate):

```sh
sha256sum -c SHA256SUMS.txt
python3 -B -O w29audit/out/ledger/verify_wave29_30_source_binding.py --current w29audit --prior w28audit
python3 -B -O w29audit/out/joint/joint_fallback_restore.py .
python3 -B -O w29audit/out/mixed_pricing/council_reconcile.py
python3 -B -O w29audit/out/sieve/verify_sieve_results.py
python3 -B -O w29audit/out/moments/verify_coefficients.py w29audit/Wave30/track2_prefix/w30_s6_unified_results.json
python3 -B -O w29audit/out/profile/verify_correct_profile.py
python3 -B -O w29audit/out/gate/test_gate.py
python3 -B -O w29audit/out/schedule/verify_schedule.py
python3 -B -O w29audit/out/unbounded/verify_thin_layers.py
python3 -B -O w29audit/out/paircap/verify_geometry_cap.py
python3 -B -O w29audit/out/peeling/verify_affine_peeling.py
```

Optional heavier producer/independent replays (several minutes; review source before execution; generates local outputs):

```sh
python3 -B -O w29audit/out/suffix/replay_raw_suffix.py
python3 -B -O w29audit/out/suffix/replay_s7_local.py
python3 -B -O w29audit/out/cross_replay/replay.py
python3 -B -O w29audit/out/mid101/verify_mid101.py
python3 -B -O w29audit/out/joint57/verify_q57.py
python3 -B -O w29audit/out/peeling/pilot_finite_pool.py --pmax 1000000
python3 -B -O w29audit/out/analytic_sieve/council_batch_check.py
# Rebuild kernel and repeat full mixed-category 16-stage replay:
g++ -O3 -std=c++17 w29audit/out/mixed_pricing/kernel.cpp -o w29audit/out/mixed_pricing/kernel
python3 -B -O w29audit/out/mixed_pricing/replay.py > mixed_pricing_fresh.log
# C++ differential test separately:
python3 -B -O w29audit/out/cpp_audit/check_kernel.py
```

For shell regeneration see `w29audit/out/sieve/SIEVE_AUDIT.md`; for analytic batch `w29audit/out/analytic_sieve/BATCH10.md`. The joint57 degree4 test may require scipy. `head1123/fresh_head.log` is a full 5-stage producer replay; the source and prior expected logs are under `w28audit/deliver/expanded_review`. `mid101/producer.log` is incomplete (only source and census parity checked), not full q101 replay. Diagnostic logs may contain elapsed times, not certificate integers. This bundle preserves the scope and limitations of separate runs and does not provide a proof of the inherited DFT/anchor laws or a single independently established global theorem.
