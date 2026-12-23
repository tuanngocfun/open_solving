#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS.txt >/dev/null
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
echo 'W38_QUICK_REPLAY_PASS'
