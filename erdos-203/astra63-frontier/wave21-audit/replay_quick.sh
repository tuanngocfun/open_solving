#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
sha256sum -c SHA256SUMS.txt >/dev/null
python -O w21audit/work/collision/pencil_q29.py
python -O w21audit/work/occupancy/check_q29_five.py
python -O w21audit/work/weighted_collision/check_weighted.py
python -O w21audit/work/weighted_collision/majorant_floor.py
python -O w21audit/work/synthesis.py
python -O w21audit/work/lp/verify_lp.py
python -O w21audit/work/lp/verify_survivor.py
manifest=w21audit/w20/W20A-09_release_verifier/release_manifest_v20.json
original=w21audit/w20/W20A-09_release_verifier/verify_release_bundle_v20.py
stage=$(mktemp -d)
trap 'rm -rf -- "$stage"' EXIT
python -O w21audit/work/release/prepare_staging.py "$stage"
python -O w21audit/work/release/verify_v20_hardened.py --manifest "$manifest" --verifier "$original" --root "$stage"
python -O w21audit/work/release/test_hardened.py --manifest "$manifest" --verifier "$original" --root "$stage"
echo QUICK_REPLAY_PASS
