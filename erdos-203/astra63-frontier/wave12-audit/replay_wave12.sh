#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT_DIR"

echo "=== [1/3] Verifying SHA256SUMS ==="
sha256sum -c SHA256SUMS

echo ""
echo "=== [2/3] Running Hardened v3 Adversarial Mutation Suite (python3 -O) ==="
python3 -O src/test_mutations_v3.py

if [[ "${1:-}" == "--check-only" ]]; then
  echo ""
  echo "=== CHECK-ONLY MODE PASSED (SHA256SUMS + 10/10 mutations) ==="
  exit 0
fi

echo ""
echo "=== [3/3] Running Exact Slice-Weighted (R_1=1) Binding-Phase idx=552 Replay ==="
echo "Note: This reproduces the binding phase idx=552 with O(N^2) BF parity; it does NOT replace --all-576."
python3 src/wave12_certifier.py --verify-bindings

echo ""
echo "=== WAVE-12 BINDING REPLAY & GATE V3 AUDIT: PASS ==="
