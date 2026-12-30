# Actual execution and reproducibility

Pinned prior checkout a188d1a86fc3c91c9c942f6216826544ec6f6efc. Original preflight and standalone gate run separately:
```sh
python3 -B -O "$SRC/external_preflight_w89.py" --zip "$ZIP" --repo "$REPO" --run-neg-tests
python3 -B -O "$SRC/run_w89_unified_gate.py" --repo "$REPO" --out-dir "$OUT/live" --workers 3 --timeout 600
```
Preflight PASS (15 entries, 1034 pins, 33 negative archive checks; duplicate warning intentional). Actual gate FAIL (5/9 schema PASS, T04–07 schema FAIL, 14 missing fields). All nine producers exit 0, no timeouts. T08 216 synthetic negative mocks rejected, not a proof replay. T09 accepts counts it does not fully reconcile. See [gate review](gate_peer.md).

Only the actual unified summary and inherited T04–T08 outputs are published, compacted (T06 temporary checkout prefixes normalized to repo-relative). Invalid literal T01–T03/T09 outputs are not published. Original source files unchanged and retained privately. Independently produced evidence:
- ids.py with pinned source and population (see ids.md)
- q60_peer.md, q6_peer.md, crt41_peer.md, crt_b_peer.md, prior_recover.md: replay exact GMP and proof arithmetic. Each includes source, exact rows and input/output TSV evidence; use fresh temporary outputs.
- REALIZABILITY.md and C++ scanner: full 1M and 50M deterministic scans.
- ap_peer_w89.py: independent exact inherited AP/covers regression.
- cohort_reconciliation.json: certified IDs, distinct scope, actual remaining and claimed-without-proof IDs; not a substitute for replaying arithmetic.

The outer combined dispatch was not executed. No claim that the submitted gate passes.
