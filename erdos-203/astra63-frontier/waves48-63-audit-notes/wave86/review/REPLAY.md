# Replay on pinned prior checkout

Use the original supplied archive and checkout at `a433e534a5a64e7676dff765343410f8248e9124`. Require Python 3, g++ and GMP development libraries; set variables ZIP, REPO, SRC (source directory), OUT (fresh output directory).

```sh
python3 -B -O "$SRC/external_preflight_w86.py" --zip "$ZIP" --repo "$REPO" --run-neg-tests
mkdir -p "$OUT/live"
python3 -B -O "$SRC/run_w86_unified_gate.py" --repo "$REPO" --src-dir "$SRC" --out-dir "$OUT/live" --out "$OUT/unified_replay.json" --workers 3 --timeout 600
```

Executed separately: static preflight and actual standalone gate, not outer combined dispatch. Original negative-archive test deliberately emits duplicate-name warning. Results stored in the adjacent logs, JSON and individual live result files. JSON compacted for publication without changing mathematical values; T06 manifest locations normalized from checkout-absolute to repository-relative paths. Original source SHA manifest checked separately.

Independent replays: see t01_peer.md, t02_peer.md, t03_peer.md, direction_extra_a.md and noncart_extra.md in this directory; their scripts, exact JSON and GMP evidence are included. Use fresh temp outputs for replay.
