# Wave 106 Clean-Room Execution Playbook

## 1. Python Dual-Mode Clean-Room Check (`-B` and `-BO`)
```bash
python3 -B run_w106_cleanroom_check.py > /tmp/w106_B.json
python3 -BO run_w106_cleanroom_check.py > /tmp/w106_BO.json
diff -u /tmp/w106_B.json /tmp/w106_BO.json
```
Expected: exit `0`, byte-identical JSON output, `0` `__pycache__`, `0` `SyntaxWarning`, `0` `assert`, `0` bare `except`, exact `MANIFEST_SHA256.json` bijection.

## 2. Optional C++ Exhaustive H3 Singleton Replay (Track 3)
```bash
g++ -O3 -std=c++17 track3_h3_singletons/h3_verify_ext.cpp -o /tmp/h3_verify_ext && /tmp/h3_verify_ext
g++ -O3 -std=c++17 track3_h3_singletons/h3_slope_probe.cpp -o /tmp/h3_slope_probe && /tmp/h3_slope_probe
```

## 3. Optional Lean 4.19 Verification (Track 8 — Requires Lean 4.19.0)
```bash
lake env lean track8_lean4/W106CRTAndH3Extensions.lean
```
