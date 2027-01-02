# Wave 94 independent review replay

Inputs: verified W94 source ZIP (SHA-256 shown in VERDICT.md and file inventory `source_sha256.txt`); a checkout of this review branch containing the pinned W92/W93 public artifacts. Extract to a separate directory. Native gmpy2, Python 3.11+, C++17 compiler, and SymPy for Exp1 independent oracle. Do not run the imported tests from a private data directory. All probes use disposable copies; some intentionally demonstrate that the incoming verifier accepts bad inputs. A probe that reproduces a defect is not a proof PASS.

Set `A` to the absolute path of `erdos-203/astra63-frontier/waves48-63-audit-notes`, `S` to extracted incoming source, and `R` to this review directory. The Wave 92 [replay](../../wave92/review/REPLAY.md) regenerates the complete 22M census, full and folded GCDs, directions and join. Use its regenerated census as CENSUS below. Run W94 source master selftest first without the hardcoded fallback directory, then explicit live replay with genuine fixtures to reproduce the distinction.

```sh
python3 -B -W error::SyntaxWarning "$S/test_w94_real_cert_regression.py" --selftest
# Expected clean source-only exit 1; see master94.md.
python3 -B -W error::SyntaxWarning "$S/test_w94_real_cert_regression.py" --verify-live-bundle "$A/wave92/review"
python3 -B "$R/gate94.py" "$S" "$A/wave92/review"
python3 -BO "$R/repro_live_mutations.py" "$S" "$A/wave92/review"
python3 -B "$R/master94_probe.py" "$S" "$A/wave92/review"
python3 -BO "$R/fresh94.py" "$S"
python3 -BO "$R/census94.py" "$A" "$CENSUS" "$S"
python3 -BO "$R/h394.py" "$S"
python3 -BO "$R/exp1_94.py" "$S"
python3 -BO "$R/exp2_94.py" "$S"
python3 -BO "$R/exp3_94.py" "$S"
python3 -BO "$R/exp4_94.py" "$S" "$A/wave93/review"
```

Refer to each companion report for exact additional arguments and diagnostic results. Do not run any Batch 1B jobs merely because a canary gate passes. Neither the existing 160/557 proof count nor the historical unknown overlap is modified.

Additional independent checks:

```sh
python3 -B "$R/bounded94.py" "$A"
python3 -BO "$R/residual_peer94.py" "$A/wave92/review/direction.json"
python3 -B "$R/provenance94.py" "$A" "$S" "$CENSUS"
python3 -B "$R/provcouncil94.py" "$A" "$S" "$CENSUS"
python3 -B "$R/gatecouncil94.py" "$S" "$A" "$CENSUS"
```

The bounded driver uses the pinned W92 input snapshot and independently regenerates the actual proofs and join. Its existing-artifact-only mode is explicitly not fresh replay.

```sh
python3 -BO "$R/proofcouncil94.py" "$R/residual_peer94.py" "$A/wave92/review/direction.json"
```
