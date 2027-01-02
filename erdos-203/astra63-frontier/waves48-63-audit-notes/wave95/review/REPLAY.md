# Wave 95 independent audit replay

Inputs: authentic supplied W95 source archive identified by SHA-256 in VERDICT.md; extract in a separate directory S. Set A to the path ending in `erdos-203/astra63-frontier/waves48-63-audit-notes` in a checkout containing the W92–W95 public review artifacts. Set R to this review directory. Native Python 3.11+, gmpy2 and g++ are required for bounded native replay.

```sh
python -B "$A/wave94/review/bounded94.py" "$A"
python -B -W error::SyntaxWarning "$S/test_w95_real_cert_regression.py" --selftest
python -BO -W error::SyntaxWarning "$S/test_w95_real_cert_regression.py" --selftest
python -BO -W error::SyntaxWarning "$S/test_w95_real_cert_regression.py" --verify-live-bundle "$A/wave92/review"
```

These are the actual genuine scoped replays performed. Proof-audit diagnostic scripts are provided separately; see each report for invocations and semantics. A diagnostic that confirms improper acceptance is not a proof PASS. W95's claimed standalone proof gate cannot derive the full native GCD or independently authenticate the canonical cohort; the prior bounded native driver should remain the reference for the eight existing proofs. Do not advance Batch 1B.
