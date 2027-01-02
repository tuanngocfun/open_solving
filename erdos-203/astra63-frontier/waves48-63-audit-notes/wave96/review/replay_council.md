# Independent replay council — scoped PASS, overall HOLD

Reviewed shared scripts/receipts and confirmed input package SHA-256 `7cb1b15edea0a0dcbfa2a819ed6d6abe080f6ef66f248123856b077b076644d1` and review checkout `b9dca3d3ecf210714b4b4d69a27091567f77a1de`. Independently rehashed W92 review inputs: `direction.json` = `7695b927bfd27902624763ac657b7b0f4659c44480526a40b497c86c39417f96`, `fold.tsv` = `batch.tsv` = `631291e7bee16b1e83bbb9297ab4260a3e113746772d7c0976737b32c0ed96f9`, `join.json` = `4a648b0ce8b3f5245295536da4e63318488b7a981caab9a285b158ea86f9f582`. Runtime observed Python 3.12.16, GCC 14.2.0, gmpy2 2.3.2 linked GMP 6.3.0; native C++ requires GMP development headers/libgmpxx/libgmp. Pure Python mathematical oracles are standard-library only, except `native_small.py` explicitly imports gmpy2. The two native arithmetic routes share the underlying GMP library, not independent library implementations.

## Portable replay inventory

Use a dedicated fresh extracted original 18-file package `$S`, the pinned checkout `$R`, and `$A="$R/erdos-203/astra63-frontier/waves48-63-audit-notes"`. Set `$V` to this review-artifact directory. Install gmpy2 2.3.2 in an isolated environment and supply the compiler/GMP dependencies. Do not run from a modified source package, and pass explicit paths (two oracle scripts have fallback local scratch paths). Commands below are derived from inspected script arguments and specialist reports; this council did not rerun every specialist oracle again.

```sh
(cd "$S" && python -B -W error::SyntaxWarning test_w96_real_cert_regression.py --selftest)
(cd "$S" && python -BO -W error::SyntaxWarning test_w96_real_cert_regression.py --selftest)
(cd "$S" && python -BO -W error::SyntaxWarning test_w96_real_cert_regression.py --verify-live-bundle "$A/wave92/review")
(cd "$V" && python -BO membership96.py "$A" "$S")
(cd "$V" && python -BO provenance96.py "$A" "$S")
(cd "$V" && python -BO native_small.py "$S")
g++ -std=c++17 -O2 -Wall -Wextra "$V/native_oracle.cpp" -lgmpxx -lgmp -o /tmp/w96-native-oracle
/tmp/w96-native-oracle "$A/wave92/review/fold.tsv"
g++ -std=c++17 -O2 -Wall -Wextra "$V/native_fold_oracle.cpp" -lgmpxx -lgmp -o /tmp/w96-native-fold
/tmp/w96-native-fold "$A/wave92/review/fold.tsv"
(cd "$V" && python -BO residual_probe96.py "$S" "$A/wave92/review/direction.json")
(cd "$V" && python -BO residual_geometry96.py)
(cd "$V" && python -BO exp1_oracle.py "$S/w96_exp1_bernstein_cyclotomic_gcd.py")
(cd "$V" && python -BO exp2_oracle96.py "$S")
(cd "$V" && python -BO exp3_oracle.py "$S")
(cd "$V" && python -BO exp4_oracle.py "$S")
(cd "$V" && python -BO sat_oracle.py "$S")
(cd "$V" && python -BO sat_peer.py)
(cd "$V" && python -BO h3_oracle.py)
```

At the time of review, the two stock selftest receipts contained 14/14 PASS and exact optimization forwarding; independent native 8/8 logs are present for both C++ implementations. Provenance log explicitly distinguishes 14 raw public artifacts checked and one unavailable historical role. The full live-master output `live_w96.json` was still empty (running), so do not count the terminal result until its JSON and exit status are available; it has two separate 300 s child timeouts. The existing 8/8 arithmetic proof is already backed by independent native specialist tests, distinct from the full-package CLI run. No new Batch1B, historical 748 reconciliation, complete original H3 theorem or global solution was executed. Keep PR #2 HOLD and Issues #3/#4 OPEN irrespective of the scoped replay.

**Terminal follow-up:** The full live master subsequently completed with exit 0, eleven checks true, native gmpy2, fourteen stock mathematical negative controls rejected, and no errors. See [live receipt](live_w96.json).
