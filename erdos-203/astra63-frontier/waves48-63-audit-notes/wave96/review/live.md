# W96 clean-room master replay

Scope: unedited 18-file incoming W96 package on the exact pinned W95 checkout, using the public W92 Batch 1A certificate artifacts. Nothing here authorizes new Batch 1B calculations or establishes additional periods. No repo edits were made by this reviewer.

## Reproduction

Use `S` for a fresh extracted W96 package and `A` for the review-branch waves directory. In this run the environment included installed gmpy2 from `/tmp/w96/deps`.

```sh
cd "$S"
python3 -B -W error::SyntaxWarning test_w96_real_cert_regression.py --selftest
python3 -BO -W error::SyntaxWarning test_w96_real_cert_regression.py --selftest
python3 -BO -W error::SyntaxWarning test_w96_real_cert_regression.py --verify-live-bundle "$A/wave92/review"
```

Both clean selftests exit 0, 14/14 children PASS, `errors=[]`; optimize flags 0 and 1 respectively; AST counts zero bare asserts, bare excepts, and silent excepts. Package exactly 18 files and zero pycache pre/post. Raw machine-readable receipts `live_selftest_B.json` and `live_selftest_BO.json`.

Input file digests independently rehashed:

- `fold.tsv` and `batch.tsv`: `631291e7bee16b1e83bbb9297ab4260a3e113746772d7c0976737b32c0ed96f9`.
- `direction.json`: `7695b927bfd27902624763ac657b7b0f4659c44480526a40b497c86c39417f96`.
- `join.json`: `4a648b0ce8b3f5245295536da4e63318488b7a981caab9a285b158ea86f9f582`.

The rows contain 768 known prime incidences and six residual bins. Exact maximum printed bound is `209171/234600` at period 10322400, corresponding margin `25429/234600`. The eight selected periods and bounds:

| Period | Bound |
|---:|---:|
| 10701600 | 18515849/21403200 |
| 10920000 | 1352407/1560000 |
| 10299960 | 111591/127160 |
| 10225800 | 388487/444600 |
| 10322400 | 209171/234600 |
| 10474200 | 1162529/1309275 |
| 10867500 | 9394687/10867500 |
| 10909800 | 9643169/10909800 |

## Gate semantics

The verifier recomputes the exact full and reduced-input GCD, checks each displayed known prime is prime and has the stated exact common order and valuation, and calls the residual peer on every residual. Its residual cutoff check makes an actual prime sieve and gcd blocks, rather than inferring absence from the supplied census digest. This is genuinely stronger than W95's validation of internally consistent arithmetic. Native exact GCD remains expensive and must succeed; for the eight fixed periods, no pure Python fallback is allowed. The actual eight rows are already included in 160/557 (397 unresolved). This result cannot substitute for missing historical provenance, H3 proof completion, or the separate simultaneous realizability/SAT problem.

The stock live list includes coherent incorrect GCD values, foreign ID swap, zeroed census digest and inconsistent batches, along with order, known mass, directional mass, tail, margin, selected prime, missing ledger, duplicate row and truncated ledger checks. The package summary's label `corrupt_join` is descriptive; there is no literal `corrupt_join` named case in the current 14-case list. The join tests establish canonical set digests and counts; `largest_prime` receives structural primality/order/length checks, not independent linkage to each ID. These are distinct from mathematical validity of the fixed certificates. The master subprocess result check validates `checks` when a dictionary is supplied, which is not itself a complete expected-check schema. Do not equate successful stock regressions with exhaustive assurance.

The two native formulas are mathematically equivalent by modular reduction. They are not fully independent implementations of GCD: both call the same selected GMP backend. The installed `gmpy2` is selected first in this replay; a separate reviewer can test the ctypes path without gmpy2. The direct values and residual computations are nonetheless independently recomputed from the input period values.

## Terminal live receipt

The unmodified master completed successfully at about 20:41 VN, after starting the live step about 20:36:17 VN. Exit **0**; all eleven reported checks true (`live_canonical_membership`, `live_residual_order_peer`, `live_real_cert_native_gcd`, `live_14_mutations_killed`, exact mutation count, and package checks). `errors=[]`, `live_mutations_killed=14`, `live_mutations_total=14`, `native_gcd_backends=["native_gmpy2"]`, `optimize_flag_forwarded=1`. Version verified: gmpy2 2.3.2 / GMP 6.3.0. The machine-readable result is `live_w96.json`. Native ctypes was not exercised by this particular run since gmpy2 was installed. Existing eight certificates are supported; no new exclusion is claimed.

**Verdict:** PASS for stock master, authentic pinned Batch 1A and its 14 stock mathematical regression controls. HOLD for the wider project, PR #2, Issues #3/#4, and automatic advancement to Batch 1B until independently reviewed mathematical/provenance conditions are satisfied.
