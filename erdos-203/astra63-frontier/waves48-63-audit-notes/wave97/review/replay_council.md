# W97 independent replay council — scoped PASS / overall HOLD

I rehashed the 42,045-byte input archive: SHA-256 `f09070187dca3666512f9bf465aaed7d02bfdea5c458f9bf6a950927e5327887`. All 12 members passed CRC and matched the extracted original byte-for-byte, including all supplied individual SHA-256 values. Review checkout was `817a414600f7f38b698587624d8a4b8406aea408`. Observed runtime Python 3.12.16, GCC 14.2.0, gmpy2 2.3.2/GMP 6.3.0, OR-Tools 9.15.6755. No source changes or additional expensive solver runs by this council.

## Receipts and limits

- Actual `master_B.json` and `master_BO.json` both report 9/9 children and 19/19 checks, with `cpp_ran=true` and L12/L36 exact field agreement. The stock crosscheck only covers those two periods; do not promote compiler-skipped execution to evidence. The separate RUP oracle replays five finite periods.
- Both `master_live.json` and `manifest_live.json` report PASS for the pinned W92 fixture byte binding, 15 role constants, 61 LPFs and 4 batches. These are fixed data, not new native proof execution or historical recovery. The independent manifest oracle regenerated the typed streams and census.
- Independently read both complete JSONL streams with terminal receipts. L55440 has 116 records, including 114 SAT/added-point rows, elapsed 118.5037 s, final point count 144, outer exit 0. L65520 has 117 records, including 115 SAT/added-point rows, elapsed 118.8601 s, final point count 145, outer exit **124**. The finish JSON for each says budget_reached and full_grid_excluded_certified=false. Thus the second process did not exit normally despite emitting the terminal JSON; count verified rows only, not a clean whole-process PASS.
- Exact trace SHA-256: `cegar_55440.jsonl` = `160f59025e6ebcae119f58b2a81b1c1fba09449186a4d6c0e1a5f19de873f415`; `cegar_65520.jsonl` = `e7ba27009cfe2383da1d46874222ff9c3eab43832a39388982c0f6e901abb5bf`. Both match `cegar_verified.json` step counts, complete factor pool, and six sampled CNF digests. The stock source contains no original 328/371-step raw receipts or wall-clock 120-second outer timer. These independently run 114/115-step pilots are honest bounded evidence, not reproduction of the original claimed counts. Final appended sets are not shown SAT; each last witness covers the preceding set and fails its new point.
- Review reports separate restricted mathematical CNF validity from the missing integrated complete-prime-pool binding, and generic CDCL proof emission defects from the five genuine small-instance RUP certificates. Local proposed patch tests are not an upstream change.

## Portable replay inventory

Set `S` to the absolute clean extracted original 12-file package directory, `R` to the pinned review repository, `W="$R/erdos-203/astra63-frontier/waves48-63-audit-notes"`, `V` to the reviewed W97 evidence directory. Install the observed gmpy2/OR-Tools versions in an isolated environment and GMP C/C++ development headers for the arithmetic oracle. Use a temporary binary/output directory; do not write generated files into the pristine source directory. Execute:

```sh
(cd "$S" && python -B -W error::SyntaxWarning test_w97_master_regression.py --selftest)
(cd "$S" && python -BO -W error::SyntaxWarning test_w97_master_regression.py --selftest)
(cd "$S" && python -BO -W error::SyntaxWarning test_w97_master_regression.py --verify-live-manifest "$W/wave92/review")
g++ -std=c++17 -O2 -Wall -Wextra "$V/m1_oracle.cpp" -lgmpxx -lgmp -o /tmp/w97-m1-oracle
/tmp/w97-m1-oracle > /tmp/w97-m1.tsv
python -BO "$V/m1_oracle.py" "$S" /tmp/w97-m1.tsv
python -BO "$V/cnf_oracle.py" "$S"
g++ -std=c++17 -O2 -Wall -Wextra "$S/w97_rup_lrat_checker.cpp" -o /tmp/w97-rup-checker
python -BO "$V/rup_oracle.py" "$S" /tmp/w97-rup-checker
python -BO "$V/cdcl_peer.py" "$S"
python -BO "$V/density_oracle.py"
python -BO "$V/linear_amo.py" "$S"
python -BO "$V/commander.py"
python -BO "$V/overlap_peer.py"
python -BO "$V/q13_oracle.py" "$S"
python -BO "$V/manifest_oracle.py" "$W" "$S"
python -BO "$V/manifest_scope.py" "$S" "$W/wave92/review"
python -BO "$V/cegar_receipt_verify.py" "$V/cegar_55440.jsonl" "$V/cegar_65520.jsonl"
```

The commander oracle reads existing trace files beside its script. The bounded pilot itself can be rerun into a fresh temporary directory with `timeout 120s python -BO "$V/cegar_replay.py" "$S" 55440` and the analogous 65520 command, retaining stdout, stderr and shell exit code for each. Counts and timings can vary; the receipt verifier must check whatever iterations actually completed. This council inspected command arguments and recorded evidence; the commands are not a claim that I reran all specialist computations.

No new finite exclusion; 160/557 unchanged. Batch 1B not executed, historical 748 unavailable/unsubtracted, original Issue #3 provenance and Issue #4 algebra/transfer obligations still open. Keep PR #2 draft/HOLD.
