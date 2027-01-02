# Wave 103 provenance and reproducibility audit

**Verdict: scoped PASS on exact archive inventory; HOLD full scientific provenance and Issue #3.**

Both direct v7 CLI runs under Python `-B` and `-BO` returned valid, zero errors, 25/25 on-disk files matching supplied manifest, and byte-identical JSON results. Coupled with root ZIP SHA and extraction check this supports identity of submitted archive.

Review of source reveals:
- The tool proves consistency against its supplied manifest, not completeness against an independently fixed required-artifact schema. There is no independently authenticated manifest, so dynamic file count cannot establish semantic completeness.
- Eight checkpoint labels are recorded, but W96–W99 remain literal placeholders ("W96", ..., "W99"), not commit SHAs. The four full SHA values are string-checked, not resolved or traversed in Git. Local review checkout is exactly the W102 anchor a40eaa48269bd25670b9a9439299322da7969bfb. The governance agent separately verified default and review branch refs live. No assertion of fully authenticated ancestry follows.
- The Issue #3 boundary ledger is embedded with honest values, but validate_manifest does not evaluate this ledger. W101 arithmetic is conditional on all three inputs being exact ints and does not check all W101 pins. W102 validation checks only selected pins. Governance claims are not equivalent to historical raw certificate evidence.
- Master regression compiles all four C++ sources, but runs neither the 5M sieve nor coupled hybrid runner; tests only 3 gate rows, 4 small finite-difference grids and H3 rows 1/4 smoke. It does run all-k and actual-prime transfer scripts. It does not invoke Lean. Subprocess results are gated by return code, not comparisons with the submitted scientific report. Root's B run records PASS with all listed step return codes zero.
- MUT-57 through MUT-66 operate on synthetic make_clean_state fixtures and separate handwritten validators. The toy inventory uses alpha.py/beta.json, Lean fixture only a reflexivity theorem, and C++ truth fields are supplied fixture constants; the ten tests are not mutation tests of the actual production verifier, actual provenance script, original theorem, compiled Lean file or full archive. Their pass is useful local regression evidence, not comprehensive gate certification.

Issue #3 remains open: original historical 748 records unknown/unsubtracted; Batch 1B not executed. Recommend fixed required artifact schemas, authenticated lineage refs and pinned prior manifests; compare regenerated results semantically and execute each full track including Lean. Preserve 557 canonical GE100 and separate 32 Beyond-GE100. No merge or issue closure.

## Independent lineage supplement

After deepening the local review clone, the actual final review commits are W96 817a414600f7f38b698587624d8a4b8406aea408; W97 ea435c8bc3c35a492f63a6b3de8ae385d71ad8a0; W98 38021833ceb0e06531bf9191089b47d2d1738814; W99 98634971af2f17aea98ada06fa72a9f8959e0e5e. The recorded W100 → W101 → W102 ancestry checks returned success. These are independent observations, not functionality of v7.
