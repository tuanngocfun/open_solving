# Independent Wave 67 Issue #3 review

**HOLD** Issue #3, despite substantially improved sampled equality checks. This is an audit of the mathematical replay engine; the five reproduced limitations are not covering-system counterexamples.

## What passed

* Fresh `python3 -B -O test_replay_semantic_w67.py` run: **20/20** shipped tests, including 250/250 known D1 arithmetic comparisons with Wave 66's corrected table. Exact worst bound remains 796123552721/10^12 at L=2433600. The archived 250 genuine rows were independently checked by Wave 66, including actual complete exact stripped GCD, deterministic prime factor proof and minimal joint order; these results are not invalidated by the new checker gaps.
* Fresh actual GMP replay with `--per-track 2 --d1-audit-legacy-1-over-p`: **8/8** endpoint rows from four genuine tracks (D1 W66, S18 in95, S18 W63 delta, S20). All eight log lines match the submitted claims. The audit-legacy flag computes and reports corrected bounds but deliberately permits old 1/p columns; it is not strict certification that the original 14-column table has been rewritten.
* Stage B recomputes the full GCD, enumerates exact small prime support through 22M, and isolates residual support at each exact joint order via divisor GCDs. The arithmetic cap is conservative for distinct prime counts: each residual prime of joint order e has p>pmax and p congruent 1 mod e, so every distinct such prime contributes at least the first admissible progression integer to the product; using that same lower bound for all is conservative. The prior independently regenerated census, 100/100 S20 and 20/875 S18 producer rows remain verified within their stated scope.
* Historical W64 archive physically available to this independent audit: 392/392 embedded hashes pass and the externally pinned ZIP SHA-256 is `8b97000002e34b8475c56a4f8cead1dfb3d6ae3211fdcb2614325e24b017c5a0`. The new dependency manifest pins all 18 replay-input files and 67 relevant additional historic shards, ledgers and script/log entries. This records their identities, not a full producer replay nor restoration of the original eleven missing S18 shards.

## P0 — Composite factor accepted as a prime in D1_14

`joint_order` assumes a prime input; `verify_d1_14_row` does not verify primality before it calls that function. At L=48 the exact GMP gcd is 750295 = 5·7·13·17·97, with respective exact joint orders 4,6,12,16,48. But 1105=5·13·17 has simultaneous order 48 and 48 divides 1104. The verifier accepts factors 7,97,1105 with `--d1-p-cutoff 3`, calculates 5/24 instead of the actual 7/12, and accepts an artificial known term 1/2 as total 17/24, although expanding that same assumed known term gives 13/12. Full gcd equality, factor product equality and the order minimality test all pass. This is an explicit local mathematical checker countermodel; it is not an assertion that L=48 admits a cover. The default cutoff does not protect the definition: a composite surviving the cutoff may also pass. The present genuine D1 batch has no such composite because the separate W66 independent proof factors all residual terms.

Remedy: require deterministic primality or verified primality certificates before joint-order computation for every residual factor; do not accept factor products alone. Add the L=48 synthetic regression. Preserve the distinction between an inherited known contribution and the newly certified residual.

## P0 — Inherited base and saving not bound to pinned period table

The actual genuine L=2430234 has inherited known-minus-saving bound 237611206721/10^12. Change both known and saving columns to 0 (also update ksum, full bound and margin consistently), retaining the genuine residual and factors. W67 accepts the mutated row with the residual alone, 5/2430234. The exact GCD does not certify the known bound or its saving. A proof-grade gate must bind those numerical inputs and the queue membership to the historical immutable certificate and independently establish the associated inequality or explicitly inherit it from a validated proof.

## P1 — Coverage and semantic limitations

* Legacy `d1_7` accepts L=4 with `FREE_EQ_1` even when the exact residual is 5. It verifies equality/stripped count and a known-bound threshold, not the factorization or full residual density of FREE_GT_1; label it as a partial replay only, enforce status consistency, and never sum its rows as closed without further evidence.
* `parse_track_file` checks L and uniqueness per track but only sampled rows have complete schema, arithmetic and GCD semantics checked. An unsampled malformed row is accepted. This is expected for a sampling tool but conflicts with a blanket fail-closed release-gate claim. Implement an all-row schema check, pin expected track/query IDs and counts, and distinguish full vs sampled outcomes.
* Duplicate across tracks permitted; a repeated track is counted twice. This can be legitimate repeated evaluation, but the printed row-evaluation count is not a unique-L coverage count. Require disjointness when used as a closure ledger.
* D1_14 verdict/status correspondence not explicitly enforced. Treat verdict metadata as descriptive until independently validated.

## Provenance and finish line

Wave 67 does not supply new closed periods. W66's ledger counts remain D1 27750/32031 (4281 unresolved) and S20 326982/333333 (6351 unresolved, of which 5976 Stage B). The S18 875-row union was reconstructed with exact partition and conditional stored-G arithmetic in W66, but only 20 actual row producer replays; 855 independent full replays still missing. Pinning the actual W64 file/archive is a useful reproducibility step; no guarantee future reviewers have access to that external archive from Git. To claim stand-alone reproducibility, deliver the required historical inputs or provide a stable downloadable archive and exact hash, and complete (or explicitly narrow) the historical claims. Keep Issue #3 OPEN.

## Reproduction

The regression script takes the original source and W66 evidence directory as explicit arguments:

    python3 -B -O check_semantic_scope.py /path/to/wave67/source/03_issue3_semantic_replay /path/to/w66-input
    python3 -B -O pin_w64_replay_dependencies.py /path/to/erdos203_waves_48_to_64_archive.zip w64_replay_dependency_manifest.json

The shipped test suite accepts a directory containing `source/` (original W66 files) and `review/derived-finite/` (independent W66 table). To reproduce the eight samples use those source files, `--per-track 2`, and `--d1-audit-legacy-1-over-p` exactly as described in the W67 log. The independent scripts and logs here are separated from the supplied source and were not used to alter it.

## Narrow repair, not a generic verified release gate

The new `verify_d1_w67_pinned.py` only supports the 250 specific historical W66 D1 rows. It pins the W67 arithmetic engine and W66 exact known/saving input (the latter SHA-256 is `52d6329063129985f45be42b182a0f49281ec727be385189f0fda51e5aac0e2c`), enforces the entire 250-period set, checks all known/saving values, checks all status/verdict pairs and deterministically trial-proves every residual factor (supported range <110 million, actual maximum 109410481). The table `d1_strict_corrected_w66_250.tsv` replaces all three old residual/full/margin columns with the prior independently corrected joint-order arithmetic; no original source is overwritten. It only invokes the engine in strict mode; legacy D1_7 cannot enter this proof. The engine's exact full-GCD stripping and strict 1/e checks are invoked for every requested row, and the program reports `FULL_SCOPED_REPLAY` only for 250/250, otherwise `SAMPLED_ONLY`. This repair inherits and pins the previous proof of known/saving, rather than independently deriving that mathematical contribution.

    python3 -B -O test_d1_w67_pinned.py /path/to/w66/source/03_dir1_2m_2p5m_14col/chunk_2m_w66_250_in.tsv d1_strict_corrected_w66_250.tsv
    python3 -B -O verify_d1_w67_pinned.py --engine /path/to/w67/source/03_issue3_semantic_replay/replay_semantic_w67.py --known /path/to/w66/source/03_dir1_2m_2p5m_14col/chunk_2m_w66_250_in.tsv --corrected d1_strict_corrected_w66_250.tsv --workers 2

Nine regression/preflight tests pass; 250/250 preflight and a fresh exact 2/2 endpoint replay pass. A separate attempted full rerun was interrupted after the 50/250 completed checkpoint, deliberately avoiding redundant re-computation. The full W66 independent replay remains the evidence for all 250 GCDs. No broader period closure is inferred.
