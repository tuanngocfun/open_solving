# Wave 70: archive and unified-gate scope

**Vote: HOLD overall; keep Issues #3 and #4 OPEN.** The new gate consolidates the four tracks and is better scoped than Wave 69. It does not establish full independent mathematical completeness.

## Independent checks executed

- Original SHA-256: `3aeed2ed9b2f2d05a4499e402bd1da165739d8e1c5484960428e53e0233ea877`. All 20 extracted non-directory members matched the original byte for byte. The 127-row S18 output has CRLF newlines; preserve original bytes when archiving.
- Re-ran `python3 -B -O check_archive_completeness_w70.py --run-neg ORIGINAL_ZIP`: 19/19 manifest members and all seven original manifest-integrity rejection controls pass. See `archive_replay.log`.
- Imported actual gate's static routines under `python3 -B -O` to test the extracted original package: 7/7 AST checks, 20 text files scanned (including final manifest), 8 ledger entries and all four required statuses. The shipped gate reports 19 text files, consistent with pre-manifest assembly. Ledger values are status/metadata checks, not independent theorem proof.

## Remaining integration/scope gaps

1. Original `run_w70_unified_gate.log` has `[1]` through `[4]`, then PASS; no `[5] INTEGRATED_ARCHIVE_COMPLETENESS`. The integrated ZIP option is implemented but optional and was not exercised by that logged gate run. The standalone archive replay here independently passes. Do not report integrated archive execution just from that original log. A release command should explicitly supply the original ZIP and verify the extracted source content is the same package before running live code.
2. A3/A4 pins all four *data* artifacts, but the two imported strict-checker Python sources are path-selected and not hashed before import. Git commit anchoring is meaningful, but a portable claim of complete transitive SHA pinning requires pinning those exact checker sources as well. A1/A2 does correctly pin its reused C++ and Python source.
3. B2 integrated invocation passes `--verify-only --gmp-sample 6`; it does not freshly regenerate the 127-row producer output. It regenerates and checks the census and matches 127 packaged rows against a pinned historical reference, then runs sampled direct GMP. The separate original B2 report records 127 fresh producer rows and eight GMP S18 checks. Neither is evidence for all 127 independently direct-GMP checked. Review of actual numerical correctness is delegated to the finite-certificate specialist here.
4. B2 verifies ordered `[60,187)` and nine fields on each new row, but prints cumulative `[0,60)` completion without taking previous slices as pinned inputs. The exact cumulative 187/187 union can be independently checked across archived prior artifacts; current gate does not perform that check. For a fully self-contained cumulative gate add earlier public slices as inputs, verify pinned identities and all period sets, and reconcile exact disjoint union.
5. B2 selects mandatory endpoints, maximal margin row and evenly spaced candidates, then sorts and truncates to target sample size. This can drop a mandatory endpoint. Exact sampling on authentic input:
   - Six-row integrated sample: 10428660,10471680,10495980,10537560,10547460,10581840.
   - Eight-row separate sample: 10428660,10466280,10485720,10500840,10527660,10547460,10567440,10591680.
   - Maximum qTot `527041/527373` at 10547460 included; final row `10665600` excluded by both choices. Reserve mandatory endpoints before filling remaining stratified positions.
6. Existing overall blockers remain: 678 S18 delta targets outside approved public queue, and Issue #4 scope is incomplete. No private period queue materialized, embedded, or published in this review. Retain the source archive and findings on review branch only.

The full four-track gate was not rerun here, to avoid duplicating the independently delegated expensive A1/A2, strict primality, D1 and B2 computations. The independent individual specialist results, not a synthetic marker-only combined run, establish actual live scope.

## Cumulative public in95 union checked independently

Using the original W66/W68/W69/W70 ZIPs and only the public queue/reference members in W64 archive, `check_public_in95_union.py` pins six exact member hashes and checks the ordered slices `[0,10)`, `[10,20)`, `[20,60)`, `[60,187)`. Actual replay: 187/187 exact distinct period union and 1,683/1,683 matching non-timing fields, plus all 187 recorded `qS+qR=qTot<1` and `closed=1`. See `public_in95_union.log`. This independently corroborates the cumulative public artifact accounting even though the shipped B2 gate does not itself check previous slices. It is not exhaustive independent direct GMP verification. The script does not read or publish the private delta queue.
