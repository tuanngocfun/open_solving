# Wave 97 independent review — scoped PASS / HOLD

**Erdős Problem #203 remains open. PR #2 stays draft, Issues #3/#4 stay OPEN, and Batch 1B remains unexecuted.** 21 distinct specialist and council agents completed. Input ZIP (12 files, 42,045 bytes) matches the supplied SHA-256 `f09070187dca3666512f9bf465aaed7d02bfdea5c458f9bf6a950927e5327887` and per-file hashes. Reviewed against W96 head `817a414600f7f38b698587624d8a4b8406aea408` and actual default branch `erdos-203-binomial-hybrids` at `b4437020f3761252f5f7538008176fa3496f2009`.

## Verified results

| Track | Independent outcome |
|---|---|
| Arithmetic | 114/114 exact prime records with C++ GMP and Python; 55 and 56 in large periods, both complete GCDs and W96 hashes match |
| CNF and CRT | 130 point sets; 11,550 full multiplier-class comparisons; 27 deletion witnesses; L36 nine-point inclusion-minimal coupled UNSAT |
| RUP kernel | Python/C++ exact agreement on L=6,12,24,36,48; 722 additions independently replayed, 375,768 AMO choices enumerated |
| Stock master | 9/9 children, 19/19 checks both -B and -BO; C++ compiled and actual L12/L36 cross-check; live fixed-manifest PASS |
| CEGAR | 114 + 115 restricted SAT witnesses and actual uncovered points independently checked; 6 sampled exact DIMACS hashes; final sets 144/145 not yet solved |
| Manifest | 15 typed role pins + 49,240-row census independently reconstructed; 4 raw fixture hashes and 61 LPFs; fixed W92 fixture only |
| H3 local | 30 primes, 1,688 exact convolution triples, q13 det 4374 and all 13 single-row deletion ranks; original H3 obligations unresolved |
| Compact AMO | 165,859 exhaustive assignment comparisons across five encodings; 4-ary commander independent oracle also passes |
| Overlap lemma | 1,099 graphs and 33,866 membership patterns; pointwise forest inequality valid; prospective exact tree DP |

The 120-second audit of each target produced only 114/115 verified steps, not the prior claimed 328/371. L55440 process exited 0; L65520 emitted the terminal budget receipt but outer timeout exited 124. Both outcomes are bounded evidence, not global SAT or UNSAT. No new period exclusion: **160/557**, 397 open, historical 748 unknown and unsubtracted.

## Confirmed barriers

1. **P0 incomplete mathematical proof binding:** caller-supplied prime records are not authenticated to the entire GCD by the canonical CNF builder. An exact L12 two-point example is SAT with full prime pool [5,7,13] but UNSAT with {5}; the RUP verifier correctly proves only its supplied formula. No unified exact-GCD/complete-prime-pool/point-set/variable-map/CNF/proof validator exists yet. The small stock tests use actual complete pools and remain sound.
2. **P0 generic CDCL proof production:** 512 of 733 truly UNSAT tiny formulas emitted proof receipts the checker rejected, without observed wrong classification. A separately tested minimal initialization repair fixed 469 invalid receipts in a distinct 712-formula test sample (570 UNSAT; 0 invalid after proposed fix). Integrate the fix and exact regression, not just accept solver UNSAT. The incoming source is unchanged.
3. **P1 proof caps:** pairwise AMO crosses 200,000 clauses at 113/114 actual CEGAR points. Sinz sequential AMO alone exceeds 20,000 variables before reaching 400 sampled points. Independent commander4 sizing at 500 points: 17,449 vars / 43,751 clauses (55440), 17,127 / 42,941 (65520). Block8 fits 600, binary fits 800 in sample counts, with different learned-clause headroom. Projection equivalence has been tested; solver speed, learned proof size and UNSAT at scale remain unknown.
4. **P2 general manifest:** actual fixed-bundle SHA verification improved, but no general fresh proof pipeline and no complete original historical provenance or Batch1B clearance.
5. **P3 original Issue #4:** W97 QR/Jacobi/rank arithmetic is valid scoped evidence, not original projective/reciprocal mixed RHS5, all 48/all-k and actual-prime transfer proof. W97 stock rational rank execution actually skipped q>19; independent Bareiss through q43 fills the local test gap. The old historical Issue #3 requirements remain separate.

## Wave 98 priorities

- Bind an independently regenerated complete arithmetic instance to deterministic original and auxiliary variable IDs, exact coverage and AMO clauses, and proof acceptance. Integrate initialization repair and exact small truth-table regressions.
- Decouple native AMO CEGAR discovery from redundant quadratic DIMACS allocation; compare commander4, Block8 and binary on identical point sets and runtime budget. Keep exact projected equivalence and independent proof replay.
- Explore coupled forest overlap: strict deficit-plus-overlap certificate via exact tree DP may offer an independently replayable alternative before heavy SAT. No large-period certificate was produced here. The capacity-only test cannot exclude either large target: sums 21493/18480 and 4519/4095 exceed 1.
- Continue historical provenance and original H3 proof obligations separately.

[Full council](final_council.md), [replay commands](replay_council.md), [CDCL](cdcl_peer.md), [CNF binding](cnf_binding_peer.md), [CEGAR](cegar.md), [compact AMO](compact_council.md), [forest overlap](overlap_peer.md), [H3](h3_council.md), [manifest](manifest_council.md). Original [W97 input](https://drive.google.com/file/d/1zJk2tpNeZnuujvBPYSSnipMPKlTiQ5UK/view) preserved externally. Review artifacts only; no new global claim or external submission.
