# Wave 64 finite-period audit

**Partial PASS, issue #3 remains open.** All new numerical results concern finite pure periodic covers only, not arbitrary hybrid or nonperiodic constructions.

- 18/18 restored input hashes, byte counts, and line counts match. All 7,500/7,500 restored chunk rows match Wave63. Seven historical tables are duplicate-free.
- Independent reconstruction checks all 52,500 cumulative residual-pool rows against the 65,145 pinned W60 rows, preserving all 45,000 earlier rows. New 3,750 per half have exactly matching input, output and cumulative-delta IDs. 12,645 residual pool rows remain (4,531 and 8,114). The cumulative count is not the fraction of an entire million-period interval. New GT1 factorizations 510/510 (221+289), 530 prime factors, exact order and bound tests pass conditional on stored full stripped GCD and certified anchor rule. Worst new bounds 67970270375507/79800000000000 and 349068136608829/399000000000000, both strictly below 1.
- All 191 S17 high-margin IDs match the pinned target set and are disjoint from regular and GE100. The reported 999,443 of one million leaves 557 GE100. Stage B data for 191+200 rows independently reproduce exact qS and conservative residual caps from pinned census and stored G; all qTot below 1. S20 200/200 qR matches exactly, maximum 10433069/11006820.
- S20 333,333 partition: 304,490 Stage A, 22,092 C0, 200 Stage B reported closed; 6,551 unresolved = 181 GE100 + 194 IN95 + 6,176 Stage B. Independent integer multiples-convolution over all 333,333 periods from pinned 914,181 nonzero order counts and 1,696,184 cap records reproduces GE100/IN95/survivor identities and all Stage A exclusions; all 256 log lower-bound table entries verified. This does not independently regenerate the entire prime census, cap construction or C0 stage.
- Four newly selected exact GMP replays, L=2,372,568 and 2,822,724 (D1), L=10,164,960 and 11,006,820 (D2), match the stored GCD; D1 stripped-count and D2 qS comparisons also match. Samples do not prove equality at other L.

## Remaining gates

The restored files cure a large portion of the old missing-data problem, but the shipped replay only tests 15 hard-coded W63 sample periods. For D1 it discards qS and does not reproduce known sum, anchor saving, and complete upper bound. S18 raw shard files remain absent (s18_sb_w63_c0..8.tsv and s18_in95_100_sb_w63_c0..1.tsv). The order-count tables are not per-period certificates.

Reproduced gate failures: the original manifest function accepts empty/comment-only and malformed rows, and duplicate entries; the caller does not check the count. The original TSV loaders silently allow duplicate L overwrite. The new independent w64_gate_review.py enforces an exact pinned inner manifest, paths, bytes, lines, duplicate-resistant L identities and 8 regression tests (PASS). A separate reviewer independently ran 15 negative fixtures (PASS with their stricter gate). This mitigates structural risk but does not establish the complete GCD replay.

Before closure: integrate fail-closed gate into actual replay, remove hard-coded temporary CLI paths, reconstruct prior census and missing shards, verify exact GCD/stripping and complete per-period upper bounds for each promoted result. Record full coverage and unresolved IDs. Keep issue #3 open.
