# W96 canonical membership and census

**PASS on public membership; HOLD on general provenance/ordered-plan semantics.** The independent script `membership96.py` reconstructs unions from W67 selected S17/S18/S19 shards and actual W89–92 receipts, computes largest prime factors by trial division and regenerates the 22M public census using the checked-in independently developed W95 C++ linear sieve. It runs under `python -BO`. All **15/15** W96 typed digest pins match actual bytes independently reconstructed from the reviewed W95 tree. This includes the newly explicit inherited-152 pin and the three historical-wave public receipt sets. The checked-in canonical join passes W96 authentication.

- W67 selected shards: 183/182/192 unique disjoint IDs, 557 total.
- 85 + 45 + 22 + 8 = 160 certified IDs; all disjoint. 152 inherited + 8 Batch1A.
- 397 remaining = 53 earlier unverified claims + 344 outside those claims.
- 61 prior candidates separately ranked by largest prime factor, then period. Exact canonical ordering and batch sizes 8/12/4/37 reproduced; the 61-entry largest-prime list also independently matches.
- Fresh C++ census: 49,240 unique (L,p) pairs, every one of 557 periods represented; all listed orders divide both L and p−1, and satisfy both modular powers. SHA-256 `fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d`. W92 fold/batch bytes identical with eight rows and pin `631291e7bee16b1e83bbb9297ab4260a3e113746772d7c0976737b32c0ed96f9`.

## Remaining boundary

W96 membership actually binds all 11 input ID-list roles (the seven sets and four batches) by sorted-ID digest, type, count and uniqueness. This is meaningful progress over W95. But `largest_prime` is only checked for 61 sorted prime integers >=13, not recomputed from the associated periods or matched to the authoritative sequence. A format-valid but inaccurate list is accepted. Likewise, batch arrays bind *unordered memberships*, not the sequence of the ranked run plan; reversed ordering still passes. This is not a new false mathematical exclusion and does not invalidate exact membership of the eight reviewed rows, but the header's claim to authenticate largest prime metadata is overbroad. If downstream ranking is operationally significant, recompute it from the authenticated cohort and compare ordered arrays. The modern census SHA comparison is a comparison of the claimed string, not verification of raw census bytes by that module; our independent census recomputation verified actual bytes. Do not extend this limited proof to historical data.

The legacy 748 artifact remains unavailable and unsubtracted. No evidence of recovery of the original historical S17/S18/S19 raw shards, CNT_E, or complete historical intersection. No new excluded period, no Batch1B authorization or execution, no reason to close Issue #3. Maintain PR HOLD.

Replay: `python -BO membership96.py PATH_TO_WAVES PATH_TO_W96_INPUT`. Receipt `membership96.json`.
