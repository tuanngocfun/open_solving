# Final independent finite-replay scope

The independent computation was deliberately stopped at the audit budget (exit 130). The last observed successful check count is **87/191 S17 and 10/40 S18 = 97/231 distinct direct full-power GMP calculations, zero mismatches**. This replaces the earlier checkpoint count, not a claim that the unfinished 134 cases were executed.

- All 18,838 divisor bins were independently regenerated and matched the archived census.
- 191/191 historical S17 summary identities were verified; 72 exact, 119 strictly conservative, zero negative. Maximum 10162793/10164960.
- 40/40 S18 selected [20,60) targets and all 360 non-timing fields match the historical shard. Maximum 10364239/10384920.
- The 70/875 cumulative source regeneration remains 60/187 in95 and 10/688 delta. 805 remaining in source replay, not all public. This count is not the 97 independently executed checks above.
- No private queue was published.

The independent script is included with its earlier actual output in this directory. Finish the rest of direct replay before claiming exhaustive independent GMP. The structural Stage B verifier remains insufficient for mathematical closure. Final reviewer vote: HOLD PR #2, Issue #3 OPEN.
