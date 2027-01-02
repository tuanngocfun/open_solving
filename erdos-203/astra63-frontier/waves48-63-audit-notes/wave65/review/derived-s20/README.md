# Independent Wave65 Stage B S20 audit

The 100 submitted rows exactly match the first 100 IDs of the pinned Wave64 remaining queue. They are disjoint from the previous 200 Stage B rows and GE100/in95 sets. Independent exact-rational recomputation of every qS, qR, total, nonzero residual-order count and total residual prime cap agrees, conditional on the stored G being complete. Each stored G divides both corresponding powers minus one. The independently regenerated p≤22,000,000 joint-order census has 914,181 nonzero entries and no mismatches.

Worst qTot = 5187515/5505192 at L=11010384, strictly below 1. Total residual cap counts: 56 zero, 34 one, 10 two. Finite interval closed total 326882/333333; 6451 total remain (181 GE100 + 194 in95 + 6076 Stage B).

The Wave65 Stage B C++ source is byte-identical to the historical Wave64 producer (SHA256 bba7fa5db28611a4f63ac55e62698c11493c1bd20e5da5acb644286e3b2d2a34). It is not a standalone strict certificate gate: verify input paths, queue index and expected row count independently. In particular malformed/truncated input can become a shortened queue and a missing input files yields an empty queue; unchecked output stream can hide write failure.

Reproduction (use extracted archive paths, current working directory arbitrary):

```sh
python3 -B -O independent.py W64/wave_64/w64_s5 W65/04_dir2_s20_stage_b_w65/s20_sb_w65_batch1_100.tsv
g++ -O3 census.cpp -o census
./census W64/wave_64/w64_s5/s20_cnt_e.txt
g++ -O3 direct.cpp -lgmpxx -lgmp -o direct
./direct 11009952 11010384 11012580 11015136 11015160
```

The direct GMP program computes the full gcd without splitting, for selected periods. Its outputs must be compared against TSV G_hex. This audit does not solve the remaining intervals or discharge Issue #3 and does not imply a result beyond the fixed finite-period family.

A second direct GMP method, using full exact powers instead of modular exponentiation, was actually run:
```sh
g++ -O3 direct_fullpow.cpp -lgmpxx -lgmp -o direct_fullpow
./direct_fullpow 11010384
```
It matched the complete stored G at the worst bound row, 687 bits (see direct_one.tsv).

A fresh execution of the shipped producer regenerated the complete CNT_E census (mismatches=0, 100-target queue selected). The 100-row gcd replay exceeded the shared review time budget without a 50-row checkpoint and was interrupted (exit 130); it is **not** a completed rerun. A separate direct modular-power attempt was also interrupted before output; only the direct full-power single-row check above completed. The independent verifier and census were completed under separate processes.

## Coordinating audit update

The separate full producer replay run by the finite-ledger reviewer completed all 100 rows, zero open, after 399.242 s. The coordinating audit compared all 100 records with the supplied TSV: all mathematical fields, including G_hex, match exactly; only dt_ms differs (100 timing fields). See producer_replay_complete.log and producer_replay_complete.tsv. The partial log from the other run remains as historical evidence. This replay does not replace the complete independent stripped-GCD replay of earlier waves.
