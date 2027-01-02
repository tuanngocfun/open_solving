# Wave 71 Mega-Swarm Synthesis & Release Status

Anchor: `tuanngocfun/open_solving`, PR #2 (`review/waves48-63-audit-notes-20261227`) HEAD `f1303f07fcd3b967989dbe1926183c5eedd9d985` (112 commits). Default branch `b443702` untouched.
Private `688`-period W62 queue: **NOT touched, NOT materialized, NOT published**.
Governance: **PR #2 HOLD | Issues #3 & #4 OPEN | Erdős Problem #203 OPEN**.

## Closed Wave 70 Council Reproducibility Blockers
1. **D1 Locked (zero math rewrite):** `run_w71_d1_locked.py` hard-locks `P_cutoff == 5_000_000` (non-5M override rejected), pins all 5 SHA-256 digests (`corrected`, `old`, `raw`, `known`, `independent_d1_full.py`), and executes full **250/250 exact GMP** (`186 FREE_EQ_1 + 64 FREE_GT_1`, worst `796123552721/1000000000000` at `L=2433600`, `L=2430234 -> 5/2430234`, `35.22s`).
2. **Primality Checker Source Pinning:** `run_w71_strict_primality_and_geometry.py` pins **6/6 SHA-256 hashes** (4 data + `verify_ecpp_strict_w67.py` `b891a90c...` + `verify_max_primes.py` `4ffe600f...`) **before import**; live run confirms `155/155 PRIME`, `431` covector classes, `1,225/1,225` primal+dual witnesses, `64` mod-`q^2` lifts (`26,756,368` pts, `33,224` escapes), `9/9` ECPP neg, `1/1` dup Pocklington reject.
3. **S18 Fresh Producer Replay (127/127) + LF Normalization + Fixed Sampler:** Freshly regenerated ALL **127/127** new public `in95` S18 rows `[60, 187)` across 3 parallel shards (`[60,100)`, `[100,145)`, `[145,187)`), merged with pure LF (`0` CRLF), exact **`1,143/1,143`** non-timing fields matched W63 ref. Cumulative public union **`187/187`** (`1,683/1,683` fields, `0` mismatches). Fixed `endpoint_preserving_stratified` sampler reserves `[10428660, 10547460, 10665600]` before filling remaining slots. Expanded direct `libgmp` Stage B audit verified **12/12 S18 exact + 6/6 S17 (4 exact, 2 conservative, 0 non-conservative)** across `2,143` divisor bins.
4. **Mandatory Archive Gate:** `run_w71_unified_gate.py --release --zip-path <zip>` enforces AST `0/0/0`, `0` bytecode, selected-token scan, **byte-for-byte disk-vs-ZIP bijection**, `N/N` manifest checksums, and **7/7 negative ZIP tamper tests**.
5. **Issue #4 Support & 50M Census:** Forensically decomposed `523` vs `269` (`254` non-root-bearing; `3` absent maxima verified MR64 prime; `251` unenumerated in pinned TSV/JSON). Extended general-m scan to `50,000,000` (`3,001,132` primes `> 3`, `388,513` odd-order) found witnesses for both tilts missing below 5M (`q=17 G1 b=13` at `p=6,386,323`; `q=19 G2 b=18` at odd-order `p=5,544,239`).

## Explicit Remaining Open Scope (Why HOLD Remains)
- `678` S18 delta targets remain outside the approved public `in95` queue (private `688` queue not published).
- `251` of `254` non-root-bearing bad-prime incidences in Issue #4 lack enumerated values in pinned TSV/JSON.
- Global arithmetic compatibility lemmas (CRT shift coupling, cofactor lifts, odd-`e_p` admissibility) remain OPEN; no global solution/impossibility claim is made.
