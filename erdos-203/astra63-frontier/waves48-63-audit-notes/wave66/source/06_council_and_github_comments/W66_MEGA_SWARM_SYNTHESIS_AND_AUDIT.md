# Wave 66 Mega-Swarm Synthesis & Evidence-Complete Audit (Erdős Problem #203)

**Repository:** `https://github.com/tuanngocfun/open_solving`  
**Default Branch (Untouched):** `erdos-203-binomial-hybrids` @ `b4437020f3761252f5f7538008176fa3496f2009` (`b443702`)  
**PR #2 Baseline:** `review/waves48-63-audit-notes-20261227` @ `38c36fe83bc414636f77de9612183aafaccb2662` (`38c36fe`, 35 commits)  
**Council Decision:** **HOLD** (keep PR #2 unmerged into `b443702`, keep Issues #3 and #4 OPEN)  
**Problem Status:** **Erdős Problem #203 remains OPEN.** All finite periodic cover exclusions (Directions 1–2) and local $\mathbb{F}_q^2/\mathbb{Q}(m)$ exclusions (Direction 3) are scoped partial results.

---

## 1. Zero-Unbundled-Claims Guarantee (Fixing Wave 65's Packaging Defect)

In `38c36fe` `VERDICT.md`, independent audit correctly rejected Wave 65's unbundled D1 625-row claim and missing standalone test suites. **Wave 66 enforces a strict evidence-complete rule:** every single number, theorem check, mutation suite, and certificate reported in this synthesis corresponds to a physically packaged, runnable script, `.tsv`/`.json` certificate, and execution `.log` inside `erdos203_wave66_mega_swarm_complete.zip`, verified by `sha256sum -c SHA256SUMS.txt`.

---

## 2. Executive Scorecard (Wave 66 Physically Packaged Advances)

| Track | Scope | Wave 65 (`38c36fe`) Baseline | Wave 66 Physically Verified Result | Package Folder |
|---|---|---|---|---|
| **Issue #4 — Max Prime Primality** | Distinct max bad primes $\ge 2^{64}$ (48 H3 rows) | `17 / 18` Pocklington (`173d` Row 23 pending) | **`18 / 18` (100%) DETERMINISTICALLY PROVED** via 23-step Atkin–Morain ECPP (PARI/GP `primecertisvalid == 1` + pure-Python stdlib verifier `258 ms`, base prime `2270707041304381 < 2^64`, `4/4` mutation tests rejected) | `01_issue4_live_and_primality/` |
| **Issue #4 — 32 Non-`RK1`, Non-`W6_SURV` `LIVE_*`** | `2 LIVE_Q_ZERO + 2 LIVE_LOW_RK3 + 6 LIVE_W4_FREE + 22 LIVE_LOW_RK4` | `32` open | **`v2 != 0`: `27 / 32` ELIMINATED** (`W4:1, W8:4, W10:8, W12:12, W16:1, W18:1`; `LIVE_W4_FREE 6/6`, `LIVE_LOW_RK3 2/2`, `LIVE_LOW_RK4 19/22`, `LIVE_Q_ZERO 0/2`). **`v2 = 0` (to W12): `19/32 MONOMIAL_ONLY`**, `10/32 SURV_NONZERO` (char-$q$ Frobenius at $q\in\{5,7\}$), `3/32 CAP` | `01_issue4_live_and_primality/` |
| **Issue #4 — 511-Pair `det(M1)` & `172 LIVE_LOW_RK1` Audit** | All `511` `(row, q, m)` pairs | `172 LIVE_LOW_RK1` unpartitioned; `a,b mod q` boundary unchecked | **`339/511` `det(M1)!=0`** (`325` `a,b` units + **`14` newly flagged `a%q==0` or `b%q==0` boundary cases**, incl. **7** previously `W4_ELIM`/`W6_ELIM`!). **`172 LIVE_LOW_RK1`**: `h1=0` bypass closes `127/172` at `W4_ELIM`; projective `h1!=0` W2 closes `1/172` (Row 28 `q=5 m=3`), `144` survive W2, `27` `AB_DIV_Q` | `01_issue4_live_and_primality/` |
| **Issue #3 — Unified Hardened Replay & Adversarial Suite** | Unified fail-closed gate + S17 `38c36fe` guards + D1 + naive GMP | Separate scripts; S17 mutations fixed in `38c36fe` | `replay_finite_certificate_w66.py` (AST `0/0/0`): **`20/20` adversarial & mutation tests PASS** (incl. all 3 `38c36fe` S17 mutations) + **`18/18` stratified naive full-GMP replay PASS** across all 6 tracks | `02_issue3_replay_and_s18/` |
| **Issue #3 — S18 11 Missing Raw Shards** | Exact provenance & deterministic regeneration | `11` raw shards missing (`875` rows) | Exact union proved: **`688` W63 delta (`== s18_sb_remaining_w62.txt`) + `187` `s18_in95_100.txt` = `875` rows**, pairwise disjoint (`329,601 + 3,363 + 187 + 182 = 333,333`). Portable `stage_b_s18_regen.cpp`: **`590/590` unit tests PASS**, 20-row deterministic regen slice (`10 in95 + 10 W63 delta`) -> **`0/180` math-field mismatches (100% exact match)** | `02_issue3_replay_and_s18/` |
| **Direction 1 — `2M..2.5M` 14-Column Batch** | Next `250` remaining periods (`L ∈ [2,430,234 .. 2,434,104]`) | `27,500 / 32,031` (`85.85%`, `4,531` rem) | **`+250` closed & physically packaged** (`186 CLOSED_FREE_EQ_1 + 64 CLOSED_GT1_FACTORED`, `0 HOLD`, `0` duplicates, worst bound `796123552721/1000000000000 < 1`, **`64/64` `FREE_GT_1` verified by naive full-GMP**) -> **`27,750 / 32,031` (`86.63%`, `4,281` rem)** | `03_dir1_2m_2p5m_14col/` |
| **Direction 2 — `S20` Stage B `[100, 200)`** | Next `100` remaining S20 Stage B periods | `326,882 / 333,333` (`98.0647%`, `6,451` rem) | **`+100` closed & verified** (`100/100` closed, `0` open, `0` `CNT_E` mismatches, `0` overlaps, worst `qTot = 10252499/11019600`, `5/5` direct naive full-GMP exact matches) -> **`326,982 / 333,333` (`98.0947%`, `6,351` rem: `181 GE100 + 194 in95 + 5,976 SB`)** | `04_dir2_s20_100_200/` |
| **Direction 3 — Symbolic `beta = 21` + `v2=0` Rank + Step 4 `k=2..6`** | `beta = 21` (`271` tuples) + `v2=0` rank + standalone Step 4 | `beta <= 20`: `1,584/1,584`; `31,017` `v2=0` rank checks; Step 4 unbundled | **`beta = 21`: `271/271` PASS** (`263` at `w=4`, `8` at `w∈{6,8,10,12}`, `0` survivors, AST `0/0/0`) -> **`1,855 / 1,855` (`beta <= 21`)**. **`v2=0` rank:** `+12,236` (`6,118` × 2 witnesses) -> **`43,253`**. **Standalone Step 4 `k=2..6`:** `5/5` PASS up to `(3,25,13,13)` at `w=14` (AST `0/0/0`) | `05_dir3_beta21_and_step4/` |

---

## 3. Why Council Decision Remains HOLD

1. **Issue #4 (`LIVE_*` + Boundary Audit):** Although max-prime primality is now **18/18 (100%)** and **27/32** non-`RK1` cases close on `v2 != 0`, the remaining open items are:
   - `172 LIVE_LOW_RK1` cases where `h1 != 0` projective elimination beyond W2 is still required (`144` survive W2, `27` have `a%q==0` or `b%q==0`).
   - **14 newly discovered boundary cases** where `det(M1(c,d)) != 0` yet `a%q==0` or `b%q==0` (including **7** pairs previously marked `W4_ELIM`/`W6_ELIM`), requiring explicit `h1_a`/`h1_b` normalization audit before claiming full characteristic-$q$ closure.
   - `5` remaining non-`RK1` `v2 != 0` cases (`2 LIVE_Q_ZERO` surviving W18 + `3 LIVE_LOW_RK4` hitting cap at `q=17`) and `10` char-$q$ Frobenius `v2 = 0` families at `q ∈ {5, 7}`.
2. **Issue #3 (Finite Certificates):** Unified fail-closed replay (`20/20` adversarial + `18/18` naive GMP) and deterministic S18 regeneration (`0/180` mismatches on 20-row slice) are now proven, and D1 `2M..2.5M` now ships `+250` physically packaged 14-column rows (`27,750 / 32,031`). However, full 875-row S18 shard regeneration (est. ~8 min on 8 cores) or formal scope-narrowing for the 11 missing original shard boundaries is still needed before closing Issue #3.
3. **Repository Hygiene:** Default branch `b443702` remains untouched; PR #2 stays in review (`HOLD`).
