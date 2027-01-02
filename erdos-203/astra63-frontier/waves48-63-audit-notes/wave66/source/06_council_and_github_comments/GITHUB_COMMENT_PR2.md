### Wave 66 Mega-Swarm Update (Evidence-Complete Package, Synced to `38c36fe`)

We have completed **Wave 66** across Issue #4, Issue #3, and all three research directions, strictly following the `38c36fe` `VERDICT.md` evidence-completeness standard: **every count, certificate, test suite, and log below is physically packaged and SHA-256 verified** in `erdos203_wave66_mega_swarm_complete.zip`.

| Track | Wave 65 (`38c36fe`) | Wave 66 Verified & Packaged |
|---|---|---|
| **H3 Max-Prime Primality ($\ge 2^{64}$)** | `17/18` Pocklington (`173d` Row 23 pending) | **`18/18` (100%)** — Row 23 `173d` prime deterministically certified via 23-step Atkin–Morain ECPP (PARI/GP `primecertisvalid=1` + pure-Python verifier `258 ms`, `4/4` mutation tests rejected) |
| **Non-`RK1` `LIVE_*` (`32` cases)** | `32` open | **`27/32` ELIMINATED** on `v2 != 0` (`W4:1, W8:4, W10:8, W12:12, W16:1, W18:1`; `LIVE_W4_FREE 6/6`, `LIVE_LOW_RK3 2/2`, `LIVE_LOW_RK4 19/22`); `19/32 MONOMIAL_ONLY` on `v2 = 0` |
| **511-Pair `det(M1)` & `172 LIVE_LOW_RK1`** | Unaudited boundary | **`14` newly flagged `a%q==0`/`b%q==0` boundary pairs** (incl. **7** previously `W4_ELIM`/`W6_ELIM`); `127/172` `W4_ELIM` under `h1=0` bypass; `1/172` eliminated at W2 under `h1!=0` |
| **Issue #3 Unified Replay & S18 Regen** | Separate checkers; 11 S18 shards missing | `replay_finite_certificate_w66.py` (`AST 0/0/0`): **`20/20` adversarial tests PASS** (incl. all 3 `38c36fe` S17 mutations) + **`18/18` stratified naive full-GMP PASS**. S18 exact union (`875 = 688 + 187`, `333,333` disjoint partition) + portable `stage_b_s18_regen.cpp` (`590/590` unit tests, `0/180` math-field mismatches on 20-row regen slice) |
| **Dir 1 `2M..2.5M` (14-col)** | `27,500 / 32,031` (`85.85%`) | **`+250` physically packaged** (`186 FREE_EQ_1 + 64 GT1_FACTORED`, `0 HOLD`, **`64/64` naive full-GMP PASS**) -> **`27,750 / 32,031` (`86.63%`, `4,281` rem)** |
| **Dir 2 `S20` Stage B `[100, 200)`** | `326,882 / 333,333` (`98.0647%`) | **`+100` closed & verified** (`0` open, `0` `CNT_E` mismatches, `5/5` naive full-GMP exact matches) -> **`326,982 / 333,333` (`98.0947%`, `6,351` rem)** |
| **Dir 3 Symbolic `beta = 21` + Step 4** | `beta <= 20`: `1,584/1,584`; `31,017` `v2=0` checks | **`beta = 21`: `271/271` PASS** -> **`1,855/1,855` (`beta <= 21`)**; `v2=0` rank **`43,253`** (`+12,236`); standalone `verify_all_k_step4_k2_to_6.py` `5/5` PASS (`AST 0/0/0`) |

**Council Decision:** **HOLD** (keep PR #2 unmerged into `b443702`, keep Issues #3 and #4 OPEN). Erdős Problem #203 remains **OPEN**.
