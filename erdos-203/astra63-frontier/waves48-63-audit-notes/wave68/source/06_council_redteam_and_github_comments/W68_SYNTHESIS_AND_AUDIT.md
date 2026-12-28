# Wave 68 Mega-Swarm Synthesis & Independent Audit (`d31125f`)

- **Repository:** `tuanngocfun/open_solving` | **PR #2 HEAD audited:** `d31125f` (`72` commits) | **Default branch:** `b443702` (untouched)
- **Status:** **PR #2 = HOLD** | **Issue #3 = OPEN** | **Issue #4 = OPEN** | **Erdős Problem #203 = OPEN**

## Track A — Theoretical Priority: Global Arithmetic Lifting Obstructions of the $m = 1/2$ Family, Symmetry, & 100% Primality

1. **Depth-1 Essential-Cell Obstruction (Half-Slope Family $m = 1/2 \pmod q$):**
   - Verified across all `24` odd primes $q \in [5, 101]$ (`542` $(q,t)$ pairs, `512,798` $A \times B$ incidences): $\operatorname{ord}_q(1/2) = \operatorname{ord}_q(2)$ (`24/24`), harmonic cross-ratio orbit $\{2^{-1}, 2, -1\}$ (`24/24`), zero-sum centering and $K_0 \equiv 0 \pmod q$ for both primal and dual (`542/542`), $\det M_1 \not\equiv 0 \pmod q$ (`542/542`), and $v_2$ never identically zero (`v2_all_zero = 0`).
   - **Global Lifting Obstruction Theorem:** Every centered representative covers $(0,0)$ with exact multiplicity `2` (`542/542`) and exhaustively covers every point of $\mathbb{F}_q^2$ with multiplicity in `[1, 4]` (`142/142` for $q \le 47$). Thus a pure depth-1 prime realization ($v_q(e_p) = 1$) leaves **zero** escaped points mod $q$ and **cannot** make an odd algebraic cell $A_q = q\mathbb{Z}^2$ essential. Global lifting requires higher-depth primes ($v_q(e_p) \ge 2$) or zero-slack full-plane coverage by `2q - 2` distinct primes.
   - **Exact H3 $\beta = 11$ Matching:** Across $q \in [5, 101]$, there are **exactly 4 ordered matches** — `(q=17, t=5)` primal Row 24 / dual Row 13 and `(q=19, t=5)` primal Row 39 / dual Row 26 — plus `21` unordered full-line-count matches with Row 47 `(11,11,11,9)` for all odd primes $q \ge 13$ at $t=5$.
2. **Full Symmetry Group $\mathbb{F}_q^* \rtimes S_4$ & `O1(13)` Separation:**
   - Even though $m = 2 \mapsto 1/2 \pmod{13}$ under $\sigma_{AB}$, **`O1(13)` is strictly outside the $m = 1/2$ half-slope family**: $S_4$ preserves the unordered multiset of forbidden-line complement sizes (`{4, 6, 7, 11}` for `O1(13)` — 4 distinct sizes, vs `{6, 8, 11, 11}` at $q=17$ and `{8, 10, 11, 11}` at $q=19$ — repeated size `2(s-t)`).
   - Under the full $S_4$ action on `(A^c, B^c, C, D)`, the `511` pairs in `historical_cache_w66.json` quotient to `440` equivalence classes.
3. **Multiplicative-Subgroup, Additive, & Multi-Prime CRT Obstructions:**
   - **0 / 552** surviving local covers have any of $A, B, C, D$ stabilized by a subgroup $H \le \mathbb{F}_q^*$ of order $|H| \ge 3$; on the $m=1/2$ family ($q \le 47, t > 1$), only **1** sporadic hit occurs: `(q=17, t=6, C)` (`C \setminus \{0\}` stabilized by $H_4$).
   - Additive energy $E(A, B)$ stays near uniform baseline (`E_17_t5 = 512` vs `7744/17`; `E_19_t5 = 728` vs `12100/19`).
   - **Multi-Prime CRT Obstructions:** Naive CRT product at $M = 323 = 17 \cdot 19, m = 162, t = 5$ leaves **`2,956 / 9,680` (`30.54%`)** grid points uncovered (matching exact formula `52*34 + 22*54 = 2956`), while a genuine mod-`323` half-slope cover `(314, 11, 11, 312)` collapses to full residue projections `(17, 11, 11, 17)` mod `17` and `(19, 11, 11, 19)` mod `19`.
4. **100% Deterministic Primality Certification of All 155 Distinct Moduli:**
   - All **`155 / 155`** distinct moduli `q` in the pinned 48-row / 511-pair H3 census are deterministically proved prime: **`137 / 137`** with $q < 2^{64}$ via Sinclair's 7-base deterministic Miller-Rabin (`107` non-maximal + `30` row maxima, largest non-maximal `18017231524189227271`), **`0` non-maximal moduli $\ge 2^{64}$**, and **`18 / 18`** row maxima $\ge 2^{64}$ via PARI/GP APR-CL (`isprime(q, 2)`) + pinned `p173_ecpp_cert.json` (`d9170151...b7b65e`).

## Track B — Issue #3 Provenance, Pinned Semantic Replay, Cache Consumer & C++ Producers

1. **Unified Fail-Closed Pinned Semantic Replay (`replay_semantic_w68.py`):**
   - Defeats **100%** of all 5 new `d31125f` countermodels (composite `1105 = 5*13*17` in `gt1_factors`, unpinned `known_sum_ceil`/`saving` zeroing, legacy `d1_7` / `d1_14` status mismatch, unsampled malformed row via 100% row preflight, duplicated `--track` names/paths) + prior `ff87291` suite (**`19/19 PASS`**).
   - Unified 5-track replay (`D1_W66_STRICT`, `S19_RESTORED_IN95`, `S18_REGEN_IN95`, `S18_REGEN_W63D`, `S20_W66_B2`): **`476/476` preflight PASS, `10/476` stratified exact GMP PASS**.
   - **New Issue #3 Finding on Restored `S17` Shard (`s17_in95_100_sb_w64.tsv`):** `191/191` structural preflight PASS, **but `L = 10328400` fails strict `qR` equality by exactly `+1/1200`** (`exact qR = 1/3442800` vs `claimed qR = 287/344280`) because the historical Wave 64 script left `e = 1200` unstripped (conservative over-bound, does not invalidate closure, but fails exact equality replay).
2. **Integrated H3 Cache Consumer & Strict C++ Producers:**
   - `h3_cache_consumer_w68.py` validates the real 6-field schema `[row, [a,b,c,d], q, m, status, dets]` (`48` rows / `511` pairs / `218` live; `K0==0`: `61` total, `47` hist-live) and rejects **`19/19`** negative fixtures fail-closed.
   - All 3 strict C++ producers compile with **0 warnings**, pass **`590/590`** S18 unit tests, and pass **`46/46`** malformed negative tests (`rc=2`, no output file).
3. **W64 Provenance & S18 Regeneration Breakthrough:**
   - `33/33` restored W64 files in `d31125f` pass SHA-256 verification (`359` external members remain).
   - Independently regenerated **`s18_cnt_e.txt` from scratch** matching **`877,656` lines / `8,690,536` bytes / SHA-256 `e3c4728f680416e5a9ec5d8d2f86466c1454c7d14204075ea24778c4e789e893` byte-for-byte** (eliminating the need to vendor 35 MB of `cnt_e` files in Git!).
   - Regenerated a **NEW 10-row S18 batch** (`indices [10, 20)` of restored `s18_in95_100.txt` in `6.3s` wall, `0.634s/L`), matching restored `s18_in95_100_sb_w63.tsv` on **`10/10` rows and `90/90` non-timing fields** — raising cumulative independently regenerated S18 rows to **`30/875`** (`845` remaining; ~9–12 min on 2 threads once `s18_sb_remaining_w62.txt` is vendored).
