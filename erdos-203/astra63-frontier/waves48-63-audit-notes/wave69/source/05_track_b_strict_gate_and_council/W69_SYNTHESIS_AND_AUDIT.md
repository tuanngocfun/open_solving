# Wave 69 Mega-Swarm Synthesis & Independent Audit (`b8a1bcd`)

- **Repository:** `https://github.com/tuanngocfun/open_solving`
- **Default branch (`erdos-203-binomial-hybrids`):** `b4437020f3761252f5f7538008176fa3496f2009` (untouched)
- **PR #2 (`review/waves48-63-audit-notes-20261227`):** anchored at `b8a1bcd` (`87` commits)
- **Verdict:** **PR #2 = HOLD**, **Issue #3 = OPEN**, **Issue #4 = OPEN**, **Erdős Problem #203 = OPEN**

## 1. Track A1–A2: Mod-$q^2$ $(4q-4)$-Line Arithmetic Realizability (`PMAX = 5,000,000`)

The Wave 68 geometric $(4q-4)$-line lift on $(\mathbb{Z}/q^2\mathbb{Z})^2$ ($2q-4$ depth-1 cylinders + $2q$ depth-2 lines $G_1: x + qby \equiv 0$, $G_2: x + y + qby \equiv 0 \pmod{q^2}$) is exact geometrically, but faces four independent **arithmetic obstructions** when attempting realization with real primes $p \mid 2^x + 3^y$:

1. **Origin-Fiber Residual Obstruction:** Across all $q \in \{5, 7, 11, 13, 17, 19\}$, $G_1 \cup G_2$ covers $2q - 1$ points of the origin fiber $q\mathbb{Z}^2 / q^2\mathbb{Z}^2$ (including $(0,0) \bmod q^2$), leaving exactly $(q-1)^2$ points in $q\mathbb{Z}^2 \setminus q^2\mathbb{Z}^2$ uncovered — i.e., fraction $(1 - 1/q)^2$ of $A_q = q\mathbb{Z}^2$ still requires deeper covering.
2. **Pure $q^2$-Power Obstruction ($a = L/q^2 = 1$):** $\gcd(2^q-1, 3^q-1) = \gcd(2^{q^2}-1, 3^{q^2}-1) = 1$ for $q \in \{5, 7, 13, 17, 19\}$, and $= 23$ for $q = 11$ (a single $j=1$ prime with $-1 \notin \langle 2, 3 \rangle$). **Zero** primes of exact order $q^2$ exist for any $q \in \{5, 7, 11, 13, 17, 19\}$.
3. **Real Prime Spectrum & Non-$q$ CRT Coupling (`PMAX = 5,000,000`):** Out of $348{,}511$ primes $p > 3$, $303{,}416$ ($87.06\%$) satisfy $-1 \in \langle 2, 3 \rangle$ (so $L = \mathrm{lcm}(\mathrm{ord}_p(2), \mathrm{ord}_p(3))$ is always even and every depth-2 prime carries an even non-$q$ cofactor $a = L/q^2 \ge 2$):

| $q$ | Depth-1 ($j=1$) | Depth-2 ($j \ge 2$) | $\min a$ (at $p$) | Median $a$ | Missing $G_1 / G_2$ tilts $\le 5\text{M}$ | Max Depth-2 $\sum 1/L$ |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 58,772 | 14,600 | 4 (`p=101`) | 75,058 | 0 / 0 | `0.018063603` |
| 7 | 42,518 | 7,118 | 4 (`p=197`) | 38,490 | 0 / 0 | `0.008927765` |
| 11 | 27,367 | 2,755 | 2 (`p=727`) | 15,562 | 0 / 0 | `0.000462737` |
| 13 | 23,208 | 1,925 | 2 (`p=4057`) | 11,412 | 0 / 0 | `0.000321246` |
| 17 | 17,767 | 1,130 | 10 (`p=72251`) | 6,280 | 1 (`G1 b=4`) / 0 | infeasible $\le 5\text{M}$ |
| 19 | 15,932 | 868 | 30 (`p=10831`) | 5,268 | 0 / 3 (`G2 b=1,8,11`) | infeasible $\le 5\text{M}$ |

4. **Severe Reciprocal-Order Density Deficit:** Even selecting the minimum-period real prime for each of the $2q$ sharp depth-2 tilts yields $\sum 1/L \le 0.0181$ ($q=5$) down to $0.00032$ ($q=13$), compared with the ideal geometric depth-2 density $2/q$ — a multi-order-of-magnitude deficit caused by the unavoidable non-$q$ CRT cofactor $a = L/q^2$.

## 2. Track A3–A4: Issue #4 P1 Fix (431 Covector Classes) & Portable 155/155 Primality Scope

- **Exact Covector Cross-Ratio Quotient (`verify_w69_covector_431_and_q2_lift.py`):** Replaces Wave 68's projective-slope `440` classes with **`431`** exact count/cross-ratio classes on all `511` tested pairs in `historical_cache_w66.json`, with distribution `{1: 362, 2: 63, 3: 1, 4: 5}`, harmonic stabilizer order `8`, `HS17`/`HS19` orbit size `12`, `O1(13)` orbit size `24`, and `10` residual $q \ge 11$ `W6_SURV` pairs $\to$ `5` covector classes.
- **Private Witnesses & Mod-$q^2$ Lift:** Verified `1,225/1,225` odd $(q, t)$ pairs ($5 \le q \le 101$, primal + dual) and all `64` mod-$q^2$ lift cases (`26,756,368` grid points, `33,224` origin-only escapes, exact $(q-1)^2$ per case).
- **Portable Primality & Scope Boundary (`verify_w69_primality_scope.py`):** Zero PARI/`gp` dependency. Verified `137/137` dual MR64 + `17/17` Pocklington (`97` recursive nodes) + `1` 173d ECPP (`23` links, terminal `2270707041304381`, `min_gap = 2268992688399492`) = **`155/155` PRIME**, with `7/7` composites and `4/4` pin/schema tampers rejected. Explicitly documents the scope boundary: `254/523` candidate `(row, q)` incidences in `h3_full_pinned.tsv` are absent from the root-bearing cache across `48/48` rows (including `3` absent row maxima for Rows `43`, `44`, `46`, all $< 2^{64}$ and verified prime by dual MR64).

## 3. Track B1–B4: Issue #3 P0 Fix, Exhaustive 191-Row S17 Audit, 40 NEW S18 Rows, & Strict Gates

- **Issue #3 P0 Fix (`replay_semantic_w69.py` & `test_replay_semantic_w69.py`):** Enforces exact stripped-GCD equality (`G_L_free == exact_g_free`) and exact `n_stripped` equality at `P_cutoff = 5,000,000`. Defeats `b8a1bcd`'s forged `G=1` at `L=2430234` (`exact_g_free = 55123030142539 = 5670547 * 9720937`, `n_stripped = 12`) plus `12` additional negative regressions (`13/13 PASS`), verifies genuine legacy `d1_7`, replays `250/250` pinned D1 rows (`78` exact GMP stripped including `64/64` `FREE_GT_1`), and validates `220/220` Stage B rows.
- **Exhaustive 191-Row S17 Audit (`verify_w69_s17_191_and_s18_40.py`):** Full GMP Stage B replay of all `191/191` rows of `s17_in95_100_sb_w64.tsv` confirms `191/191` `G_hex/bits/qS/closed=1` exact match (`max_exact_qTot = 10162793/10164960` at `L=10164960`), `72/191` exact 9-field match, and `119/191` strictly conservative `qR` over-bounds (`0` non-conservative, `22` distinct positive diffs; top: `1/1080` × 19, `1/1200` × 18, `1/405` × 13).
- **40 NEW S18 Rows `[20, 60)`:** Scratch-regenerated `s18_cnt_e.txt` matches SHA-256 `e3c4728f...893` (`877,656` lines, `8,690,536` bytes), `stage_b_s18_w67_strict --unit-test` passes `590/590`, and `40/40` new S18 rows (`360/360` non-timing fields, `L ∈ [10373220, 10428480]`) match restored `s18_in95_100_sb_w63.tsv`, raising cumulative verified S18 regeneration from `30/875` to **`70/875`**. The private `688`-period W62 queue remains strictly excluded.
- **Release Gate & Bijective ZIP (`run_w69_redteam_gate.py`, `check_archive_completeness_w69.py`):** AST `0/0/0` across all Python files, `0` bytecode, `0` path leaks (no self-exemption), zero-run-free mandatory live execution (`4/4` live verifiers), and `7/7` negative ZIP tamper rejections.
