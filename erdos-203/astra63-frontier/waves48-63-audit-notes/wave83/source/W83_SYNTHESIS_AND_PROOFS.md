# Erdős Problem #203 — Wave 83 Super-Swarm Synthesis, Proofs & Audit Report

- **Repository:** `tuanngocfun/open_solving`
- **Base PR #2 HEAD (`review/waves48-63-audit-notes-20261227`):** `035e23d5e6073bad03737d4460c7500e370c69a0` (`035e23d`, including Wave 82 Council 17 commits / 87 files)
- **Default branch (`erdos-203-binomial-hybrids`):** `b4437020f3761252f5f7538008176fa3496f2009` (untouched)
- **Governance:** PR #2 = **HOLD** | Issue #3 = **OPEN** | Issue #4 = **OPEN** | Erdős #203 = **OPEN** | Private W62 `688`-period queue = **excluded** (`no_private_queue_published: true`, `private_w62_688_accessed: false`)
- **Execution footprint:** `10` parallel Wave 83 subagents (`W83-01`–`W83-10`), `9/9` unified gate tracks (`121/121` checks PASS), `152/152` T08 negative mocks rejected, `17/17` external preflight archive/dispatch negative controls rejected, `664/664` transitive SHA-256 pins verified, AST `0/0/0` (`0` float literals, `0` `ast.Assert`, `0` `ast.Div`), `0` CRLF, `0` bare CR, `0` `__pycache__`, `python3 -B -O`.

---

## 1. Direction 1 — Public GE100 Batch-10 Full GMP GCD & Disjoint CRT Overlap (`T01`)

Wave 82 Council (`wave82/review/VERDICT.md`, `council/NEXT_PRIORITIES.md`) verified the `3`-ID Wave 82 GE100 pilot (`S17: 10057320`, `S18: 10515600`, `S19: 10932480`) and asked to scale the full GMP `gcd(3^e - 2^e, 3^{e'} - 2^{e'})` + residual-tail + disjoint-matching CRT upper bound across the remaining `554` public GE100 IDs without extrapolating.

- **Pilot Re-Verification (`3/3` exact):**
  - `S17 10057320`: `R = 1`, exact disjoint-matching CRT bound `1393033849/1470883050 < 1`.
  - `S18 10515600`: residual `24536401 * 140208001` (orders `350520, 701040`), tail `1/233680`, exact bound `3578409217/3785616000 < 1`.
  - `S19 10932480`: `R = 1`, exact bound `5821937/6149520 < 1`.
- **Known-Only (`p <= 22M`) Ranking Screen (`554` remaining public GE100 IDs):**
  - **`306 / 554`** remaining public GE100 IDs already have a strictly `< 1` known-only disjoint-matching CRT upper bound before residual tails (exact rational arithmetic).
- **Batch-10 Full GMP GCD + Residual Certification (`10 / 10` NEWLY EXCLUDED, `0` failures, `0` unfactored residuals):**
  1. `S18 10467600`: `R = 1`, exact bound `592594357/628056000 < 1`
  2. `S18 10608840`: `R = 1`, exact bound `1102163459/1166972400 < 1`
  3. `S19 10701900`: `R = 1`, exact bound `9103157881/9631710000 < 1`
  4. `S18 10443840`: `R = 1`, exact bound `1303623539/1378586880 < 1`
  5. `S18 10632600`: `R = 1`, exact bound `1329163339/1403503200 < 1`
  6. `S19 10930920`: 1 deterministic-MR proven residual prime `32544331` (`e_p = 248430`, `v = 1`), tail `1/248430`, exact bound `1242345677/1311710400 < 1`
  7. `S17 10292040`: `R = 1`, exact bound `19307484667/20378239200 < 1`
  8. `S18 10455984`: `R = 1`, exact bound `713297141/752830848 < 1`
  9. `S17 10260000`: 1 deterministic-MR proven residual prime `22515001` (`e_p = 142500`, `v = 1`), tail `1/142500`, exact bound `116675009/123120000 < 1`
  10. `S17 10167300`: `R = 1`, exact bound `1734600793/1830114000 < 1`
- **Cumulative Public GE100 Status:** **`13 / 557`** rigorously excluded (`3` Wave 82 pilots + `10` Wave 83 Batch-10), **`544 / 557`** remain open (no extrapolation).

---

## 2. Direction 2 — Cover `(8, 11, 13, 4)` `q = 17` Wrap Fix, All-Depth Unimodular Proof & Arithmetic Prime/CRT Bridge (`T02`, `T03`)

Wave 82 Council (`wave82/review/cover/AUDIT.md`) flagged a real boundary error in Wave 82's `q = 17` classification (where `(-4, -5)` and `(4, 5)` have sums `±9 ≡ ∓8 (mod 17) ∈ C`) and requested (a) an exact fix for `q = 17`, (b) an all-depth unimodular proof for `q >= 17, r >= 2`, and (c) an actual prime-label / CRT bridge analysis.

### 2.1 Exact `q = 17` Wrap Fix & All-Depth Unimodular Theorem (`T02`, `18/18` checks)
- **Corrected Modular Partition:**
  - For **`q = 17`**: `(-4, -5)` and `(4, 5)` wrap into `C`, giving **`60` C-only / `14` D-only / `14` both -> `74` mandatory equations and `16` forcing rectangles** (strictly separated from `q in {19, 23, 29}`, which have **`60` C-only / `16` D-only / `12` both -> `76` mandatory equations and `22` forcing rectangles**).
  - Corrected 74-row omission test at `q = 17`: `0 / 833` single-row/pair omissions yield consistency; unique 4-D hitting set confirmed.
- **Exact Integer Unimodular Proof (`q >= 17, r >= 2, m ≡ -1 mod q, m != -1 mod q^r`):**
  - On the `32` fixed-singleton `(A, B, C)` variables, the linear system admits `29` unit pivots (`±1`) with free labels `(B_5, C_3, C_4)` (`det = -1`) and a direct `29 x 29` minor with `det = +1`.
  - This proves over `Z` (hence over `Z / q^r Z` for every prime `q >= 17` and every depth `r >= 2`) that at least `16` D-slots (multiplicities `3, 5, 5, 3`) and `29` output slots are forced under fixed singleton `(A, B, C)`.
  - Concrete sharpness verified across **`90 / 90`** prime-power instances (`5` primes `q in {17, 19, 23, 29, 31}`, depths `r in {2, 3, 4}`).

### 2.2 Witnessed Covers, CRT Boundary & Actual Prime-Slope Census (`T03`, `12/12` checks)
- **Witnessed Local Cover Ledger:** Directly verified all `9` witnessed local covers across distinct ledgers (`(8, 11, 13, 4)` + `4` specialization-root covers + `4` W4/W6 exception covers = `8` distinct finite keys, `0` uncovered residues).
- **CRT Boundary Across All 6 Pairs from `{17, 19, 23, 29}`:**
  - Diagonal embedding is `88 / 88` valid for every pair.
  - Naive Cartesian product fails on **`1,800 / 7,744`** pairs whenever `q = 17` participates and **`1,920 / 7,744`** pairs among `{19, 23, 29}`, matching `|C1||D2| + |D1||C2|` (`((-4, -4), (-4, -3))` fails both predicates).
- **Actual Prime-Slope Census (`p <= 200,000`, `q in {13, 17, 19, 23}`):**
  - Every projective slope in `P^1(F_q)` (`14/14`, `18/18`, `20/20`, `24/24`) — including `m = -1`, `m = +1`, and every witnessed finite-cover slope — is realized by actual primes (`q = 13: 99`, `q = 17: 65`, `q = 19: 58`, `q = 23: 40` primes with `m = -1`).
  - **Honest Mathematical Boundary:** Local projective slope congruences alone are **not** obstructed by prime distribution; the global simultaneous prime-offset assignment problem (`1 / e_p` vs `1 / q`) remains open.

---

## 3. Direction 3 — Provenance / Issue #3 Audit, Zero-Regression & Detail-Reconciled Unified Gate (`T04`–`T09`)

- **`T04` (`78` roots & `8` exceptions, `15/15` checks):** W4 Bezout `785 -> 302` bits (`56` strata, `116` Bezout, `201` incidences, `106` primes, `118 = 42 + 76`, `110 + 8 = 118`, dedup `8/8` subset of `176`). Explicitly separated ledgers: `78` roots = **`74` eliminated / `4` genuine local covers (incl. 2 rank-2 `44/44` witnesses) / `0` undecided** + `2` zero-`v_2` singular subbranches at `W8`; `8` W4/W6 exceptions = **`4` eliminated (`W12`) / `4` genuine local covers / `0` undecided**.
- **`T05` (`M6 2,136` & AP regression, `15/15` checks):** M6 (`6,144` rows, `128/128` fresh `q = 13`): `width-64` `1,412 / 1,424 / 1,503`; `width-128` `2,132 / 2,135 / 2,136` (exact deficit `38921423/13676562900` at `2,135`). AP `2,040 / 92 / 0`, `q = 17` `224/224` & `20 = 8 + 9 + 3` (`tie_fixed_lb_orbits = 9`), two-residue `15,564 / 1,102 / 18`, `164` analytic `22`-slot covers.
- **`T06` (Canonical `M_3`/`M_2` regression, `13/13` checks):** Canonical `v_2 = 0, v_3 != 0` (`0` survivors, `92` primes, `117` nodes), `77`-bit `M_2` cubic (`75` keys, `4` rank-2), char-0 `62/63` generic rank-3 (`v_2 != 0` scoped, sole survivor `(8, 11, 13, 4), m = -1`, `88/88`).
- **`T07` (Provenance & Issue #3 boundary, `21/21` checks):** `S19` `85/85` numerical replacement closure (`6,081 = 6,045 + 36`, `2,633` primes); `GE100` `557/557` (`49,240` occurrences), explicitly reconciling **`distinct_prime_order_pairs = 10,157`** AND **`distinct_order_values_e = 9,169`** (resolving Wave 82 Council's count distinction). Explicitly separated unresolved historical provenance: `85` S19 originals missing, `678` S18 delta rows unresolved, `554` GE100 outside W82 pilot (`544` outside W83 Batch-10). `3,647` tracked git files scanned, `0` private queue files.
- **`T08` (Hardened validator self-test, `9/9` checks, `152/152` negative mocks):** Closes every Wave 82 Council `GATE_REVIEW.md` interface gap via detail-level record reconciliation (T01 pilot+batch10 arrays, T02 `q=17` vs `q>=19` separation & unimodular proof, T04 separated witness lists, T05 `tie_fixed_lb_orbits = 9`, T07 `10,157` vs `9,169`, outer dispatch `errors == []` & `total_checks_passed` sum check).
- **`T09` (Certs & Wave 82 manifests, `6/6` checks):** Strict cert schema (`90/90` primes, `100` nodes, `24/24` tamper tests), `wave82/source/SHA256SUMS.txt` (`14/14`), `wave82/review/SHA256SUMS.txt` (`71/71` + manifest = `72`), governance & hygiene `0/0/0`.
- **Transitive Pin Chain:** **`664 / 664`** SHA-256 pins verified at `035e23d` (`577` prior + `15` `wave82/source/` + `72` `wave82/review/`).
