# Wave 77 Super-Swarm Synthesis and Proofs

**Target Repo:** `https://github.com/tuanngocfun/open_solving`  
**PR #2 (`review/waves48-63-audit-notes-20261227`):** `ef8dc04d0bee3723553c899443fb08095dca5121` (`HOLD`)  
**Default Branch (`erdos-203-binomial-hybrids`):** `b4437020f3761252f5f7538008176fa3496f2009` (`UNTOUCHED`)  
**Open Status:** Issues `#3` & `#4` = **OPEN**, Erdős Problem `#203` = **OPEN**, private W62 `688`-period queue excluded (`no_private_queue_published: true`).  
**Execution:** 10/10 parallel specialist tracks (`W77-01`–`W77-10`), AST `0/0/0` (`0` float literals, `0` `ast.Assert`, `0` `ast.Div`), `0` bytecode, `0` CRLF, `0` bare CR, `140/140` transitive SHA-256 pins at clean `ef8dc04`.

---

## 1. Key New Mathematical Results

### A. All `8/8` Open Higher-Nullity `M_2` Keys Classified (`T01`)
- Re-verified `10/10` `LOCAL_COVER` keys (`245` normalized covers).
- Exhaustively classified all `8` previously `HOLD_HIGHER_NULLITY` keys: **`0/8` eliminated; `8/8` are live `LOCAL_COVER` configurations totaling `437` normalized local covers** (`(4,11,7,6) q=17 m=9`: 32; `(4,11,8,5) q=19 m=2`: 36; `(6,11,8,7) q=19 m=2`: 36; `(8,11,12,5) q=23 m=2`: 33; `(9,11,15,3) q=17 m=12`: 120; `(10,11,12,7) q=23 m=2`: 44; `(10,11,13,6) q=17 m=9`: 32; `(10,11,15,4) q=17 m=4`: 104).
- Generic `m = -1` across `61` canonical shapes: `6` generic `K_0 = 0`, of which **`4` have generic `M_2` rank `<= 2`** (`(11,11,17,3)`, `(11,11,15,5)`, `(11,11,13,7)`, `(11,11,11,9)`). Non-generic `m = -1` at proper `q > max`: `4` `K_0 = 0` incidences, `0` `M_2` rank drops.

### B. `H3` `v_2 = 0` Closure (`w <= 8`) & `41/45` Large Residuals Factored (`T02`)
- Verified `20/20` ordinary-polynomial `v_2 = 0` branches across `10` proper `K_0 = 0` points eliminated by `w <= 8` (closing the `5 W6_SURV` rows `13, 21, 24, 26, 39` in this finite scope).
- Completely factored **`41/45` large residual support integers** (`82` distinct primes up to `166` bits, max residual `371` bits). Only `4/45` remain partially factored — each is an exact square `u^2` of a composite `u` (rows `37`: `101b`, `40`: `164b`, `45`: `109b`, `47`: `106b`).

### C. Repaired `M6` Maximal Cofactors (`7, 11, 47`) & Width-512 `Gp:prime` Tail Bounds (`T03`)
- Enforcing exact maximal prime-power cofactor multiplicities (`7, 11, 47`, zero double-counting) at `q=13, w=8, K=769` **reverses** the Wave 76 relaxed inequality:
  - `keep_all_merged` (`8x77 + 46x94`): **`457060349/38795680`** (margin `8487811/38795680`, gaining `62/3685` over unmerged).
  - `global_opt_allow_drop` (`6x70`, `keep42=1, keep47=0, n66=0`): **`899209/75040`** (margin `1271/75040`).
  - Both lie strictly below `naive_double` (`82350643493/6866835360`) and `old_relaxed` (`465312669/38795680`).
- Pure depth `>= 2` `G1/G2` cutoff-free `Gp:prime` bounds extended to **`width-512`** (exact rational margins at `K-1`, zero new huge factorizations):

| `q` | `t` | `w=256` (Council repro) | **`w=512` (New W77)** | `w=512` `prim>1` / `cap` |
|---:|---:|---:|---:|---:|
| `5` | `13` | `930` | **`1,740`** | `94 / 101` |
| `7` | `18` | `1,499` | **`2,828`** | `96 / 104` |
| `11` | `25` | `2,720` | **`5,145`** | `73 / 78` |
| `13` | `59` | `3,572` | **`6,428`** | `71 / 79` |
| `17` | `42` | `4,684` | **`8,658`** | `68 / 75` |
| `19` | `41` | `5,283` | **`9,789`** | `75 / 82` |

### D. Mod-`q^2` Extra-Lift Landscape & Projection-Relaxed Theorem (`T04`, `T05`)
- Re-verified `q=13, m=2` fixed-projection `min_extra = 4` (`0/560`).
- Proved **strict LB `>= 3`** for all **`42/42` dilation orbits** of `q=17, m=9` & `q=19, m=10` (`546` covers).
- Proved `min_extra = 4` is **not universal**: new `245` split-cover reps lift mod `q^2` with **`1` extra** (`q=17, m=5 -> m'=192 mod 289`; `q=23, m=2 -> m'=117 mod 529`) or **`2` extras** (`q=13, m=7 -> m'=85 mod 169`; `q=13, m=3 -> m'=42 mod 169`).
- **New `q=13, m=2` projection-relaxed theorem (`T05`):** even allowing `1, 2, or 3` new projected residue classes in `C_comp U D_comp` (while retaining base `A, B, C, D`), **`0/3,654` multisets (`154,749` DFS nodes) are feasible for `extra_n <= 3`** — adding `s >= 1` new projected residues incurs `+s/13` projection-slice cost with `0` mod-`169` savings. All **`B1–B5`** remain **`OPEN`**.

---

## 2. Issue #3, `D1`, Census & True Fail-Closed JSON Gate (`T06–T10`)

- **`T06` (`D1` `250/250` Zero-Saving Audit):** `248/250` close with `saving = 0` (worst `259783/270200` at `L=2431800`) and `2/250` close via unavoidable `p=5, p=7` `1/24` overlap (`6/144` on `(Z/12)^2`). **Prose discrepancy flagged in `issue3/REVIEW.md` line 31:** worst overall bound is **`109019/110520` (`L=2431440`)**, strictly larger than `2393351/2433600` (`L=2433600`) by `736561/249038400`.
- **`T07` (Issue #3 Provenance):** `22/22` public artifact pins verified; live direct replay of **`3/3` public samples (`S17/S18/S19`, `420` bins) PASS**. `ISSUE_3 = OPEN` (`678` S18 delta targets, `GE100`: `182` S18 / `183` S17 / `192` S19, `S19 in95 gap 85`).
- **`T08` (Strict Census):** Deterministic SHA-256-pinned C++ source (`a5f6614c...`), `12/12` parser rejects, `60/66` W74 (`780` ints), toy-5000 `66/66`, pinned 50M raw `66/66` (`858/858` ints).
- **`T09` (True Fail-Closed Structured-JSON Gate):** Zero substring `PASS` checks; parses `stdout` only, rejects duplicate JSON keys/lines, missing keys, wrong track ID, `skipped != []`, `errors != []`, nonzero exit, missing `--run-d1-gmp`/`--run-50m`. **`20/20` negative mock-failure cases rejected**, `9/9` positive controls accepted.
- **`T10` (Transitive Pins):** **`140/140`** SHA-256 pins verified at clean `ef8dc04` (`64` prior + `76` `wave76/review/*`), `CRLF=0, bareCR=0`.

---

## 3. Guardrails
This package does **not** claim a global proof of Erdős Problem #203. **PR #2 remains `HOLD`**, **Issues `#3` & `#4` remain `OPEN`**, default branch `b443702` is untouched, and no private `688`-period queue is included.
