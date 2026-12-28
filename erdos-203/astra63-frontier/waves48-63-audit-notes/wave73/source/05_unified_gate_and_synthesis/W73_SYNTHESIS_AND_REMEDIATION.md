# Erdős Problem #203 — Wave 73 Mega-Swarm Synthesis & Audit Remediation

- **Repository:** `https://github.com/tuanngocfun/open_solving`
- **Default branch (`erdos-203-binomial-hybrids`):** `b4437020f3761252f5f7538008176fa3496f2009` (untouched)
- **PR #2 (`review/waves48-63-audit-notes-20261227`):** `327c643a78b4ab858b620848adef8b23682fc62a` (`142` commits, **HOLD**)
- **Issue / Problem Status:** Issue `#3` **OPEN**, Issue `#4` **OPEN**, Erdős Problem `#203` **OPEN**
- **Privacy Guardrail:** `no_private_queue_published: true` (private `688`-period W62 queue excluded)
- **Swarm Orchestration (Honest Count):** `10` parallel Wave 73 subagents (runtime cap: `10` parallel subagents per turn) + `Self` orchestration, merge, verification, and unified gate build.

## 1. Issue #4 Full 48-Row H3 Support Ledger (`215 -> 0` Missing Incidences)
Using the pinned Wave 65 generator `wave65/review/derived-h3/certify_beta11_h3_all_minors.py` (SHA-256 `69e502a9421bd3ee49f93fc7ab90af40e154787abad5921e55d15cc5145569cd`), all `48` rows of `h3_full_pinned.tsv` have been reconstructed and independently verified:
- **Coverage:** `48/48` rows, `366/366` `factor_inputs` with exact products and maximal valuations, **`523/523` incidences** (`269/269` root-bearing + `254/254` zero-admissible-root; **`0` remaining unenumerated**).
- **Historical Root Match & Independent Completeness:** `511/511` admissible roots match `historical_cache_w66.json` exactly. Independent polynomial verification over `F_p` via `gcd(f(m), m^p - m)` confirms `0` identically zero polynomials and `449` excluded-slope roots (`{0, 1, -1}`) across `318` incidences, proving all `254` zero-admissible-root incidences are exhaustively verified.
- **Primality Across All 48 Rows:** `170` distinct prime moduli (`155` root-bearing + `15` zero-root-only, comprising the `3` previously noted absent maxima on rows `43, 44, 46` plus `12` newly surfaced zero-root-only primes). `152/152` primes `< 2^64` pass deterministic 7-base Miller–Rabin; `18/18` primes `>= 2^64` match the exact `18` already-certified maxima (`17` Wave 65 recursive Pocklington certificates + `1` Wave 66/67 strict ECPP certificate for Row 23's 173-digit prime); **`0` uncertified primes**.
- **Scope Caveat:** This closes provenance reconstruction, factor-support enumeration, root completeness, and primality for all 48 rows. Underlying algebraic necessary-support and global cofactor compatibility lemmas remain separate mathematical work, so Issue `#4` remains **OPEN**.

## 2. Exact Projective Log-Normal (`|H| == r`) & Mixed-Depth Cofactor Peeling (`P = 50,000,000`)
Over all `75,249` depth-2 `G1 ∪ G2` hits (`<= 50M`), upgrading Wave 72's count-only cofactor peeling to exact projective log-normal multiplicity (`|H| == r` parallel normals mod `r`) strictly sharpens survival and completely eliminates `q=13`:
- **`q=5`:** `48,510 -> 7,381` (count, 3 rds) `-> 7,202` (exact `|H|==r`, 4 rds; `-179`, charge `0.474345799`).
- **`q=7`:** `17,536 -> 1,779` (count, 4 rds) `-> 1,774` (exact `|H|==r`, 4 rds; `-5`, charge `0.346428665`).
- **`q=11`:** `4,407 -> 224` (count, 6 rds) `-> 142` (exact `|H|==r`, 7 rds; `-82` / `-36.6%`, charge `0.065609629`).
- **`q=13`:** `2,682 -> 83` (count, 6 rds) `-> 0` (exact `|H|==r`, 10 rds; **COMPLETELY ELIMINATED**, charge `0.570705857 -> 0`).
- **`q=17`:** `1,263 -> 0` (5 rds); **`q=19`:** `851 -> 0` (4 rds).
- **Jamison / Brouwer–Schrijver Diagnostic:** Flags `13` (`q=5`), `9` (`q=7`), and `2` (`q=11`) additional peelable groups (`|H| < 2r - 1` with `max_mult < r`) for future geometric peeling.
- **Mixed-Depth Pools B (`A + d1`) & C (`A + d1 + d0`) Resurrection Result:** Including depth-1 (`q || e_p`) and depth-0 (`q nmid e_p`) primes decisively resurrects `G1 ∪ G2` primes across all six `q` (`q=5: 7,202 -> 16,394 -> 21,582`; `q=7: 1,774 -> 6,246 -> 8,714`; `q=11: 142 -> 1,844 -> 2,613`; `q=13: 0 -> 1,105 -> 1,619`; `q=17: 0 -> 546 -> 834`; `q=19: 0 -> 395 -> 597`) via two mechanisms: small-`r` multiplicity restoration (`r < 10,000`, zero restoration at `r >= 10,000`) and ceiling-raising immunity (`v_r(L)` increases). Surviving `d1` charge alone exceeds `2.0` (`2.06–2.74`), proving that mixed-depth elimination requires coupling peeling with escape-set/intercept constraints (`d1` primes with `c_p == 0 mod q` hit all `q^2` points of `O_q`).

## 3. 192-Order Exact GCD Certificate & Wave 72 Audit Remediations
- **Live 192-Order Certificate Replay:** `verify_low_order.py` + `low_order_certificate.json` pass LIVE (`192/192` exact GCD factorizations).
- **Cutoff-Free Bounds (`B_{2q}`, `K_min_dual`):** `q=5: 10/13, 52`; `q=7: 7/9, 108`; `q=11: 22/25, 250`; **`q=13: 54443/58233, 679 -> 680`** (strict `+1` cutoff-free gain via minimal-cover case split on `p=15887, k=47`); `q=17: 551/616, 669`; `q=19: 38/41, 738`.
- **CRT Component Factorization (`q=11` ANY_D2):** Naive union bound `169/165 > 1` fails, while CRT components `[[2,6,10,12,12]]` (`14/15`) and `[[11]]` (`1/11`) prove uncovered `>= 2/33 > 0`.
- **Wave 72 Council Audit Defects Remediated (100%):**
  1. `q=5` `odd_floor_1e9` corrected from `91,828,777` (ceil) to `91,828,776` (true floor); both floor and ceil stored and range-verified.
  2. Separated `K=1` Farkas dual gap (`0.951407543–0.996038883`) from `K=inf` all-hits Farkas dual lower floor (`0.828287445–0.992922164`) and separated `K=1` (`311, 879, 2923, 9933, 12026, 14772`) vs `K=inf` (`799, 1398, 3400, 14261, 13000, 15721`) order cutoffs.
  3. Adopted abstract square coordinates `(U, W) = (u, u + v)` for `E`.
  4. Hardened archive verification with manifest row uniqueness, regular-file/symlink/POSIX path-safety checks, 64-hex digest validation, fixed CRLF tamper test with rebuilt manifest, and `13/13` specific-error-code negative tamper tests.
  5. Enforced honest mode separation in `run_w73_unified_gate.py` (`executed` / `passed` / `skipped`; never prints `N/N PASS` on partial run).
