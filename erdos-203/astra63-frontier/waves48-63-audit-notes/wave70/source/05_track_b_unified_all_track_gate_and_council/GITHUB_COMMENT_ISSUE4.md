### Wave 70 Update on Issue #4 (Strict W65/W67 Primality Consolidation + Real Primal/Dual Witnesses)

**Status:** Remains **OPEN** pending commit of Wave 70 consolidated verifiers into PR #2 and all-support candidate factorization / global geometry completeness.

1. **Zero-Regression Strict Primality Consolidation (`run_w70_strict_primality_and_geometry.py`):**
   - Pins ALL 4 upstream inputs by SHA-256 (`historical_cache_w66.json`, `h3_full_pinned.tsv`, `max_primes.json`, `p173_ecpp_cert.json`) and rejects duplicate JSON keys.
   - Directly imports upstream `verify_ecpp_strict_w67.py` and `verify_max_primes.py` without re-implementing `ec_add` or Pocklington:
     - `137/137` dual MR64 + `17/17` strict W65 Pocklington (`97` recursive nodes) + `1` strict W67 23-link ECPP (terminal `2270707041304381`) = **`155/155` root-bearing tested moduli PRIME**.
     - `9/9` W67 ECPP checks PASS (including mixed-CRT `ec_add_strict((0,1),(0,6),1,35)` rejection and 6 `ff87291` mutations).
     - `1/1` W65 duplicate-factor Pocklington rejection (`[2, 2, 2]` duplicated on `79453006938284727109`).
     - Real non-tautological negative tests: `6/6` `< 2^64` composite rejections separated cleanly from `1/1` `>= 2^64` MR64 domain refusal, plus `2/2` real pin/schema validator rejections.
2. **Independent Covector BFS & Real Primal/Dual Origin Witnesses:**
   - Independent adjacent-$S_4$ BFS confirms **`431` count/cross-ratio classes** (`{1: 362, 2: 63, 3: 1, 4: 5}`) and `10` historical `W6_SURV` ($q \ge 11$) $\to$ `5` classes (explicitly distinguished from W67 `K0=0` count and geometric elimination).
   - Both **real primal** and **real dual** origin-line private witnesses verified on all `1,225/1,225` odd $(q, t)$ pairs ($5 \le q \le 101$), plus `64`-case mod-$q^2$ geometric lift (`26,756,368` grid points, `33,224` origin-only escapes).
   - Scope count-difference ledger explicitly preserved: `523` historical `bad_prime_count` vs `269` cached `(row, q)` incidences = `254` count difference across `48/48` rows (`3` absent row maxima verified prime by dual MR64).
