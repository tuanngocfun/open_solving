### Wave 67 Update on Issue #4 (H3 Exact Reciprocal Moments, ECPP Strict Verifier & Cache Guard) — Remains **OPEN**

1. **Complete Exact Reciprocal-Moment Classification of All 10 Residual `K0 = 0` Candidates (`ff87291` 511-Pair Table):**
   - `solve_h3_reciprocal_all10_w67.py` (AST `0/0/0`, exact reciprocal recurrence for $A, B$, zero cutoff for $C, D$, both odd-$q$ square classes of $v_2 \neq 0$ + full $v_2 = 0$ audit, early $\mathbb{F}_q$ split-root pruning):
     - **Control PASS:** Row 4 `(4,11,7,6) q=13 m=2` retains `O1(13)` (`44/44` points, $A_6 = 7 \neq 0$, `6` normalized covers = `1` dilation orbit `[6]`).
     - **5/10 ELIMINATED (0 covers):** Row 1 `(4,11,10,3) q=73 m=33`, Row 3 `(4,11,8,5) q=2111 m=357`, Row 4 `(4,11,7,6) q=71 m=61`, Row 21 `(8,11,14,3) q=17 m=15`, and **NEW** Row 21 `(8,11,14,3) q=17 m=9` (pruned to `0` by $w=8$).
     - **5/10 SURVIVE (Local Sharp-Grid Covers — `552` directly verified normalized covers):**
       - Row 4 `(4,11,7,6) q=13 m=2`: `6` covers (`1` orbit `[6]`)
       - Row 13 `(6,11,9,6) q=17 m=9`: `120` covers (`10` orbits: `5×8, 5×16`)
       - Row 24 `(8,11,11,6) q=17 m=9`: `120` covers (`10` orbits: `5×8, 5×16`)
       - Row 26 `(8,11,9,8) q=19 m=10`: `153` covers (`11` orbits: `5×9, 6×18`)
       - Row 39 `(10,11,11,8) q=19 m=10`: `153` covers (`11` orbits: `5×9, 6×18`)
     - **`v2 = 0` Branch:** `0` surviving covers on all `10/10` candidates.

2. **ECPP Mixed-CRT-Sign Fix & Fail-Closed Cache Guard:**
   - `verify_ecpp_strict_w67.py` (LTR double-and-add + strict affine CRT checks on `x2-x1`, `y1+y2`, `2*y1`) passes `23/23` links (`terminal=2270707041304381`) and `9/9` regressions/mutations (including `N=35` mixed-CRT-sign `ec_add((0,1),(0,6),1,35)` and `ec_mul(130,(1,2),0,35)`).
   - `fail_closed_cache_loader_w67.py` enforces 64-char SHA-256 pinning and exact 48 rows / 511 pairs (`5/5` negative cases rejected).

3. **Why Issue #4 Remains OPEN:**
   - The 4 surviving `m = (q+1)/2` local sharp-grid cover families at `q=17, 19` need formal documentation/analysis in the H3 ledger, and non-maximum candidate primes outside the 18/18 certified set remain uncertified. **Erdős Problem #203 remains OPEN.**
