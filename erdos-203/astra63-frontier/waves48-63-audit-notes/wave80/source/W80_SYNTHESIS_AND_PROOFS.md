# Wave 80 Super-Swarm Synthesis & Proof Dossier

**Target Repository:** `https://github.com/tuanngocfun/open_solving`  
**PR #2 HEAD (`review/waves48-63-audit-notes-20261227`):** `44bd926ac607c66503de672eedaa36e86324b3a2`  
**Default Branch (`erdos-203-binomial-hybrids`):** `b4437020f3761252f5f7538008176fa3496f2009` (untouched)  
**Governance State:** **PR #2 = HOLD**, **Issue #3 = OPEN**, **Issue #4 = OPEN**, **Erdős #203 = OPEN**, `no_private_queue_published: true`  
**Swarm Accounting:** `10` parallel Wave 80 subagents dispatched (`W80-01`–`W80-10`), `9` unified gate tracks (`T01`–`T09`) + `375/375` transitive SHA-256 pins (`T10`).

## 1. Analytic Hypergeometric ODE Centering & New `M_2(m)` (`v_2 != 0`) Reduction (`T01`)
- Independently reproduced Wave 79 Council's hypergeometric ODE centering proof (`a + b = c + d + 2`, `a, b >= 2`, `c, d >= 1`, `q > max(a, b, c, d)`, `m != 0, 1`) across all **61** canonical `beta = 11` shapes (`586` pairs, `526` legal roots) and **729** broad balanced shapes (`3,989` pairs, `3,447` legal roots): **`0` non-centered exceptions**.
- **New Wave 80 Analytic `M_2(m)` Reduction:** Applying first-order contiguous shifts and eliminating `K_0''` via the hypergeometric ODE expresses every entry of `M_2(m) mod K_0(m)` as `K_0'(m)` times an explicit rational function, clearing denominators to an exact `3 x 4` integer-polynomial matrix `N_2(a, b, c, d, m)`:
  - **Universal 1D kernel vector:** `v_ker(m) = [m*a*(a+1), -b*(b+1), (m-1)*c*(c-1), -m*(m-1)*d*(d-1)]^T` satisfies `M_2(m) * v_ker(m) === 0 (mod K_0(m))` identically on all `61 + 729 = 790` shapes.
  - **Universal cubic factorization of all four `3 x 3` maximal minors of `N_2`:** `det(N_2 \ {A}) = -2*m*(m-1)*P_2`, `det(N_2 \ {B}) = -2*(m-1)*P_2`, `det(N_2 \ {C}) = -2*m*P_2`, `det(N_2 \ {D}) = -2*m*P_2`, where
    `P_2(a,b,c,d,m) = (a-c)*(a-c-2)*m^3 + (-2*a^2-a*b+3*a*c+4*a-b*c-c^2-2*c)*m^2 + (-a*b-a*c-2*b^2+3*b*c+4*b-c^2-2*c)*m + (b-c)*(b-c-2)`.
  - **Exact `m = -1` theorem:** `P_2(a, b, c, d, -1) = -3*(a - b)*(d - c)`, analytically explaining why generic `m = -1` rank drops occur iff `a = b` or `c = d` (for `q != 3`).
  - Across all `790` shapes (`61` canonical + `729` broad), `gcd(K_0, P_2)` has **`0`** irreducible factors outside `{m, m + 1}`. For `q > max(a+1, b+1, c, d)`, `rank(M_2(m_0)) == 3 <=> P_2(a,b,c,d,m_0) != 0 (mod q)`.

## 2. Complete Exhaustive `M_2` Rank-Drop & `v_2 = 0, v_3 != 0` Closure Across All `61` Canonical Shapes (`T02`, `T03`)
- **`T02` (`M_2` Exhaustive):** All `61/61` `K_0_nt` are squarefree and irreducible and have generic full row rank `3`. At `m = -1`, exactly **`4`** canonical shapes have generic `M_2(-1)` rank drop: `(11,11,11,9)`, `(11,11,13,7)`, `(11,11,15,5)`, `(11,11,17,3)`. Exact resultant GCD (`56` distinct primes, `140` proper-prime incidences, max `368` bits) yields exactly **`75`** proper-prime `(shape, q, m)` rank-drop keys — an exact 1-to-1 match with `wave76/review/rank/m2-support-ledger.json` (`0` unseen, `0` missing; all `22/22` cover-bearing keys + both `q=17` special points accounted for).
- **`T03` (`v_2 = 0, v_3 != 0` Complete Closure):** Audited all `61/61` shapes (including all `13` no-outside-`K_0` shapes and all `6` `m = -1` factors; `67` irreducible `f | K_0`, `5` generic `M_3` rank drops, `57` non-unit proper residuals all certified factored including a `44`-digit composite on `(10,11,10,9)`). **All `5` generic rank drops and all `112` finite proper-prime roots (`102` nongeneric + `10` `a = 3`) are eliminated -> `v2zero_v3nonzero_survivors = 0`.**

## 3. AP Rigidity Bridge Boundary & `q = 17` Unrestricted Replacement (`T04`, `T05`)
- **`T04`:** Re-verified all `28/28` proper `(q, k)` base cases (`q <= 41`) + `q > 41` bound + `Z/(q^r)` 4-row certificates. On the bridge boundary (`q in {13, 17, 19}`, `k in {1..4}`), adding `1` or `2` duplicate-slot extras in `C'`/`D'` still yields `0` SAT across all `8` proper cases; adding `1` new residue in `C'` fails on `7/8` cases (only `(13, 4)` strict-SAT at `z_new in {6, 7}`). Pure-`C` projection replacement (`C' = [-10, 10], D' = []`, size `21 = |C|+|D|+1`) breaks rigidity at `+1` total element for every slope `m'`, including simultaneous multi-prime CRT witness `m = 220 mod 13^2 * 17^2`. `B1`–`B5` remain **OPEN**.
- **`T05`:** Re-verified `224/224` strict-`C` inconsistent (`mod289_strict_consistent = 0`) and `20/20` orbit extra-`C` bounds. Under unrestricted replacement vs `fixed_proj_lb`: **`8/20` strict drops** (`5/10` on `(9,11,15,3)` by `-1`; `3/10` on `(10,11,15,4)` by `-2`), **`9/20` ties** (including a genuine mixed-`C/D` witness `22 + 1 = 23` at `t = 5, m' = 97` on `(9,11,15,3)` orbit `9` beating both pure-`C` `24` and pure-`D` `24`), and `3/20` upper-only.

## 4. `M6` Superadditive Sharpening & `S19` Provenance Boundary (`T06`, `T07`)
- **`T06`:** Re-verified `w8: 771/772`, `w16: 860/863`, `w32: 1034/1046`, `6,144` rows of `capacity-1024.tsv`, and `13` boundary GCDs. A new exact **7-atom superadditive theorem** `(11, 17, 19, 23, 41, 43, 47)` sharpens `width-32` unfiltered to exact **`K >= 1,035`** (margin `241877/33153120` at `1034`, `0` full-cofactor defects), keeps `width-32` primitive at `1,046` (tighter margin `3793/622440` with `r = 5`), and pushes `width-64` (`cut = 123`) to **`K >= 1,372`** (unfiltered, vs `1,365`) and **`K >= 1,411`** (primitive, vs `1,408`).
- **`T07`:** Verified `85/85` public `S19` periods `[10668000, 10813680]`, `6,081` prime occurrences (`6,045` known + `36` residual), `2,633` distinct primes, `6,328` sum of exponents, worst `L = 10713780` `q_tot = 194447/194796 < 1`, `private_w62_688_accessed: false`, `issue_3: "OPEN"`, with explicit `provenance_boundary_ledger`.

## 5. Gate Hardening, Strict Cert Schema & `375/375` Transitive Pins (`T08`, `T09`, `T10`)
- **`T08` (`w80_gate_validator.py`):** Single shared validator enforcing `TRACK_CONTRACTS`, `EXPECTED_SCRIPTS`, and `validate_outer_dispatch_result`, rejecting **`79/79` negative mocks** (`31` structural + `23` semantic/contract + `11` contradictory outcomes + `14` outer-dispatch failures).
- **`T09`:** Verified `301/301` prior pins unchanged, `73/73` `wave79/review/SHA256SUMS.txt` exact match, `0` CRLF/CR/bytecode/private-queue leaks, and `90/90` primes (`100` Pocklington nodes) under a strict closed-key metadata schema rejecting **`24/24` schema-tampering tests**.
- **`T10`:** Pinned all **`375/375`** transitive files (`301` prior + `74` `wave79/review/*`, `2,123,507` bytes) at `44bd926ac607c66503de672eedaa36e86324b3a2`.
