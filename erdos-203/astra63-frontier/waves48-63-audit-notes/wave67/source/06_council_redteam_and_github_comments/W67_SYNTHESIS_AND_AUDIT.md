# Wave 67 Mega-Swarm — Foundational Soundness & H3 10-Candidate Classification (`ff87291` -> Wave 67)

**Repository:** `https://github.com/tuanngocfun/open_solving`  
**Base Commit:** PR #2 (`review/waves48-63-audit-notes-20261227`) @ `ff8729152f2726d63f3c2c8f11883721ecc629a4` (`52` commits; default branch `erdos-203-binomial-hybrids` untouched at `b443702`)  
**Erdős Problem #203 Status:** **OPEN**  
**Repository Governance Verdict:** **HOLD** (PR #2 remains draft/unmerged; Issue #3 and Issue #4 remain `OPEN` until external W64 archive provenance and non-maximum bad-prime certificates are resolved)

---

## Executive Summary of Wave 67 Foundational Fixes

Following the Wave 66 independent audit (`ff87291`), Wave 67 deliberately halted volume chasing and focused 100% on closing every foundational P0 soundness defect across Issue #4, Issue #3, and Direction 3:

1. **Issue #4 — Complete Exact Reciprocal-Moment Classification of All 10 Residual `K0 = 0` Candidates (511-Pair Census):**
   - Replaced the withdrawn active-slot A/B truncation with the exact complete-homogeneous reciprocal recurrence ($h_w = -\sum_{j=1}^n e_j h_{w-j} \pmod q$ for $A, B$; $C, D$ zero above $c, d$), enumerating **both nonzero square classes** of $v_2$ (leading nonzero coordinate in $\{1, g\}$ for least QNR $g \bmod q$) **plus** the entire $v_2 = 0$ branch, with early $\mathbb{F}_q$ split-root pruning at $w \in \{a,b,c,d\}$.
   - **Mandatory Positive Control:** Row 4 `(4,11,7,6) q=13 m=2` retains the exact `O1(13)` witness (`44/44` points covered, $A_6 = 7 \neq 0$, `6` normalized covers = `1` dilation orbit of size `6`).
   - **5/10 ELIMINATED (0 covers):**
     - All 4 historical `W4/W6_ELIM` pairs survive re-audit as **ELIMINATED** under exact reciprocal moments (both square classes + $v_2=0$): Row 1 `(4,11,10,3) q=73 m=33`, Row 3 `(4,11,8,5) q=2111 m=357`, Row 4 `(4,11,7,6) q=71 m=61`, Row 21 `(8,11,14,3) q=17 m=15`.
     - **NEW Elimination:** Row 21 `(8,11,14,3) q=17 m=9` (previously `LIVE_W4_FREE`) is **ELIMINATED** (all branches pruned by $w=8$ via early split-root pruning).
   - **5/10 SURVIVE (Local Sharp-Grid Covers — `552` Directly Verified Normalized Covers):**
     - Row 4 `(4,11,7,6) q=13 m=2`: **6** covers (`1` orbit `[6]`).
     - Row 13 `(6,11,9,6) q=17 m=9`: **120** covers (`10` orbits: `5×8, 5×16`).
     - Row 24 `(8,11,11,6) q=17 m=9`: **120** covers (`10` orbits: `5×8, 5×16`).
     - Row 26 `(8,11,9,8) q=19 m=10`: **153** covers (`11` orbits: `5×9, 6×18`).
     - Row 39 `(10,11,11,8) q=19 m=10`: **153** covers (`11` orbits: `5×9, 6×18`).
     - *Structural observation:* All 4 newly classified surviving families satisfy $m = (q+1)/2 \equiv 2^{-1} \pmod q$. Every single one of the `552` covers passed direct $A \times B \subseteq \{x+y \in C \lor x+my \in D\}$ verification. These are **local sharp-grid covers**, not a global counterexample to Erdős #203.
   - **`v2 = 0` Branch Audit:** Proved & verified **0 surviving covers** across all 10 candidates on $v_2 = 0$ ($w_0 \ge 3$ and monomial states).

2. **Issue #4 — Hardened Left-to-Right Strict ECPP Verifier & Fail-Closed Cache Guard:**
   - `verify_ecpp_strict_w67.py` fixes the equal-$x$ mixed-CRT-sign defect (`gcd(y1+y2, N)` check + `y1 == y2` check + strict left-to-right double-and-add). Passes 23/23 links on `p173_ecpp_cert.json` (terminal `2270707041304381 < 2^64`) and **9/9** regression & mutation checks (3 CRT/scalar regressions on `N=35` + 6 `ff87291` mutations).
   - `fail_closed_cache_loader_w67.py` enforces 64-char SHA-256 pinning and exact 48 rows / 511 pairs (5/5 negative cases rejected, including pinned empty JSON).

3. **Issue #3 — Semantic Replay Engine & Hardened C++ Producers:**
   - `replay_semantic_w67.py` + `test_replay_semantic_w67.py` defeat **100% of `ff87291`'s `replay_gate_countermodels.py`** (`20/20 PASS`): exact GMP full/stripped GCD **equality** (rejects forged `G=1` and `G=5`), exact `1/e_p` joint-order D1 weight (rejects `1/5` at `L=4`, verifies `250/250` D1 rows match `ff87291` with worst bound `796123552721/1000000000000` at `L=2433600`), exact Stage B `qS/qR/nz/tcap/qTot` recomputation, and strict header/CLI/duplicate/bound guards. Real stratified replay passes `8/8` across 4 tracks (`D1_W66_14col`, `S18_regen_in95`, `S18_regen_w63delta`, `S20_W66_100_200`).
   - Hardened C++ producers (`stage_b_s18_w67.cpp`, `stage_b_s20_w67.cpp`, `gl_bypass_v4_w67.cpp`): `3/3` compile cleanly (`0` warnings), `590/590` S18 unit tests PASS, `16/16` negative tests exit code `2` with zero output file created.

4. **Direction 3 Alignment:**
   - `check_step4_exact.py`: **10/10 PASS** (both even and odd balanced families `k=2..6`, pole identity verified at `m=1`).
   - Symbolic `beta <= 21` (`1,855/1,855`) remains unaffected by the H3 active-slot bug because it already uses the exact reciprocal recurrence.
