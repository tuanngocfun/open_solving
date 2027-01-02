### Wave 67 Foundational Soundness Update (Anchored at `ff87291`) — **HOLD**

Following the Wave 66 independent audit (`ff87291`), Wave 67 paused all volume expansion and focused exclusively on fixing the foundational P0 soundness defects across Issue #4, Issue #3, and Direction 3:

| Area | Wave 67 Verified Result | Status |
|---|---|---|
| **H3 Reciprocal Moments (All 10 `K0=0` Candidates)** | `10/10` fully classified under exact reciprocal recurrence (`both square classes + v2=0`, early $\mathbb{F}_q$ split-root pruning): **5 ELIMINATED** (`Row 1 q=73`, `Row 3 q=2111`, `Row 4 q=71`, `Row 21 q=17 m=15`, and **NEW** `Row 21 q=17 m=9`) and **5 SURVIVING LOCAL COVERS** (`Row 4 q=13 m=2` [6] + `Row 13, 24` at `q=17 m=9` [120 each] + `Row 26, 39` at `q=19 m=10` [153 each] = **552** directly verified covers). All `10/10` `v2=0` branches eliminated. | Soundness fixed (local model); **Issue #4 stays OPEN** |
| **ECPP Strict Verifier & Cache Guard** | `verify_ecpp_strict_w67.py` (LTR double-and-add + strict affine CRT checks on `x2-x1`, `y1+y2`, `2*y1`) passes `23/23` links (`terminal=2270707041304381`) and `9/9` regressions/mutations (incl. `N=35` mixed-CRT-sign). `fail_closed_cache_loader_w67.py` rejects `5/5` unpinned/empty/count-mismatched caches. | Fixed |
| **Issue #3 Semantic Replay** | `replay_semantic_w67.py` defeats `100%` of `ff87291`'s `replay_gate_countermodels.py` (`20/20 PASS`): exact GMP full/stripped GCD equality, exact `1/e_p` joint-order weight (`250/250` D1 rows match `ff87291`, worst `796123552721/1000000000000` at `L=2433600`), exact Stage B `qS/qR/nz/tcap/qTot` recomputation, `8/8` real stratified rows PASS. | Countermodels closed; **Issue #3 stays OPEN** (external W64 archive provenance) |
| **Issue #3 C++ Producers** | Hardened `stage_b_s18_w67.cpp`, `stage_b_s20_w67.cpp`, `gl_bypass_v4_w67.cpp`: `3/3` compile (`0` warnings), `590/590` S18 unit tests PASS, `16/16` negative tests exit code `2` with no output file written. | Fixed |
| **Direction 3 Step 4 & Symbolic** | `check_step4_exact.py` `10/10 PASS` (even & odd `k=2..6`); `beta <= 21` (`1,855/1,855`) unaffected (uses exact reciprocal recurrence). | Verified |
| **Package Hygiene** | AST `0/0/0` (`float/assert/truediv`) on all W67 Python scripts, `0` `.pyc`/`__pycache__`, `0` hardcoded container paths, `sha256sum -c` `100%` OK. | PASS |

**Decision:** Keep **HOLD** on PR #2, keep default branch `b443702` untouched, keep Issues #3 and #4 **OPEN**. **Erdős Problem #203 remains OPEN.**
