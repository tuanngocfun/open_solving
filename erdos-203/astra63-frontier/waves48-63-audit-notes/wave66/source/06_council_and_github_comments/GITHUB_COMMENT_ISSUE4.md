### Wave 66 Update on Issue #4 (`18/18` ECPP Primality, `27/32` Non-`RK1` Eliminations, and `14` Newly Flagged `a,b mod q` Boundary Cases)

1. **Max Bad Prime Primality ($\ge 2^{64}$): `17/18 -> 18/18` (100% DETERMINISTICALLY PROVED):**
   - Generated a 23-step Atkin–Morain ECPP certificate for the 173-digit Row 23 prime (`(8,11,12,5)`) via PARI/GP 2.15.2 (`primecertisvalid == 1`), and independently verified every step + deterministic 7-base Miller-Rabin on base prime `2270707041304381 < 2^64` using standalone pure-Python `verify_ecpp_p173.py` (`258 ms`, AST `0/0/0`, `4/4` negative mutation tests rejected).
2. **Systematic Resolution of All `32` Non-`LIVE_LOW_RK1`, Non-`LIVE_W6_SURV` Cases (`2 LIVE_Q_ZERO + 2 LIVE_LOW_RK3 + 6 LIVE_W4_FREE + 22 LIVE_LOW_RK4`):**
   - Using strict active-slot `t[j] >= w` (matching `38c36fe` `w64_w6_survivor_replay.py`) and projective normalization on `v2 != 0` up to W18 (`STATE_CAP=200,000`):
     - **`27 / 32` ELIMINATED** (`ELIM_W4: 1`, `ELIM_W8: 4`, `ELIM_W10: 8`, `ELIM_W12: 12`, `ELIM_W16: 1`, `ELIM_W18: 1`).
     - By original status: `LIVE_W4_FREE`: **6/6 CLOSED**; `LIVE_LOW_RK3`: **2/2 CLOSED**; `LIVE_LOW_RK4`: **19/22 CLOSED** (`3` cap at `q=17`); `LIVE_Q_ZERO`: `0/2` (`2` survive W18 at Row 9 `q=7`).
   - On the `v2 = 0` branch (up to W12): **`19/32 MONOMIAL_ONLY`**, `10/32 SURV_NONZERO` (char-$q$ Frobenius families at $q \in \{5, 7\}$), `3/32 CAP`.
3. **Full 511-Pair `det(M1)` & `172 LIVE_LOW_RK1` Audit (New Soundness Finding):**
   - Across all `511` tested `(row, q, m)` pairs, `339` have `det(M1(c,d)) != 0`: `325` have both `a, b` units mod `q`, while **`14` newly flagged boundary pairs** have `a%q==0` or `b%q==0` — including **7 pairs previously marked `W4_ELIM`/`W6_ELIM`**!
   - Across `172 LIVE_LOW_RK1` pairs (`q∈{5,7}: 23`, `q=11: 22`, `q=13: 4`, `q>=17: 123`): `h1=0` bypass eliminates `127/172` at `W4_ELIM` (`45 LIVE_LOW_RK2`), while projective `h1!=0` W2 eliminates `1/172` (Row 28 `(9,11,14,4) q=5 m=3`), leaving `144` surviving W2 and `27` with `a%q==0` or `b%q==0`.
4. **Direction 3 Symbolic Progress (`beta = 21` + Step 4 `k=2..6`):**
   - Certified `271/271` tuples at `beta = 21` (`1,855/1,855` cumulative `beta <= 21`, `0` survivors, AST `0/0/0`), extended `v2=0` full-column-rank checks to **`43,253`** (`+12,236`), and packaged standalone `verify_all_k_step4_k2_to_6.py` (`5/5` PASS, AST `0/0/0`).

**Status:** Keeping Issue #4 **OPEN** — Wave 67 will audit `h1_a, h1_b` normalization on the `14` newly flagged boundary pairs and extend `h1 != 0` elimination beyond W2 on the `144` `LIVE_LOW_RK1` survivors. Erdős Problem #203 remains **OPEN**.
