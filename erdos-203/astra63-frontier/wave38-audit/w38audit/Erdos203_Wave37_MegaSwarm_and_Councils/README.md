# Erdős Problem #203 — Wave 37 Mega-Swarm & Adversarial Councils Audit Bundle

**Hard Guardrails:**
- Erdős Problem #203 remains **OPEN**.
- All numerical budgets and period eliminations apply strictly to the finite periodic covering model (`S = 10^24`, exact integers / `fractions.Fraction`, `python3 -B -O`, zero bare `assert`s).
- **`RELEASE` baselines strictly untouched** (`16,652` W18B-01, `10,169` W16, `LB = 8,841` W19B-01, `2.839099` W21B-01).
- Official all-offset-sound global ledger remains **Wave 35 `[B]` = `2071324205455341249043141 / 10^24` (`2.071324`)**.

## 1. Thrust 1 — Analytic Tail Bound on `alpha_r^{max}` (`T_r(X)`) & True Subset-Scaled `C_max` Budget
- **Analytic Tail Bound `T_r(X)` (`HONEST BARRIER`):**
  - Small-index Rankin bound (`t <= T_0`, 38 primes `r in [23, 199]`): `SUM38(X=10^6, T_0=1) = 1.322219`, `SUM38(X=10^6, T_0=10) = 19.586008`, `SUM38(X=5*10^6, T_0=10) = 13.025075`; dropping `< 0.01` at `T_0=10` requires `X ≈ 1.64e14`.
  - Large-index `t > T_0`: elementary bounds (`omega(2^e - 1)` and Pigeonhole `N(E) = O(E^{3/2}/log E)`) diverge unconditionally.
- **Exact Sieve to `X = 5,000,000` (`PASS`):**
  - `sum_{23<=r<=199} alpha_r^{max}(1M) = 0.68221324`; at `5M = 0.70748544` (`+3.70%`), with `t <= 10` contributing `95.1681%`.
- **Adversarial Council 2 Catch — True Subset-Scaled vs Global-`[B]` `C_max` Budget (`S = 10^24`):**
  - Scaling only the affected tail (`m_{>=23} = 1.354726` or `m_{>=101} = 1.112157`) rather than all of `[B] = 2.071324` is strictly tighter:
    - `q >= 23`: `c=1` `C_max = 5.622665` (capped) / `4.703185` (uncapped); `c=2` `0.14`-cap gives `2.005279 > 2.0`, uncapped `C_max = 6.723983`; `c=3` `0.14`-cap gives `1.972904 < 2.0`, uncapped `C_max = 7.348116`.
    - `q >= 101`: `c=1` (`2.037045`) and `c=2` (`2.004112`) are **both infeasible even at `D = 1`**; `c=3` requires `C_max = 8.035153`.

## 2. Thrust 2 — Structural Frontier: Jamison `5/9` Refutation + 5 New Gap-Free Unconditional Eliminations
- **Adversarial Council 1 Catch — `L = 166,320` (`FAIL / GAP` on W37-S3's Jamison `5/9` step):**
  - Jamison / Brouwer–Schrijver bounds blocking sets of points (`>= 2q - 1`), **not** line coverings of all of `AG(2, q)`: **5 parallel lines cover all 25 points of `AG(2, 5)`**.
  - Explicit 5-prime CRT counterexample in `S_5` (`41, 661, 2161, 2521, 13441`, slope `(1, 0)`) covers `25/25` points of a `5 x 5` fibre, refuting `u(K_5) <= (5/9) sum_{S_5}(1/e)`. Thus `L = 166,320` **survives** (`max_cov <= 1.069246`, margin `-349/5040`).
- **Breakthrough — 5 MORE Frontier Periods Unconditionally Eliminated (Zero-Gap Mandatory-Overlap Only):**
  - Using purely exact torus mandatory-overlap loss (`loss({5,7,13,23}) >= 43/396` and `loss({5,7,13,19,23}) >= 145/1188`, universal for ALL `m`, zero Jamison step):
    - `L = 480,480`: `max_cov <= 1430783/1441440 ≈ 0.992607 < 1` (`deficit +10657/1441440`) — **ELIMINATED**
    - `L = 540,540`: `max_cov <= 527957/540540 ≈ 0.976721 < 1` (`deficit +12583/540540`) — **ELIMINATED**
    - `L = 600,600`: `max_cov <= 236221/257400 ≈ 0.917720 < 1` (`deficit +21179/257400`) — **ELIMINATED**
    - `L = 864,864`: `max_cov <= 260329/288288 ≈ 0.903017 < 1` (`deficit +27959/288288`) — **ELIMINATED**
    - `L = 960,960`: `max_cov <= 2872297/2882880 ≈ 0.996329 < 1` (`deficit +10583/2882880`) — **ELIMINATED**
  - Wave 36 frontier (`24` periods `> 120,120`): now **19 / 24 unconditionally eliminated**; only **5 survivors** remain: `{166320, 277200, 360360, 720720, 1081080}` (with `360,360` only `-0.018286` away!).

## 3. Thrust 3 — Exact `I_k(m)` Closed Form & `q = {11, 13}` Core
- Exact closed form verified for `k = 1..10, m = 17`: `I_k(m) = sum_{j=0}^k C(k, j) j! / m^j = 1 + (k/m) I_{k-1}(m)` (`I_5(17) = 1955222/1419857`, `I_6(17) = 35868901/24137569`, `I_7(17) = 661420980/410338673`). Higher-`k` suffix lift is `LOW-PRIORITY / MARGINAL GO`.
- `q = {11, 13}` coupled core (`8 + 9 = 17` primes) is `NO-GO` (simultaneous CRT witness `m = 6*P_17 - 1`, `gcd(m, 6) = 1`).

## 4. How to Run Verification
```bash
python3 -B -O run_all_verifiers.py
sha256sum -c SHA256SUMS.txt
```
