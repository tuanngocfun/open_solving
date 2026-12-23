# Erdos Problem #203 — Wave 22 Cross-Audit & Weighted Factorial Frontier

Status: **OPEN** (Erdos Problem #203 remains unsolved). No GitHub push or external submission.
Wave 22 Subagents: **10 / 10 completed** (platform cap = 10 parallel/turn; cumulative Waves 16–22: **125**).

## 1. Cross-Audit of `Erdos203_Wave21_Independent_Audit_and_Factorial_Certificates.zip` (4/4 PASS)
- **W22A-01 (Survivor–Complement LP `q=5,7`, `delta=0.15`)**: **PASS**. All 6 deltas (`96,768` exact `Fraction` column checks, exit 0 under `python3 -O`) verified. `487510572404618631002368736981 / 987228088994700000000000000000 = 0.4938175664...` (`-12.43%` vs `0.563918`).
- **W22A-02 (Directional `rho` Finite-Row Extension & `M3/M2` Gate)**: **PASS**. `6,256/6,256` surjectivity/fiber cases, `44/44` Scarf recomputations, `2-ULP` reconciliation exact, Model A total **`2703575968196257434658833` (`2.703576`)**, `16/16` `M3/M2` targets verified.
- **W22A-03 (Model B Safe Suffix Transfer & Hardened Verifier)**: **PASS**. Uniform ratio `0.9851333863411` over `57,600` unit pairs verified (positive uncorrected suffix only: `0.099985 -> 0.098498`). Hardened gate rejected `19/19` negative tests; in-memory bypass of `MANIFEST_SHA` confirmed all 5 original fail-open holes are closed.
- **W22A-04 (`q=29` 30-Prime Counterexample & Cube `123,268` GMP Census)**: **PASS** (Pure/Noncube and Cube strictly separate). All 30 primes at `q=29` cover `841/841` points of one CRT fibre. Cube census partition `40,000 + 12,568 + 70,700 = 123,268` (`18,989` distinct prime rows, `0` prime-square orders) confirmed.
- **W22C-02 (Portable `replay_quick.sh` & Euler Floor)**: `422/422` `SHA256SUMS.txt` OK; `QUICK_REPLAY_PASS` (with `python -> python3` shim; unmodified container lacked `python` symlink). Safe DP `delta=0.15` wins `1,763/1,763` coordinates; `q <= 97` head alone is `1.226245 > 1.0`.

## 2. Exact Model B Reprice `[101, 250]` (`W22C-01`)
- True pure-integer-ball `M=385` Model B DFT (`C1/C2` split, `0` asserts, `0` floats, `python3 -O`) on all 28 primes `[101, 250]`:
  - `MAX_RHO`: **`379151131633942038551943` (`0.379152`)**, `-0.020368` (`-5.0983%`) vs `W20A-03` (`0.399520`), `-0.011498` (`-2.9433%`) tighter than naive `W21A-03` (`0.390650`).
  - Exact `(A,B)-rho`: `355557862288613551200970` (`0.355558`, `-4.0306%` vs `W20A-03`).
- Updated **Model B** total (substituting exact `W22C-01` `MAX_RHO` for `[101, 250]`, keeping external audit's new joint head `0.493818` + suffix `0.098498` + unchanged rest):
  - **`2695823470105695877213054`** (`2.695823` ceil-6dp: **`2.695824`**), breaking below `2.70` and **`-0.007752` below** external audit Model A `2.703576`.

## 3. Weighted Within-Stage Factorial Moments Frontier (`W22B-01..04`)
- **Lemma `h_delta(alpha) <= C_t e_t(w)`**: **100% SOUND** (minor expository phrasing note in `PROOF.md` on `binom(k-1, t)=0` when `t<k`).
- **`W22B-01` (`q=29`, `k=5,8,10,12` genuine B0b primes)**: `M3/M2 = 0.061885..0.076017` (`<< 0.3`). At `k=12`, `C3*e3/eta = 0.000949` beats `Scarf = 0.002802` by **~2.95x**, and `direct_5fold/eta = 0.000351` beats `Scarf` by **~7.98x**.
- **`W22B-02` (`q=31`, top 5 & top 8)**: `M3/M2 = 0.044929` / `0.054040` (`<< 0.3`). At top 8, `C3*e3` all-offset `0.000043` beats `Scarf = 0.000494` by **~11.5x**.
- **`W22B-03` (`q=37`, `m=5..8`)**: `M3/M2 = 0.046211..0.051844` (`<< 0.3`). At `m=8`, `C3*e3` all-offset `0.000124` beats `Scarf = 0.001591` by **~12.8x**.
- **`W22B-04` (Threshold-Split Go/No-Go Blueprint)**: Don't split tiny heads with large `delta_H` (`delta_H = 113/841` inflates residual `q=29` by `2.87x`). Cleanest GO path is unsplit whole-stage `C_t * E[e_t(w)]` (`e_2 < 6.82` / `e_3 < 10.78` at `q=29`, `< 9.77 / < 22.13` at `q=37`, `< 20.62 / < 85.16` at `q=59`, `< 49.29 / < 361.71` at `q=97`), or small `delta_H <= 1/q` split where `M2` share exceeds `delta_H / delta`.
