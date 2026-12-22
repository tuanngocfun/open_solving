# Erdos Problem #203 — Wave 21 Mega-Swarm (Council E Audit + Model B DFT + Theory Probes)

Status: **OPEN** (Erdos Problem #203 remains unsolved). No GitHub push or external submission.
Wave 21 Subagents: **10 / 10 completed** (Cumulative across Waves 16–21: **115**).

## 1. Council E Red-Team Verdicts (RELEASE)
- **W20A Global Pure-Integer-Ball B0b (`2.839099`, `2839098056212535176474457 / 10^24`)**: **RELEASE** (`W21B-01`).
  - 8/8 SHA-256s verified, 0 bare asserts, 0 floats, `python3 -O` exit 0, 91/91 primes in [11, 500].
- **W20A-08 5-Group Joint(q=5,7) Dual-Space Cutting-Plane LP (8,064 states)**: **RELEASE** (`W21B-02`).
  - Pure `Fraction` re-verification diff=0.0, 0 violations:
    - `delta=0.50`: `0.329838`
    - `delta=0.55`: `0.305229`
    - `delta=0.60`: `0.288727`
- **W20A-09 / W20A-10 Release Bundle & Verifier**: **RELEASE** (`W21B-02`, minor hygiene note: `PURE-PATH-G` empty `paths: []`).

## 2. Exact Sound Stratified-rho Recovery (W21T-04)
- Under the sound conditioned orbit measure `2^A 3^B * |L_p cap S_t| / |S_t|` (W18A-08 248,832-orbit replay), `q=29` has **0/949 violations**.
- **100.0000%** (`-48077122359533832837823 / 10^24` = `-0.048077`) of the gap on `[29, 97] + [101, 250]` is rigorously recoverable under the W18A-08 conditioned B0b model.
- Conditioned Model A total: **`2791020933853001343636634`** (`2.791021`).

## 3. Model B DFT (`delta_(5, 7) = 3/20`, `F_{5,7}^{joint}(20/17) = 166/51`)
- **W21A-01 (`q=11..23`, exact M=385 DFT)**: `323541616417217271339460` (`0.323542`, `-8.3455%` vs W20A-01 `0.353001`).
- **W21A-02 (`[29, 97]` Heavy-16, exact M=385 DFT)**: `422988555956957360140578` (`0.422989`, `-4.9138%` vs W20A-02 `0.444848`).
- **Partial exact Model B DFT swap on `[11, 97]` only (keeping `>=101` at Model A)**: `2787779222911843374799054` (`2.787779`, `-0.051319` vs `2.839099`).
- **W21A-03 / W21A-04 warning**: Naive uniform scaling by `5644/5819` is NOT pointwise valid on `79.95%` of `F_5 F_7` mass (`e5=0` or `e7=0`). Thus `q >= 101` Model B figures remain `PROJECTED` until their DFTs and the `W19A-08` suffix are re-run with exact joint weight `w_joint = D^{1_{e5+e7>0}}`.

## 4. Theory Probes (Goal 3)
- **W21T-01** (Higher moments / Stieltjes-Hankel / Dawson-Sankoff / Prekopa LP): **NO-GO** (`0.00%` cut on continuous `X >= 0`).
- **W21T-02** (Chen-Stein / Neg-dep / LLL / Janson): **BLOCKED** for `Z >= 1` (`1.367423 > 1.0`). Identified `Z >= 2` collision reformulation (`0.996504 < 1.0`).
- **W21T-03** (Adaptive per-prime `delta_q`, wheel pinned at `0.15`): Projected coupled optimum **`2.527714`** (Model II, `-10.97%`) / **`2.566358`** (Model III conservative, `-9.61%`); decoupled `1.959915` flagged INVALID.
