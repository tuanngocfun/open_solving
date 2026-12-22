# Erdős Problem #203 — Release Notes v20 (Wave 20A-10 Red-Team Audit)

- **Problem Status:** **OPEN** (Erdős Problem #203 is NOT solved; global `B0b` budget remains `> 1.0`).
- **Cumulative Subagent Disclosure:** **105** subagents completed after Wave 20A (`95` cumulative through Waves 14–19 + `10` in Wave 20A).
- **External Actions:** **NONE.** Zero GitHub pushes, zero PRs, and zero external submissions have been performed.
- **Record Separation Policy:** **Pure / Noncube** and **Cube** records are strictly separated and must never be conflated.
- **Integrity Audit:** All `24/24` checksums in `wave19_pkg/SHA256SUMS.txt` and `19/19` checksums in `wave18_pkg/SHA256SUMS.txt` verified `OK` on disk via `sha256sum -c`.

---

## 1. Certified Release Records (Strict Separation)

### 1.1 Pure / Noncube Records
- **Pure `i_p <= 2` (Repaired Path I):** **`F(i_p <= 2) >= 16,652`** — **RELEASE** (Wave 18B-01 Council).
  - Source artifacts: `wave18_pkg/01_division1_repairs/path_i_repaired.py`, `wave18_pkg/01_division1_repairs/path_i_repaired_576.jsonl`.
  - Exact integer ledger: `576/576` PASS (`0` bare asserts, `0` floats, `10/10` O(N^2) BF parity), Codex `check_ledgers.py` PASS + `12/12` mutations rejected under `python3 -O`.
  - Binding: `phase=358`, `ENV1`, `max_pass_N=16,651`, `val_N=999994555673900416`, `split_N=[19, 2462, 14169]`, min conservative horizon gap `516` (`phase=309`).
  - Delta vs held Wave 17 `16,654` (superseded): `-2`; vs Wave 15 `16,381`: `+271`.
- **Pure `i_p <= 3` (Wave 16 Path G):** **`F(i_p <= 3) >= 10,169`** — **RELEASE** (unchanged, `576/576` PASS).
- **248,832-Orbit `B0b` `rho_table.json` Replay (`W18A-08`):** **UNCONDITIONAL** (`15/15` buckets, `C_eff_coupled`, `max_rho=756/383`, `min_survivors=9028`).

### 1.2 Cube Records (Strictly Separate from Pure/Noncube)
- **Unconditional Cube `225k + p=37`:** **`LB = 8,841`** (`N_eff = 8,840`, conditional all-6-present = `8,847`) — **FULL `RELEASE`** (promoted by Council C / W19B-01).
  - Source artifacts:
    - `wave18_pkg/01_division1_repairs/cert_cube_p37_225k_unconditional_8841.json`
    - `wave18_pkg/01_division1_repairs/w18a02_cube_occupancy_audit.py` (`reserved_anchor_credit = 0`, `64/64` canonical `K_37` orbits, `worst z = 999985700751545220 / 10^18`, margin `14,299,248,454,780`)
    - `wave18_pkg/01_division1_repairs/w18a03_cofactor_audit_report.json` + `.log` (`83,268/83,268` PASS in `(40,000, 225,000]`)
    - `wave19_pkg/W19A-06/w19a06_cube_le40k_audit.py`, `cube_cofactor_le40k.cpp`, `w19a06_cube_le40k_report.json`, `gmp_le35k.log`, `gmp_35k_40k.log` (`6,443/6,443` deterministic primality/order PASS; `40,000/40,000` GMP primitive gcd cofactor census PASS, `0` failed, `0` missing primes, `0` `p^2 | R_prim(e)` orders).

---

## 2. Unified 100% Pure-Integer-Ball Global `B0b` Budget (RELEASE)

Schedule: `delta = 3/20`, `D_r = 20/17`, `charge_den = 51/100`, `D_0 = 5184/2257`, `MAX_RHO = 756/383`, `M = 385`, `B = 10^40`, `S = 10^24`.
Exact prime coverage on `[29, 15187)`: all `1,763` primes (`0` gaps, `0` double-counting).

| Band | Source Artifact | Primes | D2+D4 | D2+D4+RatScarf | Share (of 3.068630) |
| :--- | :--- | :---: | :---: | :---: | :---: |
| Head `q=5..23` | `W18A-05` ref (`W17A-04`: `1.013639`) | 7 | `0.985680` | `0.985680` | 32.12% |
| Heavy-16 `[29, 97]` | `wave19_pkg/W19A-01/` | 16 | `0.535279` | `0.509040` | 16.59% |
| Mid-Band `[101, 500]` | `wave19_pkg/W19A-02/` | 70 | `0.807949` | `0.768946` | 25.06% |
| Mid-Band `(500, 2000]` | `wave19_pkg/W19A-03/` | 208 | `0.436654` | `0.436654` | 14.23% |
| Upper Mid `(2000, 10000]` | `wave19_pkg/W19A-04/` | 926 | `0.237831` | `0.237831` | 7.75% |
| Upper Mid `(10000, 15187)` | `wave19_pkg/W19A-04/` | 543 | `0.030496` | `0.030496` | 0.99% |
| Suffix `>= 15,187` (`prefix=101`) | `wave19_pkg/W19A-08/` / `W18A-07` | ∞ | `0.099985` | `0.099985` | 3.26% |
| **TOTAL (W18A-05 head)** | — | **all >= 5** | **`3.133872`** | **`3.068630`** | **100.00%** |

- Improvements vs prior waves: `-0.260677` (`-7.83%`) vs Wave 18 (`3.329306`); `-0.288640` (`-8.60%`) vs Wave 17 (`3.357269`).
- **Bottleneck to `< 1.0`:** Gap `+2.068630` (`67.41%` reduction required). Head `q <= 23` + `[29, 500]` = `2.263666` (`73.77%` of total).

---

## 3. Additional Released Analytical Components (Wave 19)

- **Joint `q=5,7` Arbitrary `(t_2, t_3)` Dual LP (`wave19_pkg/W19A-05/`):** **RELEASE** (Council C).
  - Exact `Fraction` dual-LP certificate (2,016-var 4-group LP, all `(t_2, t_3, t_5, t_7)` and `|S_B| >= 9028`): `0.341916` @ `delta=0.50` (`-26.30%` vs W18 Scarf `0.463935`), `0.319135` @ `delta=0.55`, `0.308850` @ `delta=0.60`.
- **Deep Floating-Free `M=385` Suffix Wheel (`wave19_pkg/W19A-08/`):** **RELEASE** (Council C).
  - C++17 320-bit Garner CRT NTT, zero floats. At `M=385, prefix=1009`: `q_0 = 14,159` (`< 0.10`), `q_0 = 35,753` (`< 0.05`), `0.038912200539` at `>= 50k`.

---

## 4. Red-Team Exclusions, NO-GO Items & Superseded Artifacts

| Item | Classification | Reason for Exclusion / Flagging | Superseded By / Action |
| :--- | :--- | :--- | :--- |
| Held Wave 17 Path I (`16,654`) | **SUPERSEDED** | Conflated physical orders with conditioning denominators; held by Council. | `wave18_pkg/01_division1_repairs/path_i_repaired.py` (`16,652`, RELEASE) |
| W16B-01 `complex128` Mid-Band `[101, 500]` | **EXCLUDED / SUPERSEDED** | `69/70` primes fell below pure-integer ball bounds (max shortfall `6.690511e-17` at `q=109`). | `wave19_pkg/W19A-02/` pure-integer ball DFT (`max_ball_interval_width_S = 1`) |
| `t_2 = t_3 = 0` Extremality Claim (`W18A-05` pilot `0.193780`) | **DISPROVED / EXCLUDED** | Adversarial search in `W19A-05` disproved global extremality of `t_2 = t_3 = 0` on `head_ab` top-9028 mean at `delta = 0.15, 0.40, 0.50`. | `wave19_pkg/W19A-05/` exact `Fraction` dual-LP certificate (`0.341916` @ `delta=0.50`, `0.308850` @ `delta=0.60`) |
| Joint `q=5,7,11` Triple-Block (`wave19_pkg/W19A-07/`) | **NO-GO (CONFIRMED)** | `438` genuine rows, `2,185` branches (`e <= 1M`); best all-offset Scarf `0.773035` @ `delta=0.50` (`+31.24%` worse than `Joint(5,7)+Sep(11)` `0.589040` / `0.584406`). `any_cert_strict_win_both_charge_and_F = false`. | Retain only as documented negative result / NO-GO record; exclude from active bound pipeline |
| `M=5005` Deep Suffix Wheel (`W19A-08` feasibility probe) | **SKIPPED (NO-GO)** | `SKIPPED_MEMORY_AND_RUNTIME_BUDGET`: naive dense 256-mask `S_div` requires `32,400 MB` (`> 7,000 MB` available RAM); even compressed (`382 MB`/buffer) requires `3,072` full 8D NTTs over `GG = 8,294,400`. | Stay on `M=385, prefix=1009` (`W19A-08`) |
| W18A-04 Heavy-16 (`0.572544`) | **SUPERSEDED (for best bound)** | Superseded by `W19A-01` (`0.535279` D2+D4 / `0.509040` D2+D4+RatScarf). | `wave19_pkg/W19A-01/` |
| `wave18_pkg/**/__pycache__/*.pyc` (`.opt-1.pyc`) | **EXCLUDED (HYGIENE)** | Unlisted Python bytecode files not in `wave18_pkg/SHA256SUMS.txt` (`4` `.pyc`/`.opt-1.pyc` files found). | Strip from clean Release Bundle |
