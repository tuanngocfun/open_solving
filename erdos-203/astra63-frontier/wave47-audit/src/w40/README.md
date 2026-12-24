# Erdős Problem #203 — Wave 40 Mega-Swarm & 3 Adversarial Swarm Councils

## Guardrails & Scope
- **Erdős Problem #203 remains OPEN.** All numerical upper bounds and period exclusions apply strictly to the **finite pure periodic covering model** (all-prime, all-index, arbitrary prime offsets, zero residual prime factorization).
- **`RELEASE` baselines strictly untouched:** `16,652` (W18B-01), `10,169` (W16), `LB = 8,841` (W19B-01), `2.839099` (W21B-01). No GitHub push or external submission.
- **Verification standard:** Exact integer / `fractions.Fraction` / `GF(q)` arithmetic, `python3 -B -O`, zero bare `assert`s, SHA-256 checksummed.

## Wave 40 Architecture (12 Total Subagent Mandates)
- **Phase 1 — 9 Parallel Deep Specialists (3 per Direction):**
  - **Direction 1 (`L <= 500,000` & `(500k, 1M]`):** W40-S1 (`[0.95, 0.98)` sweep: `235/235` `< 1`), W40-S2 (`S_known < 0.95` cutoff: `499,434/499,434` `< 1` via `469,779` Stage-A `R_{phi,AP}` + `29,655` Stage-B GMP `G_L`), W40-S3 (`(500k, 1M]` frontier: `285/285` `< 1`, `249` brand-new vs W38).
  - **Direction 2 (`Forest-on-C^c` + `L > 2e8` → `> 10^9`):** W40-S4 (zero-double-counting Joint Theorem + Core-Aware `factorfree`, caught `Delta_naive` bug on `471/471` pairs at `720,720`), W40-S5 (`12/12` ultra-large `[200M, 500M]` certified), W40-S6 (cyclotomic-split GMP `G_L`, certified `588,107,520` and **`L = 1,081,080,000 > 10^9`**, plus zero-torus-cost `M=180` 8-core `+31, +37, +41`).
  - **Direction 3 (`M_1..M_5` Nullstellensatz & Higher Primes):** W40-S7 (census `q = 11, 13, 17, 19`), W40-S8 (`4x4` `m^2+8m+1 = 0` & `5x5` `H_5(m) = 0` infinite families), W40-S9 (`M_4` `0.498 ms` `q = 11` proof; honest `NO-GO` for real `D >= 10` coupled-fiber proofs and `H`-zero padding bounds).
- **Phase 2 — 3 Independent Cross-Domain Adversarial Swarm Councils:**
  - **Council 1 (`W40-C1`):** `CONDITIONAL PASS` (`PASS` mathematically on W40-S1+S2, `331 + 235 + 499,434 == 500,000`, `0/1,012` breaches on exact-`Fraction` re-audit of Stage-A `>= 0.989`, `0` violations across `148,932` primes; `CONDITIONAL` solely because W39's 331 individual JSONLs were verified in Wave 39 rather than re-run here).
  - **Council 2 (`W40-C2`):** `PASS` on ALL 4 claims — confirmed W40-S5 (`12/12`) and W40-S6 (`588M`, `1.081B`) used sound Wave 38 super-root MSF (0 unsound `Delta_naive` edges), verified `G_{1,081,080,000}` bit-for-bit (`M=6 == M=210`, `6,333` bits, `0/5,131` prime mismatches `<= 50,000`), and applied W40-S4's Joint Theorem to `L = 1,081,080,000` achieving **`1433602598107/1498376880000 ≈ 0.956770`** (margin `+0.043230`, `+41.4%` wider than W40-S6's `0.969432`).
  - **Council 3 (`W40-C3`):** **CAUGHT & REPAIRED TWO GAPS + CLOSED ALL 3 REMAINING EXCEPTIONS:**
    1. Repaired `4x4` `m^2+8m+1 = 0` at `q = 11` (`11^2 | Res(det M_3, H_2)`) via exact `GF(11)` search (`0.77 ms / 0.66 ms` → `NO COVER`), making `4x4` **100% exception-free for all `q >= 11` with `(15|q)=1`**.
    2. Repaired `5x5` `H_5(m) = 0` proof via **`M_5`** (`4x2` homogeneous system, `Res(minor_{1,2}, H_5) = 2^12 · 5^8` forcing `e_5(A)=e_5(B)=0` → `0 in A, B` → `(0,0)` uncovered) AND closed `q = 19, m in {7, 11}` (`4.53 ms / 4.32 ms` → `NO COVER`), making `5x5` **100% exception-free for all `q >= 11`**.
    3. Closed `q = 17, N = 32` Exceptions #2 & #3 (`(12,11,5,4,m=11)` and `(11,9,7,5,m=6)` → `NO COVER` via `M_5`), completing `q = 17` at **`133/133` (`64 COVER / 69 NO COVER`, `0` unresolved)** alongside `q = 11` (`34/34`), `q = 13` (`51/51`), and `q = 19` (`180/180`).

## How to Verify
```bash
python3 -B -O run_all_verifiers.py
sha256sum -c SHA256SUMS.txt
```
