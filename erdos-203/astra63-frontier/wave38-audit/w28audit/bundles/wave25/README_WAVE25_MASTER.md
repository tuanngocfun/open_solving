# Erdős Problem #203 — Wave 25 Mega-Swarm Master Results (10/10, 155 Cumulative Subagents)

Status: **Erdős Problem #203 remains OPEN.** No GitHub push or external submission performed.
All arithmetic across Wave 25 scripts is exact pure-integer / `Fraction` (`0` floats in production logic; 1 intentional float literal in `W25B-02` adversarial test fixture `MUT-20`).

## 1. Track B — End-to-End Audit & Hardened Release Gate of Wave 24 Model B (`2.602614`)
- **`W25B-01` E2E Replay (`PASS`, `failures=0`)**: Reconstructed all `1,770/1,770` primes in `[5, 15187)` directly from primary Wave 24 JSON rows (`0` gaps, `0` overlaps, `23/23` SHA-256 matched). Exact match: **`2602613924459467024566275`** (`diff_vs_target_S = 0`). Cross-model `W23A-01` delta strictly excluded.
- **`W25B-02` Hardened Release Gate (`PASS`, `24/24` negative mutations `REJECTED`)**: Exceeds `W22A-03` (`19/19`). Rejects cross-model double-counting, sign-flip on `-delta*C_rho^(35)`, `M_1` revert on `q=31, 53, 83`, boundary prime omission/duplication, wrong `S`, float contamination, SHA-256 tamper, Pure/Cube mixing, and `lo > hi` interval inversion.
- **`W25B-03` Independent `(A,B)-rho` Cross-Audit (`PASS`, `26/26` stratified primes, `0` mismatches)**: Verified `rho_table.json` (`15/15` buckets, `170/170` telescoping cases), `M_1` enclosures, Scarf activation (`q=31, 53, 83, 251, 307, 463, 521`), and clamping/overflow safety.

## 2. Track A — Model B-Native `30M` Weighted `C_2 * E[e_2]` Breakthrough (`q=29, 31, 37`)
All three primes recomputed natively on Model B's `qw_rho_hi` (joint `D_{5,7} = 20/17`) and verified bit-for-bit against `W21A-02` at `CUTOFF = 5,000,000` (zero cross-model double-counting):
- **`W25A-01` (`q=29`)**: `W24A-04` `0.034473` (`34472739118847886342718`) -> `30M` `I_p` **`0.021960`** (`-12512611102449315767929`, `-36.2971%`) | `w_p` 1D whole-tail **`0.022005`** (`-12467515533025559911402`, `-36.1663%`).
- **`W25A-02` (`q=31`)**: `W24A-04` `0.029010` (`29010339802232376260657`) -> `30M` `I_p` **`0.017823`** (`-11187562516731053158328`, `-38.5641%`) | `w_p` multiset **`0.017827`** (`-11183703878069828839430`).
- **`W25A-03` (`q=37`)**: `W24A-04` `0.029063` (`29063279625389912410212`) -> `30M` `I_p` **`0.018301`** (`-10762494221963146923602`, `-37.0312%`) | `w_p` `D0/d` head exc **`0.018669`** (`-10394310528381107906946`, `-35.7644%`). *(Caveat: `e > 30M` tail residual `0.006290` remains `I_p`-weighted on `q=37` and `q=31`.)*
- **Wave 25 Model B Total (Zero Double-Counting, `S = 10^24`)**:
  - Under `I_p`: **`2568151256618323508716416`** (**`2.568151256618323508716416`**), saving **`-0.034462667841143515849859`** vs Wave 24 (`2.602614`).
  - Under strictest `w_p` multiset: **`2568568394519990527908497`** (**`2.568568394519990527908497`**), saving **`-0.034045529939476496657778`** vs Wave 24 (`2.602614`).
  - **Model B breaks decisively below `2.57`!** (Still pending end-to-end release-gate integration for the `q=29, 31, 37` `30M` replacements.)

## 3. Track C — Heavy-16 `30M` Extension (`q=41, 43, 47, 53`, Model A Standalone — NOT Stacked on Model B)
- **`W25C-01` (`q=41`)**: `0.018840` (`I_p`) / `0.018841` (`w_p`) — `-37.67%` vs Model A `0.030225`, `-34.02%` vs Model B `0.028554` ref.
- **`W25C-02` (`q=43`)**: `0.020482` (`I_p`) / `0.020557` (`w_p` diag+off) — `-36.49%` / `-36.25%` vs Model A `0.032247`, `-31.25%` / `-30.99%` vs Model B `0.029789` ref.
- **`W25C-03` (`q=47`)**: `0.020091` (`I_p`) / `0.020092` (`w_p`) — `-35.34%` vs Model A `0.031069`, `-29.25%` vs Model B `0.028399` ref.
- **`W25C-04` (`q=53`)**: `0.018607` (`I_p`) / `0.018645` (`w_p` diag+off) — `-35.53%` / `-35.40%` vs Model A `0.028862`, `-30.41%` / `-30.26%` vs Model B `0.026736` ref.
*(These 4 primes represent **~0.035+ additional potential Model B-native saving** when converted to Model B `D_{5,7}=20/17` weights in Wave 26!)*

## 4. Unchanged `RELEASE` Baselines (Pure vs Cube Strictly Separate)
- Pure `i_p <= 2` Repaired Path I (`W18B-01`): `16,652`
- Pure `i_p <= 3` Path G (`W16`): `10,169`
- Unconditional Cube `225k + p=37` (`W19B-01`): `LB = 8,841` (`N_eff = 8,840`, conditional `8,847`, census `123,268`)
- Zero-New-Assumption Global `B0b` (`W21B-01`): `2.839099` (`2839098056212535176474457 / 10^24`)
