# Wave 71: Issue #4 Support Decomposition, Extended General-m Census (<=50M), and Global Compatibility

Anchor: `tuanngocfun/open_solving`, branch `review/waves48-63-audit-notes-20261227`, PR #2 HEAD `f1303f07fcd3b967989dbe1926183c5eedd9d985` (112 commits; default branch untouched at `b443702`).
Status: **PR #2 HOLD | Issues #3 & #4 OPEN | Erdős #203 OPEN**.

## 1. Forensic Decomposition of 523 vs 269 (254 Difference Across 48 Rows)
- `h3_full_pinned.tsv`: 48 rows, `factor_support_status=FACTOR_COMPLETE_LIVE`, `unfac_count=0` on all 48. Sum of `bad_prime_count` = **523**.
- `historical_cache_w66.json`: **511** root-bearing tested entries, **218** live entries (`179` distinct `(row, q)`), **269** distinct `(row, q)` incidences.
- **254 = 523 - 269** strictly positive across all 48/48 rows: non-root-bearing `(row, q)` incidences omitted from `cache["tested"]` when `roots_mod_p` returned no root.
- **158 distinct moduli verified prime**:
  - `137` root-bearing `< 2^64` (100% deterministic MR64 prime).
  - `17` root-bearing `>= 2^64` (100% strict W65 Pocklington, 97 recursive proof nodes).
  - `1` root-bearing 173-digit Row 23 prime (strict W67 23-link ECPP, terminal `2270707041304381`).
  - `3` absent row maxima: Row 43 (`147939959`), Row 44 (`1751621012430827`), Row 46 (`584349321811`) — all 3 deterministic MR64 prime.
- **Remaining gap**: individual prime values for **251 of the 254** omitted non-root-bearing `(row, q)` incidences are not stored in the pinned TSV/JSON tables; closing this requires regenerating the full per-row `all_bad_primes` factorization ledger.

## 2. Extended General-m Census (p <= 50,000,000)
Using the canonical general-m model (`p = m * 2^k * 3^ell + 1`, `gcd(m, 6) = 1`) from `scan_all_joint_orders.cpp`:
- Baseline `<= 5M`: `348,511` primes `> 3`, `45,095` odd joint orders (`0.129393`), matches `scan_all_joint_orders.log` identically.
- `<= 10M`: `664,577` primes `> 3`, `86,113` odd-order (`0.129576`).
- `<= 20M`: `1,270,605` primes `> 3`, `164,473` odd-order (`0.129445`).
- `<= 30M`: `1,857,857` primes `> 3`, `240,461` odd-order (`0.129429`).
- `<= 50M`: `3,001,132` primes `> 3`, `388,513` odd-order (`0.129455`), runtime `20.065s` (C++17 `-O3`).

**Both previously missing projected tilts below 5M are WITNESSED shortly above 5M:**
| Target tilt | Role | p | ord_p(2) | ord_p(3) | e_p | a = e_p/q^2 | Parity | Witness m = 6p-1 |
|---|---|---:|---:|---:|---:|---:|---|---:|
| `q=17 G1 b=13` | First p & min e_p | `6386323` | `2128774` | `375666` | `6386322` | `22098` | even | `38317937` |
| `q=19 G2 b=18` | First p | `5544239` | `396017` | `2772119` | `2772119` | `7679` | **odd** | `33265433` |
| `q=19 G2 b=18` | Min e_p <= 50M | `12259561` | `1532445` | `510815` | `1532445` | `4245` | **odd** | `73557365` |

Zero missing projected tilts remain for any `q in {5, 7, 11, 13, 17, 19}` at `10M..50M`. No new `min_e` or `min_e_odd` records occurred in `(5M, 50M]`.

## 3. Exact Chebotarev / Kummer Densities & Open Global Lemmas
- `P(e_p odd) = 1/8 + 1/224 = 29/224 ≈ 0.12946429` (observed at 5M: `0.12939333`, at 50M: `0.12945549`).
- `P(q^2 | e_p) = (q+1)/(q^3-1)`, `P(q || e_p) = (q^2-1)/(q^3-1)`.
- Per-tilt heuristic density: `1/(q(q^3-1))` explains the two 5M Poisson-tail misses (`q=17` exp missing `0.52`, `q=19` exp missing `2.62`).
- Pure `q^2`-order exclusion (`a=1`): `gcd(2^(q^2)-1, 3^(q^2)-1) = 1` for `q in {5,7,13,17,19}` and `23` for `q=11`.
- Remaining formal lemmas for Issue #4: (1) complete 523-incidence factorization ledger (251 unenumerated); (2) global fiber-reduction lemma; (3) simultaneous intercept + slope CRT realization/obstruction lemma accounting for cofactors `a_p = e_p/q^2`; (4) uniform odd-`e_p` admissibility lemma.
