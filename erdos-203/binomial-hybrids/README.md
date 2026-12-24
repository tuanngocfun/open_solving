# Erdős Problem #203: Factorized $r$-Primary Product Measure Obstructions

This directory contains self-contained Python and Lean 4.19.0 certificates for partial covering-system obstructions on [Erdős Problem #203](https://www.erdosproblems.com/203). **The general existence question remains open.**

Start with the [reader’s guide](../READING_GUIDE.md) for how this manuscript fits alongside the finite-square note and the structural preprint.

## Mod-36 results

- **At least 1,200 distinct primes**, unconditionally on orders and period:
  [pure](../combined-screen/notes/MOD36_CARDINALITY1200.md) and
  [Theorem-4 hybrid](../combined-screen/notes/MOD36_HYBRID1200.md).
- **Pure exclusions:** [all joint orders up to 35,000](../combined-screen/notes/ORDER35000_MOD36.md)
  and [53-smooth joint orders up to 100,000](../combined-screen/notes/SMOOTH_53_MOD36.md).
- [Paper PDF](paper.pdf), [Typst source](paper.typ), [replay index](../combined-screen/README.md),
  and [covering-system submission draft](../SUBMISSION_COVERING.md).
  The new mod-36 proofs use exact Python replays plus written arguments;
  the later [vcmt52 public recomputation](https://erdosproblemaday.com/submission/vcmt52) covers these three claims. The dated PDF predates that report; the replays are not an end-to-end Lean formalization.

## Earlier certificates and review history

- **Public review status:**
  - Commit `63cd9b1` (Theorems 1–2 and the $324$-prime baseline of Theorem 3): **VERIFIED** at [`erdosproblemaday.com/submission/2uz8xd`](https://erdosproblemaday.com/submission/2uz8xd).
  - Commit `97987f5`: **VERIFIED** at [`erdosproblemaday.com/submission/y5pmzf`](https://erdosproblemaday.com/submission/y5pmzf) — rebuilt both Lean 4.19.0 certificates with `checkAllSlopes`, checked Theorem 4 against direct polynomial factorization on $15{,}000$ small cosets ($24$ reducible, no mismatch), confirmed Corollaries 4–5 as stated at the **$324$-prime** baseline, and independently rebuilt the order-$15{,}000$ pure-cover pool in PARI (`2,671` primes, `792` survivors, exact fraction `420026718015391/421071146496000`).
  - Commit `38d0816`: **VERIFIED** at [`erdosproblemaday.com/submission/xzjpke`](https://erdosproblemaday.com/submission/xzjpke) — independently verified the **$345$-prime** overlap bound (`0.9995809864` pure / `0.9997101754` hybrid at `(18, 25, 301)`), brute-force checked weights and product independence on a `5040 x 5040` grid, rebuilt the order-$20{,}000$ and $41$-smooth overlap reductions in PARI, and ran `replay_order_cap_15000.py` (`xzjpke` recomputed the arithmetic without rebuilding the Lean files).
  - [Review nnc2bz](https://erdosproblemaday.com/submission/nnc2bz) independently checked the **43-smooth pure-cover exclusion** at `3e0b736`. That review did not cover the later maintenance or partial Lean formalization. The full exclusion is not yet an end-to-end Lean theorem.
  - The **473-prime bound** and its $1/2304$ tail certificate are separate from that review.
- The **legacy** Lean 4.19.0 certificates verify the finite arithmetic (`native_decide`, including `checkAllSlopes`, the $1/2304$ tail check on `10,001 <= d <= 11,087`, `checkOverlap345`, and `checkOverlap473`) and do not formalize the general arguments in `paper.typ`. The newer kernel-checked modules formalize the concrete 43-smooth lifts and cap bridge under explicitly stated hypotheses.

## Earlier product-measure results

1. **Unconditional minimum cardinality $|\mathcal{S}| \ge 473$ primes $> 3$ (Theorem 3, earlier baseline):**
   - With **no** restriction on the covering period $N_0$ or prime orders $e_p$, combining the exact $e_p \le 10{,}000$ weights with the analytic tail bound $\alpha(d)/d \le 77/160{,}016$ ($d > 10{,}000$) gives a $324$-prime baseline via the union bound ($\approx 0.999821 < 1$ pure, $\approx 0.999951 < 1$ hybrid).
   - Exploiting product-measure independence across `{2, 3}` (`19` primes) and `{>= 5}` (`42` primes) against the residual group $C$ (`376` crossing primes above `77/160016`, plus residual $\le \tau$ primes charged at $\tau$) upgrades this on `strat3` to $|\mathcal{S}| \ge 345$ (`checkOverlap345`, verified in `xzjpke` at `38d0816`: `(18, 25, 301)` gives `0.9995809864` pure / `0.9997101754` hybrid at $K = 344$).
   - Freezing the upgraded deletion strategy **`strat473`** (aligned `1`-line deletions at $`r \in \{5, 7\}`$, aligned `2`-line deletions for every $r \ge 11$ with two non-parallel primes, zeroing the exact same `372` odd primes) and sharpening the tail bound to $\alpha(d)/d \le 1/2304$ (`1/11520` for $\ge 6$ factors, `77/(16*11088) = 1/2304` for $d \ge 11088$, and `tail_2304_certificate` on $10{,}001 \le d \le 11{,}087$, attaining $1/2304$ at `10080` and `10920`) gives `|A| = 19`, `|B| = 36`, `|C|_tab = 345` above `1/2304`. Lean (`min_primes_473_certificate`) certifies all `740` padded allocations at $K = 472$ lie strictly below `1`, while `replay/verify_order_cap_and_min_primes.py` gives `(19, 30, 423)` (`0.9996533837` pure / `0.9997825727` hybrid at $K = 472$) and `(19, 30, 424)` (`1.0000874114` pure / `1.0002166004` hybrid at $K = 473$), proving $|\mathcal{S}| \ge 473$ distinct primes $> 3$ unconditionally for both pure and hybrid covers. The newer mod-36 certificate excludes 473-prime covers in the same model.
2. **All periods excluded up to order cap $e_p \le 10{,}000$ (Theorem 2):**
   - Complete enumeration of all $1{,}859$ primes $p > 3$ with $e_p = \mathrm{lcm}(\mathrm{ord}_p 2, \mathrm{ord}_p 3) \le 10{,}000$ (max prime $11{,}321{,}831$).
   - Three rounds of safe prime/prime-power peeling reduce to $479$ surviving primes, yielding exact union bound $183{,}441{,}121 / 203{,}212{,}800 \approx 0.902705 < 1$ for *any* period $N$.
3. **Period $N_{19} = \mathrm{lcm}(1, \dots, 19) = 232{,}792{,}560$ excluded (Theorem 1, independent proof):**
   - Complete factorization of $\gcd(2^{N_{19}}-1, 3^{N_{19}}-1)$ into all $322$ primes (max prime $232{,}792{,}561$) gives exact coverage bound $71{,}495{,}179 / 119{,}439{,}360 \approx 0.598590 < 1$ (and sharpens $N_{17}$ from $69{,}743 / 70{,}720$ to $93{,}511 / 165{,}888 \approx 0.563700$).
   - Prior work by Filip Majchrzak ([Zenodo v2.0.0](https://doi.org/10.5281/zenodo.24140115), 11 Nov 2026) already claims exclusion for every period dividing $11 N_{19} = 2{,}560{,}718{,}160$ ($454$ primes), and [Zenodo `24691742`](https://doi.org/10.5281/zenodo.24691742) (30 Nov 2026) claims exact exclusions for nine specified periods up to `7,207,200` and a larger-period density search; Theorem 1 gives an independent proof via an explicit 2D product measure (adapting the distortion method of [Hough](https://arxiv.org/abs/1307.0874) and [Balister–Bollobás–Morris–Sahasrabudhe–Tiba](https://arxiv.org/abs/1811.03547)) that underlies Theorems 2 and 3.
4. **Capelli criterion on finite-index lattice cosets & algebraic-hybrid extension (Theorem 4, Lemma 5, Corollaries 4–5):**
   - Crediting [Veljanoski’s README](https://github.com/veljjanoski/erdos203#setup) for identifying the odd-power ($x^q + 1$) and Sophie Germain ($4x^4 + 1$) shapes via Capelli’s theorem for polynomials in $t$ ($m = t^{N_0}$), **Theorem 4** applies Capelli’s theorem to the Laurent polynomial associated with each finite-index lattice coset $\Lambda = t + L \subseteq \mathbb{Z}^2$ (*if and only if* $m = c^q, \Lambda \subseteq q\mathbb{Z}^2$ for odd prime $q$, or $m = c^4, \Lambda \subseteq (2,0) + 4\mathbb{Z}^2$).
   - **Corollary 4** extends Theorems 1–3 (`|S| >= 473` primes $> 3$ via `checkOverlap473`, `0.9997825727 < 1`) to all finite prime-plus-polynomial-coset hybrid covers (both $m > 1$ and $m = 1$); **Corollary 5** proves positive escape density $\ge 1/M^2 > 0$.
5. **Separate $e_p \le 15{,}000$, $e_p \le 20{,}000$, $41$-smooth, and $43$-smooth pure-cover computations:**
   - `combined_screen.py` excludes $e_p \le 15{,}000$ directly (`2,671` primes, `792` survivors, union bound `420026718015391/421071146496000 ≈ 0.997520 < 1`, independently reproduced in PARI at `y5pmzf`), and [`../combined-screen/tools/replay_order_cap_15000.py`](../combined-screen/tools/replay_order_cap_15000.py) replays the recorded peeling counts and exact fraction offline from `order_cap_15000_certificate.json` without rerunning the search (`replay_order_cap_15000.py` was also checked in `xzjpke`).
   - `combined_screen.py` reports $e_p \le 20{,}000$ (`3,469` primes, `1.012247`), $41$-smooth $e_p \le 100{,}000$ (`1,964` primes, `1.004562`), and $43$-smooth $e_p \le 100{,}000$ (`2,156` primes, `1.027809`) as passing all four baseline tests; [`../combined-screen/tools/verify_overlap_pools.py`](../combined-screen/tools/verify_overlap_pools.py) verifies the product-measure overlap bounds in pure stdlib Python from `overlap_full_survivors_data.json` and `order_cap_10000_data.json`:
     - On the `479`-survivor subset: reduces $e_p \le 20{,}000$ to `0.999291 < 1` (`71` + `163` coprime-to-`35` primes) / `0.996453 < 1` (`{2, 3} | {>= 5}`), and $41$-smooth to `0.999800 < 1` / `0.988768 < 1` (both reproduced in PARI in [`xzjpke`](https://erdosproblemaday.com/submission/xzjpke) at `38d0816`).
     - Across **all** survivors: `{2, 3} | {>= 5}` reduces $e_p \le 20{,}000$ (`950` survivors) to `0.9939610719 < 1` (excluded) and $41$-smooth (`1,855` survivors) to `0.9870355448 < 1` (excluded), while $43$-smooth (`2,040` survivors) gives `1.0099144826 >= 1`.
   - **$43$-smooth exclusion ($e_p \le 100{,}000$, all `2,156` primes):** Pairing the `Smooth_41` full-survivor escaping complementary set $U$ (mass $\varepsilon = \mu_{\mathrm{other}}(U) \ge \varepsilon_{\min} \approx 0.0129644552$) with the `185` surviving $43$-divisible primes ($43/44$ directions mod $43$, missing `(1, 40)`, max multiplicity `13`), Blokhuis's theorem forces $\ge 65$ active $43$-primes on every fiber in $U$, contradicting $\mathbb{E}[|\mathcal{A}(X)| \mid X \in U] \le$ `78759170127806510076987 / 1530065992539070604047 ≈ 51.474362 < 65` (`21` terms capped at `1`), then lifting through the `7` peeled $43$-primes (`1` at `(23, 2)` and `6` at `(43, 2)`). Verified in pure stdlib Python by [`../combined-screen/verify_smooth_43_exclusion.py`](../combined-screen/verify_smooth_43_exclusion.py) from [the supplied prime table and peeling certificate](../combined-screen/smooth_43_certificate.json). The separate [pool sweep](../combined-screen/combined_screen.py) establishes completeness. The proof uses Blokhuis’s theorem and reverse peeling in Section 6 of the [manuscript](paper.pdf).
   - *(Note: S. Ambepitiya separately established the period-free pure-cover order-cap exclusion up to $e_p \le 28{,}000$ via offset-adaptive product measures at [`erdosproblemaday.com/submission/p373ba`](https://erdosproblemaday.com/submission/p373ba).)*

## Files

- [`lean/`](lean/) contains the kernel-checked 43-smooth bridge; [`lean/legacy/`](lean/legacy/) contains the earlier numerical certificates.
- [`replay/`](replay/) contains generators and Python replays; [`data/`](data/) contains their frozen JSON inputs.
- Run `bash check_lean_bridges.sh` for the clean kernel audit. A rebuild takes several minutes; there is no `native_decide` in this new bridge.

- `paper.typ` / `paper.pdf` — Self-contained research note with full proofs and references.
- `replay/verify_period19.py` — Independent Python (`gmpy2` + `sympy`) verifier for $N_{17}$, Theorem 1 ($N_{19}$), and Corollary 4 alignment.
- `replay/verify_order_cap_and_min_primes.py` — Independent Python (`gmpy2` + `sympy`) verifier for completeness ($1 \le d \le 10{,}000$), Theorems 2–3, the `345`-prime regression check, the sharper `1/2304` tail bound, the `473`-prime padded overlap check, and Corollary 4.
- `replay/replay_min_primes_473.py` — Zero-dependency Python stdlib verifier replaying primality, `o2`, `o3`, `e_p`, slopes, `mu2`/`mu3` inflations, `1/2304` tail, hybrid allowance, and all `740` allocations at `K = 472` and `K = 473` directly from the supplied `order_cap_10000_data.json` table (plus `strat3` regression at `K = 344` / `345`).
- `replay/gen_lean.py` — Deterministic generator for the Lean 4.19.0 certificates from the JSON outputs (including `checkAllSlopes`, `checkTail2304`, `checkOverlap345`, and `checkOverlap473`).
- `lean/legacy/Period19.lean` — Lean 4.19.0 certificate for Theorem 1 (`Period19.period19_certificate`, `Period19.gcd_exact`) and `Period19.all_slopes_certificate`.
- `lean/legacy/OrderCap10000.lean` — Lean 4.19.0 certificate for completeness ($1 \le d \le 10{,}000$), `OrderCap10000.all_slopes_certificate`, `OrderCap10000.min_primes_345_certificate`, `OrderCap10000.tail_2304_certificate`, `OrderCap10000.min_primes_473_certificate`, Theorems 2–3 (`OrderCap10000.order_cap_and_min_primes_certificate`), and Corollary 4.
- `../combined-screen/verify_smooth_43_exclusion.py` — Standalone stdlib verifier for the complete `Smooth_43_le100000` Blokhuis + capped Markov exclusion from `smooth_43_certificate.json`.
- `lean-toolchain` — Pins `leanprover/lean4:v4.19.0`.

The [screening report](../combined-screen/combined_screen_report.md) records the four baseline tests and links the separate exclusions for order 20,000 and the 41-smooth and 43-smooth pools.

The [Lean bridge notes](LEAN_BRIDGES.md) record the new kernel-checked finite implications, their replay, and the remaining obligations before an end-to-end formalization.

## Reproduction

```sh
uv run --with gmpy2 --with sympy python3 replay/verify_period19.py
uv run --with gmpy2 --with sympy python3 replay/verify_order_cap_and_min_primes.py
python3 replay/replay_min_primes_473.py
python3 replay/gen_lean.py
lean lean/legacy/Period19.lean
lean lean/legacy/OrderCap10000.lean
python3 ../combined-screen/tools/replay_order_cap_15000.py
python3 ../combined-screen/tools/verify_overlap_pools.py
python3 ../combined-screen/verify_smooth_43_exclusion.py
typst compile paper.typ paper.pdf # checked with Typst 0.15.2
```
