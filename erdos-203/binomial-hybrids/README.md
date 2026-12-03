# Erdős Problem #203: Factorized $r$-Primary Product Measure Obstructions

This directory contains self-contained Python and Lean 4.19.0 certificates for partial covering-system obstructions on [Erdős Problem #203](https://www.erdosproblems.com/203). **The general existence question remains open.**

- **Public review status:**
  - Commit `63cd9b1` (Theorems 1–2 and the $324$-prime baseline of Theorem 3): **VERIFIED** at [`erdosproblemaday.com/submission/2uz8xd`](https://erdosproblemaday.com/submission/2uz8xd).
  - Commit `97987f5`: **VERIFIED** at [`erdosproblemaday.com/submission/y5pmzf`](https://erdosproblemaday.com/submission/y5pmzf) — rebuilt both Lean 4.19.0 certificates with `checkAllSlopes`, checked Theorem 4 against direct polynomial factorization on $15{,}000$ small cosets ($24$ reducible, no mismatch), confirmed Corollaries 4–5 as stated at the **$324$-prime** baseline, and independently rebuilt the order-$15{,}000$ pure-cover pool in PARI (`2,671` primes, `792` survivors, exact fraction `420026718015391/421071146496000`).
  - The subsequent product-measure overlap upgrade to $|\mathcal{S}| \ge 345$ (`1efdd50` / `min_primes_345_certificate`), order-$20{,}000$, and $41$-smooth overlap exclusions lie outside `y5pmzf` and await independent review.
- The Lean 4.19.0 certificates verify the finite arithmetic (`native_decide`, including `checkAllSlopes` across all primitive slopes of $\mu_2$ and $\mu_3$ and `checkOverlap345` for the 345-prime bound) and do not formalize the infinite/general covering or peeling proofs.

## Summary of Main Results

1. **Unconditional minimum cardinality $|\mathcal{S}| \ge 345$ (Theorem 3, leading result):**
   - With **no** restriction on the covering period $N$ or prime orders $e_p$, combining the exact $e_p \le 10{,}000$ weights with the analytic tail bound $\alpha(d)/d \le 77/160{,}016$ ($d > 10{,}000$, simplified in step 4 via $\frac12\cdot\frac12\cdot\frac14\cdot\frac16\cdot\frac1{10}\cdot\frac1{12} = \frac1{11520}$) gives a $324$-prime baseline via the union bound ($\approx 0.999821 < 1$ pure, $\approx 0.999951 < 1$ hybrid).
   - Exploiting product-measure independence across the coordinate-disjoint groups $A$ (every prime divisor of $e_p$ lies in $\{2, 3\}$, `19` primes above $\tau$) and $B$ ($\gcd(e_p, 6) = 1$, `42` primes above $\tau$) against the residual group $C$ (`376` crossing primes above $\tau$, plus all $\le \tau$ primes charged at $\tau$): Lean (`min_primes_345_certificate`) certifies that every one of the $860$ allocations at $K = 344$ has hybrid upper bound $< 1$, while `verify_order_cap_and_min_primes.py` computes the maximizing allocations and displayed bounds (`(18, 25, 301)`: `0.9995809864` pure, `0.9997101754` hybrid at $K=344$; `(18, 25, 302)`: `1.0001877825` pure, `1.0003169715` hybrid at $K=345$), proving $|\mathcal{S}| \ge 345$ unconditionally for both pure and hybrid covers. Whether a $345$-prime cover exists remains open.
2. **All periods excluded up to order cap $e_p \le 10{,}000$ (Theorem 2):**
   - Complete enumeration of all $1{,}859$ primes $p > 3$ with $e_p = \mathrm{lcm}(\mathrm{ord}_p 2, \mathrm{ord}_p 3) \le 10{,}000$ (max prime $11{,}321{,}831$).
   - Three rounds of safe prime/prime-power peeling reduce to $479$ surviving primes, yielding exact union bound $183{,}441{,}121 / 203{,}212{,}800 \approx 0.902705 < 1$ for *any* period $N$.
3. **Period $N_{19} = \mathrm{lcm}(1, \dots, 19) = 232{,}792{,}560$ excluded (Theorem 1, independent proof):**
   - Complete factorization of $\gcd(2^{N_{19}}-1, 3^{N_{19}}-1)$ into all $322$ primes (max prime $232{,}792{,}561$) gives exact coverage bound $71{,}495{,}179 / 119{,}439{,}360 \approx 0.598590 < 1$ (and sharpens $N_{17}$ from $69{,}743 / 70{,}720$ to $93{,}511 / 165{,}888 \approx 0.563700$).
   - Prior work by Filip Majchrzak ([Zenodo v2.0.0](https://doi.org/10.5281/zenodo.24140115), 11 Nov 2026) already claims exclusion for every period dividing $11 N_{19} = 2{,}560{,}718{,}160$ ($454$ primes), and [Zenodo `24691742`](https://doi.org/10.5281/zenodo.24691742) (30 Nov 2026) claims exact exclusions for nine specified periods up to `7,207,200` and a larger-period density search; Theorem 1 gives an independent proof via an explicit 2D product measure (adapting the distortion method of [Hough](https://arxiv.org/abs/1307.0874) and [Balister–Bollobás–Morris–Sahasrabudhe–Tiba](https://arxiv.org/abs/1811.03547)) that underlies Theorems 2 and 3.
4. **Capelli criterion on finite-index lattice cosets & algebraic-hybrid extension (Theorem 4, Lemma 5, Corollaries 4–5):**
   - Crediting [Veljanoski’s README](https://github.com/veljjanoski/erdos203#setup) for identifying the odd-power ($x^q + 1$) and Sophie Germain ($4x^4 + 1$) shapes via Capelli’s theorem for polynomials in $t$ ($m = t^{N_0}$), **Theorem 4** applies Capelli’s theorem to the Laurent polynomial associated with each finite-index lattice coset $\Lambda = t + L \subseteq \mathbb{Z}^2$ (*if and only if* $m = c^q, \Lambda \subseteq q\mathbb{Z}^2$ for odd prime $q$, or $m = c^4, \Lambda \subseteq (2,0) + 4\mathbb{Z}^2$).
   - **Corollary 4** extends Theorems 1–3 (`|S| >= 345` via `checkOverlap345`, `0.9997101754 < 1`) to all finite prime-plus-polynomial-coset hybrid covers (both $m > 1$ and $m = 1$); **Corollary 5** proves positive escape density $\ge 1/M^2 > 0$.
5. **Separate $e_p \le 15{,}000$ and $e_p \le 20{,}000$ pure-cover computations:**
   - `combined_screen.py` excludes $e_p \le 15{,}000$ directly (`2,671` primes, `792` survivors, union bound `420026718015391/421071146496000 ≈ 0.997520 < 1`, independently reproduced in PARI at `y5pmzf`), and [`../combined-screen/replay_order_cap_15000.py`](../combined-screen/replay_order_cap_15000.py) replays the recorded peeling counts and exact fraction offline from `order_cap_15000_certificate.json` without rerunning the search.
   - `combined_screen.py` reports $e_p \le 20{,}000$ (`3,469` primes, `1.012247`) and $41$-smooth $e_p \le 100{,}000$ (`1,964` primes, `1.004562`) as surviving all four baseline screens (`SURVIVES ALL 4`); applying the product-measure overlap correction in [`../combined-screen/verify_overlap_pools.py`](../combined-screen/verify_overlap_pools.py) reduces $e_p \le 20{,}000$ to `402478236463843/402763705344000 ≈ 0.999291 < 1` (via `71` + `163` primes whose **orders** are coprime to `35` from the `479`-survivor subset) and `0.996453 < 1` (via `{2, 3} | {>= 5}`), and reduces $41$-smooth $e_p \le 100{,}000$ to `0.999800 < 1` (via `71` + `{13, 37, 97}`) and `0.988768 < 1` (via `{2, 3} | {>= 5}`) (pure covers only; not formalized in Lean and outside `y5pmzf`).

## Files

- `paper.typ` / `paper.pdf` — Self-contained research note with full proofs and references.
- `verify_period19.py` — Independent Python (`gmpy2` + `sympy`) verifier for $N_{17}$, Theorem 1 ($N_{19}$), and Corollary 4 alignment.
- `verify_order_cap_and_min_primes.py` — Independent Python verifier for completeness ($1 \le d \le 10{,}000$), Theorems 2–3, the `345`-prime overlap check, and Corollary 4.
- `gen_lean.py` — Deterministic generator for the Lean 4.19.0 certificates from the JSON outputs (including `checkAllSlopes` and `checkOverlap345`).
- `Period19.lean` — Lean 4.19.0 certificate for Theorem 1 (`Period19.period19_certificate`, `Period19.gcd_exact`) and `Period19.all_slopes_certificate`.
- `OrderCap10000.lean` — Lean 4.19.0 certificate for completeness ($1 \le d \le 10{,}000$), `OrderCap10000.all_slopes_certificate`, `OrderCap10000.min_primes_345_certificate`, Theorems 2–3 (`OrderCap10000.order_cap_and_min_primes_certificate`), and Corollary 4.
- `lean-toolchain` — Pins `leanprover/lean4:v4.19.0`.

## Reproduction

```sh
uv run --with gmpy2 --with sympy python3 verify_period19.py
uv run --with gmpy2 --with sympy python3 verify_order_cap_and_min_primes.py
python3 gen_lean.py
lean Period19.lean
lean OrderCap10000.lean
python3 ../combined-screen/replay_order_cap_15000.py
python3 ../combined-screen/verify_overlap_pools.py
typst compile paper.typ paper.pdf
```
