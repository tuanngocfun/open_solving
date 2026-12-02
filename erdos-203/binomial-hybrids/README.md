# Erdős Problem #203: Factorized $r$-Primary Product Measure Obstructions

This directory contains self-contained Python and Lean 4.19.0 certificates for partial covering-system obstructions on [Erdős Problem #203](https://www.erdosproblems.com/203). **The general existence question remains open.**

- **Public review status:** The initial $r$-primary note (commit `63cd9b1`, covering Theorems 1–3) received an independent **VERIFIED** public review at [`erdosproblemaday.com/submission/2uz8xd`](https://erdosproblemaday.com/submission/2uz8xd). The later hybrid-cover extensions (Theorem 4 and Corollaries 4–5), the `checkAllSlopes` Lean closure, and the separate pure order-cap $15{,}000$ computation lie outside that public review and await independent verification.
- The Lean 4.19.0 certificates verify the finite arithmetic (`native_decide`, including `checkAllSlopes` across all primitive slopes of $\mu_2$ and $\mu_3$) and do not formalize the infinite/general covering or peeling proofs.

## Summary of Main Results

1. **Unconditional minimum cardinality $|\mathcal{S}| \ge 324$ (Theorem 3, leading result):**
   - With **no** restriction on the covering period $N$ or prime orders $e_p$, combining the exact $e_p \le 10{,}000$ weights with the analytic tail bound $\alpha(d)/d \le 77/160{,}016$ ($d > 10{,}000$, simplified in step 4 via $\frac12\cdot\frac12\cdot\frac14\cdot\frac16\cdot\frac1{10}\cdot\frac1{12} = \frac1{11520}$) shows the top $323$ weights sum to $\approx 0.999821 < 1$, so every pure prime covering system requires at least $324$ distinct primes.
2. **All periods excluded up to order cap $e_p \le 10{,}000$ (Theorem 2):**
   - Complete enumeration of all $1{,}859$ primes $p > 3$ with $e_p = \mathrm{lcm}(\mathrm{ord}_p 2, \mathrm{ord}_p 3) \le 10{,}000$ (max prime $11{,}321{,}831$).
   - Three rounds of safe prime/prime-power peeling reduce to $479$ surviving primes, yielding exact union bound $183{,}441{,}121 / 203{,}212{,}800 \approx 0.902705 < 1$ for *any* period $N$.
3. **Period $N_{19} = \mathrm{lcm}(1, \dots, 19) = 232{,}792{,}560$ excluded (Theorem 1, independent proof):**
   - Complete factorization of $\gcd(2^{N_{19}}-1, 3^{N_{19}}-1)$ into all $322$ primes (max prime $232{,}792{,}561$) gives exact coverage bound $71{,}495{,}179 / 119{,}439{,}360 \approx 0.598590 < 1$ (and sharpens $N_{17}$ from $69{,}743 / 70{,}720$ to $93{,}511 / 165{,}888 \approx 0.563700$).
   - Prior work by Filip Majchrzak ([Zenodo v2.0.0](https://doi.org/10.5281/zenodo.24140115), 11 Nov 2026) already claims exclusion for every period dividing $11 N_{19} = 2{,}560{,}718{,}160$ ($454$ primes); Theorem 1 gives an independent proof via an explicit 2D product measure (adapting the distortion method of [Hough](https://arxiv.org/abs/1307.0874) and [Balister–Bollobás–Morris–Sahasrabudhe–Tiba](https://arxiv.org/abs/2211.01417)) that underlies Theorems 2 and 3.
4. **Intrinsic coset classification & algebraic-hybrid extension (Theorem 4, Lemma 5, Corollaries 4–5):**
   - Crediting [Veljanoski’s README](https://github.com/veljjanoski/erdos203#setup) for identifying the odd-power ($x^q + 1$) and Sophie Germain ($4x^4 + 1$) shapes via Capelli’s theorem for polynomials in $t$ ($m = t^{N_0}$), **Theorem 4** classifies finite-index lattice cosets $\Lambda = t + L \subseteq \mathbb{Z}^2$ in the Laurent-polynomial exponent model (*if and only if* $m = c^q, \Lambda \subseteq q\mathbb{Z}^2$ for odd prime $q$, or $m = c^4, \Lambda \subseteq (2,0) + 4\mathbb{Z}^2$).
   - **Corollary 4** extends Theorems 1–3 (`|S| >= 324` via `topSum3 + algBound ≈ 0.999951 < 1`) to all finite prime-plus-polynomial-coset hybrid covers (both $m > 1$ and $m = 1$); **Corollary 5** proves positive escape density $\ge 1/M^2 > 0$.
5. **Separate $e_p \le 15{,}000$ pure-cover computation (outside reviewed commits):**
   - A subsequent Python combined-screen run reports $2{,}671$ primes up to $e_p \le 15{,}000$ with $r$-primary bound `420026718015391/421071146496000 ≈ 0.997520 < 1` (pure covers only; not formalized in Lean and awaiting independent review).

## Files

- `paper.typ` / `paper.pdf` — Self-contained research note with full proofs and references.
- `verify_period19.py` — Independent Python (`gmpy2` + `sympy`) verifier for $N_{17}$, Theorem 1 ($N_{19}$), and Corollary 4 alignment.
- `verify_order_cap_and_min_primes.py` — Independent Python verifier for completeness ($1 \le d \le 10{,}000$), Theorems 2–3, and Corollary 4.
- `gen_lean.py` — Deterministic generator for the Lean 4.19.0 certificates from the JSON outputs (including `checkAllSlopes`).
- `Period19.lean` — Lean 4.19.0 certificate for Theorem 1 (`Period19.period19_certificate`, `Period19.gcd_exact`) and `Period19.all_slopes_certificate`.
- `OrderCap10000.lean` — Lean 4.19.0 certificate for completeness ($1 \le d \le 10{,}000$), `OrderCap10000.all_slopes_certificate`, Theorems 2–3 (`OrderCap10000.order_cap_and_min_primes_certificate`), and Corollary 4.
- `lean-toolchain` — Pins `leanprover/lean4:v4.19.0`.

## Reproduction

```sh
uv run --with gmpy2 --with sympy python3 verify_period19.py
uv run --with gmpy2 --with sympy python3 verify_order_cap_and_min_primes.py
python3 gen_lean.py
lean Period19.lean
lean OrderCap10000.lean
typst compile paper.typ paper.pdf
```
