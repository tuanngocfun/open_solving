# Binomial hybrid covering approach

This research manuscript claims partial results for Erdős problem 203. The general existence question remains open. The covering and peeling arguments are written proofs awaiting independent mathematical review. The Lean certificates check finite arithmetic using `native_decide` and do not formalize the full argument.

# Erdős Problem #203: Factorized $r$-Primary Product Measure Obstructions

This directory contains self-contained Python and Lean 4.19.0 certificates proving three partial results on pure covering systems for [Erdős Problem #203](https://www.erdosproblems.com/203) (the unrestricted existence problem remains open).

## Summary of Results

1. **Period $N_{19} = \mathrm{lcm}(1, \dots, 19) = 232{,}792{,}560$ excluded (Theorem 1):**
   - Complete factorization of $\gcd(2^{N_{19}}-1, 3^{N_{19}}-1)$ into all $322$ primes (max prime $232{,}792{,}561$).
   - Factorized $r$-primary product measure gives exact coverage bound $71{,}495{,}179 / 119{,}439{,}360 \approx 0.598590 < 1$, whereas the 5–7–31 slope-1 line bound fails at $964{,}246{,}123 / 931{,}170{,}240 \approx 1.035521 > 1$.
   - On $N_{17} = 12{,}252{,}240$, this method sharpens $69{,}743 / 70{,}720 \approx 0.986185$ to $93{,}511 / 165{,}888 \approx 0.563700$.
2. **All periods excluded up to order cap $e_p \le 10{,}000$ (Theorem 2):**
   - Complete enumeration of all $1{,}859$ primes $p > 3$ with $e_p = \mathrm{lcm}(\mathrm{ord}_p 2, \mathrm{ord}_p 3) \le 10{,}000$ (max prime $11{,}321{,}831$).
   - Three rounds of safe prime/prime-power peeling reduce to $479$ surviving primes, yielding exact union bound $183{,}441{,}121 / 203{,}212{,}800 \approx 0.902705 < 1$ for *any* period $N$.
3. **Unconditional minimum cardinality $|\mathcal{S}| \ge 324$ (Theorem 3):**
   - Without any period or order restriction, combining the exact $e_p \le 10{,}000$ weights with the analytic tail bound $\alpha(d)/d \le 77/160{,}016$ ($d > 10{,}000$) shows the top $323$ weights sum to $\approx 0.999821 < 1$, so any pure covering system needs at least $324$ distinct primes.
4. **Intrinsic coset classification & algebraic-hybrid extension (Theorem 4, Lemma 5, Corollaries 4–5):**
   - **Theorem 4:** In the Laurent-polynomial coset model over $\mathbb{Q}[X_1^{\pm 1}, X_2^{\pm 1}, Y_2^{\pm 1}]$, a finite-index lattice coset $\Lambda = t + L \subseteq \mathbb{Z}^2$ admits a nontrivial factorization of $2^k 3^\ell m + 1$ **if and only if** either $m = c^q$ and $\Lambda \subseteq q\mathbb{Z}^2$ (for an odd prime $q$), or $m = c^4$ and $\Lambda \subseteq (2, 0) + 4\mathbb{Z}^2$.
   - **Corollary 4:** All three obstructions (`71495179/119439360 < 1`, `183441121/203212800 < 1`, and $|\mathcal{S}| \ge 324$ via `topSum3 + algBound ≈ 0.999951 < 1`) extend unchanged to all finite prime-plus-polynomial-coset hybrid covers (both $m > 1$ and $m = 1$).
   - **Corollary 5:** In every regime, escaping pairs form a full congruence box modulo a common period $M$ (natural density $\ge 1/M^2 > 0$), remaining positive-density even if supplemented by finitely many 1D affine lattice lines and individual pairs.

## Files

- `paper.typ` / `paper.pdf` — Self-contained research note with full proofs.
- `verify_period19.py` — Independent Python (`gmpy2` + `sympy`) verifier for $N_{17}$ and Theorem 1 ($N_{19}$).
- `verify_order_cap_and_min_primes.py` — Independent Python verifier for completeness ($1 \le d \le 10{,}000$), Theorem 2, and Theorem 3.
- `gen_lean.py` — Deterministic generator for the Lean 4.19.0 certificates from the JSON outputs.
- `Period19.lean` — Lean 4.19.0 certificate for Theorem 1 (`Period19.period19_certificate`, `Period19.gcd_exact`).
- `OrderCap10000.lean` — Lean 4.19.0 certificate for completeness ($1 \le d \le 10{,}000$), Theorem 2, and Theorem 3 (`OrderCap10000.order_cap_and_min_primes_certificate`).
- `lean-toolchain` — Pins `leanprover/lean4:v4.19.0`.

## Reproduction

```sh
uv run --with gmpy2 --with sympy python3 verify_period19.py
uv run --with gmpy2 --with sympy python3 verify_order_cap_and_min_primes.py
lean Period19.lean
lean OrderCap10000.lean
typst compile paper.typ paper.pdf
```
