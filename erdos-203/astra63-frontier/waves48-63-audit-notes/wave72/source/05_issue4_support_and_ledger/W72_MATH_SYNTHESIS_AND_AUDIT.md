# Erdős Problem #203 — Wave 72 Mega-Swarm Mathematical Synthesis & Audit

## Status & Orchestration Transparency
- **GitHub PR #2:** `HOLD` at HEAD `346920af68101f709d3c3ba33f2cb9` (`125` commits). Default branch `erdos-203-binomial-hybrids` untouched (`b4437020f3761252f5f7538008176fa3496f2009`). Issues `#3` and `#4` remain `OPEN`. Erdős `#203` remains `OPEN`.
- **Orchestration count:** `10` distinct subagents completed in parallel (runtime enforces a hard cap of `10` subagents per user turn) + `Self` executed the remaining `6` audit tracks (`W72-11` through `W72-16`) directly via bash/C++/Python.
- **Privacy:** Private `688`-period W62 queue strictly excluded (`no_private_queue_published: true`).

## 1. Weighted CRT Fiber Inequality (`p <= 50,000,000`, `3,001,132` primes `>3`, `388,513` odd-order)
For `Q = q^2`, any covering of compatible lifts requires `sum_{compatible p} gcd(Q, e_p)/e_p >= 1`.

| q | Q | Tilts | G1+G2 Hits | Odd Hits | Exact K=1 ceil (`10^-9`) | All-Hits K=inf ceil | Odd-Order Sum | Farkas Gap floor |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | 25 | 10 | 48,510 | 6,253 | 0.194369827 | 0.686850217 | 0.091828777 | 0.951407543 |
| 7 | 49 | 14 | 17,536 | 2,289 | 0.219284885 | 0.509151698 | 0.049005845 | 0.963452519 |
| 11 | 121 | 22 | 4,407 | 535 | 0.089175565 | 0.216952986 | 0.049101967 | 0.991082443 |
| 13 | 169 | 26 | 2,682 | 386 | 0.557627879 | 0.691874489 | 0.046437743 | 0.953531010 |
| 17 | 289 | 34 | 1,263 | 162 | 0.182903895 | 0.244140091 | 0.105530972 | 0.988568506 |
| 19 | 361 | 38 | 851 | 108 | 0.071300103 | 0.127401032 | 0.014401943 | 0.996038883 |

Key quantitative findings:
- **Even taking ALL `G1 union G2` hits `<= 50M` simultaneously (`K = inf`, zero overlap, 100% compatibility), `sum(q^2/e_p) < 1` for all six `q`.** `K_min` is not reached `<= 50M` for any `q`.
- **Why `q = 13` is highest:** single outlier `G2 b=2` at `p = 4057, e = 338` has charge `1/2 = 0.500000` (`89.6655%` of `K=1` sum).
- **Both newly witnessed missing tilts verified:** `q=17 G1 b=13` (`p=6,386,323, e=6,386,322, charge=1/22098, 32 hits`), `q=19 G2 b=18` (`first p=5,544,239, e=2,772,119, charge=1/7679; min-e p=12,259,561, e=1,532,445, charge=1/4245, 30 hits`).

## 2. Exact Rational Farkas Dual Certificate (Intercept-Independent)
On the origin-fiber escape set `E = (Z/qZ \ {0})^2` (`|E| = (q-1)^2`), every G1/G2 line hits `<= q-1` points for all intercepts `c_p mod e_p`. Using uniform dual weights `y_u = 1/(q-1)^2` yields an exact `(q-1)x` sharper gap than the naive union bound: `gap >= 1 - (1/(q-1)) * sum(q^2/e_i) > 0` (`0.9514` to `0.9960`, a `20.6x-252.5x` shortfall vs required `sum(1/e_i) >= (q-1)/q^2`).

## 3. Analytic Tail Bounds (Zero-GRH)
- Both unconstrained tails `S_q(X;Y)` and `T_{q,b}(X;Y)` **diverge as `Omega(log log Y)`**.
- Under finite reciprocal budget `sum_{p>X} 1/e_p <= eps`, unconditional bound is `<= q^2 * eps`.
- Under `K` primes with order cutoff `e_p >= X`, bound is `<= K q^2 / X` (`K = 2q` thresholds: `q=5:311`, `q=7:879`, `q=11:2923`, `q=13:9933`, `q=17:12026`, `q=19:14772`). Prime cutoff `p > X` alone implies only `e_p >= ceil(log2(X+1))`, not `e_p >= X`.

## 4. Depth-1 (`q || e_p`) vs Depth-2 (`q^2 | e_p`) Interaction
- Conditional lift density is `d_p/e_p` (`1/e_p` for `q nmid e_p`, `q/e_p` for `q || e_p`, `q^2/e_p` for `q^2 | e_p`).
- On `O_q = {(q*u, q*v)}`, a depth-1 prime either misses `O_q` completely (`c_p != 0 mod q`) or covers all `q^2` points simultaneously (`c_p == 0 mod q`), hitting both private witness lines; it cannot isolate a single depth-2 line.
- In the 5M census, the max single-prime depth-1 charge exceeds depth-2 for 4/6 tested `q` (`q=5: 1/2 vs 1/3`, `q=11: 1 vs 1/2`, `q=17: 1/6 vs 1/7`, `q=19: 1/5 vs 1/23`).

## 5. Gate Upgrade (Fixing Wave 71's Archive-Only Flag)
Wave 72's `run_w72_unified_gate.py --release --pkg-dir <dir> --repo-dir <repo> --zip-path <zip>` is a **self-executing 7-step gate**: AST `0/0/0` + zero bytecode, selected-token scan, live exact rational weighted fiber & Farkas dual check, live primality `7/7` SHA-256 pin check (including exact 64-char hash `ad399279a1ee7d72680b5d450d8629bb1142c97d6cfb026bdd28002c615a26ac` for `run_w70_strict_primality_and_geometry.py`), live D1 `5/5` pin & `250/250` row check, live S18 `187/187` (`1,683/1,683` fields, `0` CRLF) check, and mandatory bijective ZIP manifest + disk-ZIP byte match + `7/7` negative tamper tests.
