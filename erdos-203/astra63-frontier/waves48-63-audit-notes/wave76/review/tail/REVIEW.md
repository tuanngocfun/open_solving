# Wave 76 Track 04 independent tail council

**Scoped PASS; global HOLD.** Original T04 ran under `python3 -B -O` with the pinned Wave75 base and certificate. Actual output (`original.log`) reports all 192 exact GCD factorizations, all 192 primitive parts, all five CRT gains, and the reported width128 capacity bounds. Runtime 5,595 ms in this run. Independent `verify_tail_independent.py` does not import T04: it uses full integer powers (not modular-power GCD), trial division (not MR), simultaneous divisor removal for exact joint order, and a saturated-product primitive computation. All 192 factorizations including 462 prime-factor incidences were verified. The G1/G2 low primes are exactly q13: (4057,2),(15887,47),(28393,42) and q17: (6359,11),(13873,24), empty otherwise. Independent `verify_crt_and_compare.py` matches all five CRT uncovered bounds/gains and all **36/36** integer lower bounds plus exact rational deficits for G:prime and Gp:prime modes at widths 32/64/128. No claim of absolute completeness beyond the mathematical model.

## Primitive-part argument

Let $e=Qk$ with $Q=q^2$, and $G_e=\gcd(2^e-1,3^e-1)$. Every prime divisor is odd and not 3. Its exact joint order $d=\operatorname{lcm}(\operatorname{ord}_p2,\operatorname{ord}_p3)$ divides $e$. A proper divisor $d<e$ divides $e/r$ for at least one prime $r|e$ (choose any $r|e/d$), equivalently $p|G_{e/r}$. Repeated GCD stripping removes every $p$-valuation for precisely those proper-order primes; the residual $G_e^{prim}$ contains all valuations of exact-order primes and no others. For independent computation set $B_e=\prod_{r|e,r\text{ prime}}G_{e/r}$ and divide $G_e$ by $\gcd(G_e,B_e^{\mathrm{bitlength}(G_e)})$, where bitlength dominates all prime valuations. Modular exponentiation gives the same exact GCD without constructing the power. This verifies all 192 pinned cases and extends exact primitive parts to new orders without factoring them.

## Prime capacity proof and scope

Order divides $p-1$, hence $p=1+je$ with $j$ positive, even if $e$ odd. Distinct primes of exact joint order $e$ are distinct numbers in the congruence class modulo $s e$, $s=1+(e\bmod2)$. If $P_i$ is the $i$th prime of that class, the product of any $c$ actual distinct primes is at least $\prod_{i=1}^c P_i$ and divides $G_e^{prim}$. Therefore the largest $c$ for which that product is at most $G_e^{prim}$ is a necessary-only capacity. We can trial-certify candidates directly; the original deterministic MR range is guarded. The independent primitive computations use no MR and no new factorization, and the prime-filtered capacities count all slopes conservatively.

For a pure depth>=2 G1/G2 cover of the entire escape obligation, the prior uniform charge dual requires $\sum_p1/k_p\ge q-1$. Given the complete low-order pool, count all low eligible primes and the upper capacities at each $k=t,\ldots,t+w-1$, $t=\lceil X/Q\rceil$. Bound the entire remaining infinite tail by arbitrarily many slots with weight $1/(t+w)$. The sum of the $K$ largest hypothetical weights bounds any actual $K$ distinct primes; a strict deficit at $K-1$ excludes that cardinality and all smaller. This uses distinct primes and the restricted escape projection; not the existence of any cover or local irredundancy. It does not apply to mixed depth/slopes or prove the missing B1–B5 bridge.

## New exact width256 extension

| q | W75 width32 parity | W76 width128 Gp:prime | Independent width256 Gp:prime |
|---:|---:|---:|---:|
| 5 | 146 | 511 | **930** |
| 7 | 273 | 819 | **1499** |
| 11 | 547 | 1495 | **2720** |
| 13 | 1032 | 2132 | **3572** |
| 17 | 1163 | 2686 | **4684** |
| 19 | 1307 | 3018 | **5283** |

Every strict rational gap is printed in `independent.log`; all six width256 boundaries have positive deficit. Primitive nonunit counts for width256 are 63,54,40,38,40,31; total corresponding Gp:prime capacities 67,59,43,40,43,34. To see if cheaply tightening the prime capacity might improve the result, additionally tested all progression candidates with j<=128. If a prime divides Gp, count it once and strip all its valuations; then bound the remaining distinct divisors by primes with j>128 and the residual product. If a candidate does not divide, it cannot occupy a slot. This stricter strategy gave no different integer capacity on this width256 run; report that negative result rather than overclaim. Increasing widths yields stronger finite-window necessary bounds, not a proof that they tend to infinity. A general uniform tail obstruction would require a separate mathematical result.

## Gate caveats

The original checker requires exact reproduction of earlier W75 widths 8/16/32; however the newly reported width128 values are printed rather than compared to pinned expected values, and only the *count* of five strict CRT gains is explicitly required (not the exact sets/fractions). The authentic output and cross-check here remove ambiguity for this package, but a semantic fail-closed release gate should also require exact reported bounds/margins and component identities. The corrected q13 witness is checked at K=680 and its k=59 GCD is exactly 1, so it remains only a relaxed abstract witness (not actual primes). q17 parity cap at k=42 is 3 and primitive prime capacity actually 0, strengthening the warning.

## Replay

From a clean pinned repo, set `B=erdos-203/astra63-frontier/waves48-63-audit-notes`. Use `CERT="$B/wave72/review/tail/low_order_certificate.json"` and `T04` the path of the unmodified W76 script.

```sh
python3 -B -O "$T04" "$CERT" > original.log
python3 -B -O verify_tail_independent.py "$CERT" 256 > independent.log
python3 -B -O verify_crt_and_compare.py "$CERT" original.log independent.log
```

Keep PR #2 draft and both issues open. No private queue accessed or reconstructed.
