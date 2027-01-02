# Council review: conditional-independent pivot, joint order cap 1350

**RELEASE scoped bounded-order result.** **HOLD** unrestricted prime orders and the general Erdős #203 claim.

## Proof

Let `P=lcm(e_p)` for the remaining finite prime pool, where `e_p=lcm(ord_p(2),ord_p(3))`. CRT-primary peeling is valid: fix all exponent coordinates except one primary coordinate; the hit conditional density of every affected prime is at most the reciprocal of its primary order, and a strict sum less than one ensures a simultaneous avoidance choice. Unaffected primes are constant on that coordinate. Therefore deleting all affected primes preserves the implication from avoidance of the remaining pool to avoidance of the entire pool.

Condition on a cell of the exponent quotient modulo M=60, which divides P. Write its lifts as `(a+60u,b+60v)`, with `(u,v)` uniform modulo P/60. For each prime p, the conditional image of the lift homomorphism `(u,v) -> 2^(60u) 3^(60v) mod p` has order `t_p=e_p/gcd(e_p,60)`. A feasible target consequently has conditional mass exactly 1/t_p on its corresponding projected color and zero on other colors. The coset condition is determined by raising `2^a3^b` to e_p/d_p where d_p=gcd(e_p,60). The quotient partition thus has exactly d_p nonempty colors.

For pivot prime 23, e=11 and d=1, so a feasible pivot target has density 1/11 on every quotient cell. On each cell, it depends only on the primary 11 coordinate of the lift group; a leaf with gcd(t_p,11)=1 depends only on the complementary coordinates. Uniform CRT coordinates make the pivot and each such leaf independent, even if the leaves mutually depend on one another. On a cell outside the exact center union,

`Pr(pivot union all leaves) <= 1/11 + (10/11) * sum(coprime leaf masses) + sum(noncoprime leaf masses)`.

Indeed, split the union into the pivot event and each leaf outside the pivot; coprime leaves lose exactly their 1/11 overlap, while other leaves get their ordinary union bound. An infeasible pivot target can always be enlarged to a feasible one without hurting an upper bound. This avoids assumptions about mutual independence of all leaves or about arbitrary intersections. Enumerating the exact centers gives a universal bound over arbitrary one-target-per-prime assignments, including the common multiplier case. It does not cover primes outside the stated order cap.

## Independent replay

`pivot_check.py` read the ledger only for candidate support; it independently checked 1,350/1,350 exact GCD complete-support strips, 312/312 trial-prime and minimal-order checks. Alternative greedy peel (max affected count, largest prime tiebreak) made 72 strict steps, leaving 108 primes with period 85,707,157,536,000. Direct modular-power projected fibers, separate ungrouped leaf weights, and all 5,005 exact-center states yielded:

| Item | Exact result |
|---|---:|
| Pivot p / e / d | 23 / 11 / 1 |
| Coprime / noncoprime leaves | 82 / 21 |
| Maximum upper bound | 1102520570029/1142762100480 |
| Strict margin | 40241530451/1142762100480 |

Both -B and -BO ran successfully and produced identical JSON. Reproduction files: `pivot_check.py`, `pivot_check.json`, `pivot_check_B.json`. Strict cap 1350 validated independently; no claim of maximality.
