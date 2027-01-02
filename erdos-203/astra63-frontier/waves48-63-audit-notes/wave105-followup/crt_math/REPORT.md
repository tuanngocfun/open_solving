# Independent CRT-primary peel and exact conditional density

**RELEASE:** all-prime joint-order cap 1100 is strictly excluded, via a second independent implementation. This does not exclude any unbounded order family.

## Proof

For an arbitrary finite prime pool, let e_p be the exact joint order of 2 and 3 modulo p, and P=lcm(e_p). On the exponent torus (Z/PZ)^2 the map (a,b)↦2^a3^b mod p has cyclic image of order e_p and uniform fibers. A fixed multiplier translates the target residue, and does not affect any upper bound below; even arbitrary independently selected residue targets are allowed.

**Peeling lemma.** For a prime ℓ dividing P, freeze all CRT coordinates other than its primary factor ℓ^vℓ(P). Varying both ℓ-primary coordinates induces a homomorphism onto the image's Sylow ℓ-component of order ℓ^vℓ(e_p). For p with ℓ | e_p, a target equality on this slice is either impossible or has conditional mass exactly 1/ℓ^vℓ(e_p). If their sum is strictly less than one, for *each* fixed non-ℓ coordinate there exists a choice of the ℓ-coordinate avoiding every affected p. The unaffected primes have ℓ∤e_p, hence are constant under that variation. Thus noncoverability of the residual family implies noncoverability of the full family. Repeat; the residual torus may be reduced to its own lcm period.

For a block of primary factors replace ℓ^vℓ(e_p) by the product over selected primary factors. This is also valid by the surjective product map; among all 63 nonempty blocks of the six residual prime factors {2,3,5,7,11,13}, none has strict sum <1 at cap 1100, so a block-only union bound supplies no additional peel.

**Projection lemma.** Let M|P. The quotient torus mod M has M² cells; lift subgroup image under p has order e_p/d_p, where d_p=gcd(e_p,M). The projection of any target is one cyclic color mod d_p, or impossible; the hit fraction on each matching cell is d_p/e_p. For centers e_p|M, the target is purely a quotient condition. Enumerate every center choice (including empty), take exact union of centers on quotient cells, and sum each remaining prime's maximum weighted residual color mass. This upper bounds the full union for arbitrary targets. All arithmetic is integer scaled by P, no floating point or probability approximation.

## Independent replay

Input: complete order ledger checked by k_order. Different peel sequence (smallest eligible ℓ first instead of largest affected set). Residue partition constructed using direct cyclic subgroup logarithms, rather than power-projection method. 262 primes -> 98 residual, residual period 7,791,559,776,000. 5,005 quotient center states at M=60, 66 groups. Exact bound **576621879109/577152576000 < 1**, gap **530696891/577152576000**. Same bound at quotient M=120 or 180, so refining quotient without changing chosen centers gives no gain in this range.

Reproduce:
```bash
python3 -BO independent.py --quotients 60 --out independent_1100.json
```

The finite order bound is sufficient to rule out a universal cover using only primes with joint order ≤1100. This is not an unrestricted bound on K or on external prime orders.

## Stronger conditional-independent pivot

At M=60, prime 23 has e=11, d=1. On every quotient cell its feasible hit fraction is exactly 1/11. Let A denote the union of leaves whose lift-image orders t_p=e_p/d_p are coprime to 11. The joint image of all those leaves has order dividing lcm(t_p), coprime to 11; therefore the pivot event is independent of their *joint* events under the uniform lift distribution (CRT decomposition of the domain primary coordinates). If the pivot target is impossible, its actual union with A is no larger than the feasible pivot envelope. Consequently on each uncovered quotient cell
$$
\Pr(E_{23}\cup A)\le \frac{1}{11}+\frac{10}{11}\sum_{p\in A}\Pr(E_p).
$$
For impossible pivot this still holds: if the sum≤1 the right side exceeds the sum, and if the sum>1 the right side exceeds 1. All other leaves are added by the usual union bound. This improves the quotient upper score by exact integer weights and requires no assumed independence for noncoprime tails.

At cap 1100, all 5005 states yield **6644097965/6925830912 < 1**, gap **281732947/6925830912**, substantially stronger than the basic projection. Code: `pivot.py`. Full output `pivot.json` (cap 2000 is additional exploration).

## Extended exact order cap

The k_order producer and independent consumer were rerun for cap 2000: 2000 full GCD factorizations, 442 primes with exact minimal joint order, maximum 316201. The retained ledger and verification are `ledger_2000.json` and `ledger_2000_verification.json`. The ordinary peel + quotient60 proof is strict up to cap **1187** with bound 1731098869327/1731457728000, and the same method is inconclusive at 1188 (5199709414381/5194373184000 > 1). Threshold search log and JSON included. Crossing one is not evidence of actual cover. Monotonicity of the terminal peel core follows because removing any eligible primary only decreases every other primary mass; a core fixed point is unique and increases with the initial pool. The fixed-center quotient upper bound is monotone for these nested cores.

With pivot, cap2000 remains inconclusive (46495000145763041/45896182860528000); cap1400 is likewise above 1 (3406922048671411/3399717248928000). These are not obstructions to stronger methods.

**New strict cap 1350:** with the pivot, 108 residual primes and all 5,005 states yield **1102520570029/1142762100480 < 1**, margin **40241530451/1142762100480**. This is the strongest verified cap in this independent lane, not the global maximum of all methods. See `pivot_1350.json`, `pivot_1350.log`. The exact same algorithm in `pivot.py` can be rerun with this cap and ledger; the command below reproduces it.

```bash
python3 -BO - <<'PY'
from pivot import *
rows=json.load(open('ledger_2000.json'))['support']
rem,_=peel([tuple(x) for x in rows if x[1]<=1350])
print(project_pivot(rem))
PY
```
