# Wave 83 T03 independent review: scoped arithmetic obstruction

## Source replay and interpretation

Live T03 executed independently using `python3 -B -O`, 12/12 checks PASS (319 ms). Independent Eratosthenes sieve, direct prime-order calculation and discrete-log lookup reproduce every slope count for q=13,17,19,23, and additionally compute q=29. Eight distinct finite cover witnesses from the two ledgers were checked directly. Integer template diagonal CRT works; naive independent Cartesian product fails on 1,800/7,744 pairs when q=17 participates and 1,920/7,744 otherwise. These counts follow from disjoint C-only and D-only signatures: C-only in one coordinate and D-only in another fails both global predicates. The integer template remains a local statement, not an actual covering by arithmetic primes.

The finite-census density values in T03 are approximations: each 1/e is rounded down to multiples of 10^-12 then rounded for presentation. They are not exact upper bounds; if used later as bounds, use fractions (independent output includes exact sums) or add the cumulative truncation error. The p−1 top exponent criterion may miss valid slopes when q divides (p−1)/e_p; using e_p/q is correct. No inference about all primes from the finite p cutoff is justified.

## New exact global minimum joint orders in the four directions

For prime p>3 let e_p=lcm(ord_p(2),ord_p(3)), q a fixed prime and q|e_p. Write e_p=q*k. The projected coefficient pair is represented by alpha=2^k, beta=3^k in the subgroup of order q. The slope conditions are:

- 0: beta=1, so p divides 3^k−1.
- infinity: alpha=1, so p divides 2^k−1.
- +1: alpha=beta, so p divides 3^k−2^k.
- −1: alpha*beta=1, so p divides 6^k−1.

For each k, compute G=gcd(2^(q*k)−1,3^(q*k)−1). For every prime d|q*k, repeatedly divide G by gcd(G,gcd(2^(q*k/d)−1,3^(q*k/d)−1)) until the gcd is 1. The residual's support is exactly the primes p with e_p=q*k. Indeed any proper divisor e_p of q*k divides q*k/d for some prime d|q*k; and an exact-order prime cannot divide any such stripping value. A further gcd with the corresponding slope condition is >1 exactly when at least one such prime exists. Scan k in ascending order (no finite p cutoff), and verify prime witnesses at the first nontrivial support. This establishes global minima for each tested q and direction, not density estimates.

| q | Min k at 0 | Min k at infinity | Min k at +1 | Min k at −1 |
|---:|---:|---:|---:|---:|
| 13 | 28 | 340 | 26 | 90 |
| 17 | 84 | 79 | 210 | 200 |
| 19 | 108 | 29 | 160 | 156 |
| 23 | 254 | 224 | 120 | 72 |
| 29 | 240 | 55 | 70 | 82 |

The q=17 slope −1 minimum is attained by p=224401, e_p=3400, which is *outside* T03's p<=200000 census. All twenty minima are attained by independently trial-certified prime witnesses whose exact joint orders and slopes are checked. Primitive q^r gcd for r=1,2,3 is 1 for all tested q except q=23,r=1 with prime 47 (slope neither 0, infinity, +1 nor −1). This calculation certifies only the three tested depths.

## Consequence for a fixed projected four-family template

Consider the full cover of F_q² by vertical lines a not in A, horizontal lines b not in B, sum lines a+b in C and difference lines a−b in D, where A,B,C,D are the integer template of shape (8,11,13,4). Restrict actual prime cosets to those whose e_p is divisible by q and whose projected lines are among these prescribed lines. Assume every p occurs at most once, as a single coset, and a common period L divisible by all e_p and q. On the fiber of *any* projected point (a,b) in its projected line, the p-coset has normalized conditional mass q/e_p: a homomorphism from (Z/LZ)^2 onto the cyclic group of size e_p projects onto its quotient of size q, and the conditional kernel fibers are equicardinal. Thus each prime coset on a line of slope m covers only a fraction at most 1/k_min(q,m) of the fiber over an exclusive projected point.

Independent enumeration finds every prescribed line has at least one projected point belonging only to that line; the point cannot be covered by other prescribed lines. Hence the prime cosets assigned to that line must number at least k_min, by the union bound inside the exclusive fiber. These prime counts may be summed since each prime projects to exactly one line. Exact necessary counts:

| q | vertical lines | horizontal lines | sum lines | diff lines | required distinct primes at least |
|---:|---:|---:|---:|---:|---:|
| 17 | 9 | 6 | 13 | 4 | 4760 |
| 19 | 11 | 8 | 13 | 4 | 4124 |
| 23 | 15 | 12 | 13 | 4 | 8346 |
| 29 | 21 | 18 | 13 | 4 | 7268 |

This is a genuine arithmetic lower bound on multiplicities for the fixed projected template, without an upper prime cutoff. It excludes an unchanged one-prime-per-line lift for those templates even at arbitrary joint orders. It does **not** obstruct covers permitting additional projected lines/slopes, primes with q not dividing e_p, or arbitrary global configurations; nor does it assert these lower bounds are attained. A stronger follow-up would sum actual maximal conditional masses in increasing joint-order bins (instead of charging every prime at its direction's minimal order), or determine simultaneous projection-label compatibility across several q. Retain issue #4 OPEN.

## Replay

Run from this directory:

```sh
python3 -B -O ../../source/w83_t03_arithmetic_prime_crt_bridge.py --repo CHECKOUT --out t03_live.json
python3 -B -O independent_crt.py --repo CHECKOUT --live t03_live.json --out independent_crt.json
```

CHECKOUT refers to the separate pinned baseline 035e23d5e6073bad03737d4460c7500e370c69a0. Files contain no private queue data.
