# Independent arithmetic bridge council review

**PASS, restricted model only.** Recomputed the four global direction minima from the specialist output with an independent direct constrained-GCD algorithm. This does not prove global actual-prime labeling or CRT compatibility for Erdős #203.

## Exact minima over all primes, not a sieve result

For a prime p > 3 let e = lcm(ord_p(2),ord_p(3)). Fix a prime q dividing e and put k=e/q. The pair u=2^k, v=3^k modulo p lies in the cyclic subgroup of q-th roots of unity and cannot be (1,1), since e is minimal. Thus writing v=u^m when u≠1 defines projective slope m, with m=∞ when u=1. The projected line is x+m y = c for finite m, and y=c for m=∞ (not the geometric slope of y as a function of x). To find possible primes for a given k and each direction, compute:

| m | Candidate integer before primitive stripping |
|---|---|
| 0 | gcd(2^(qk)−1, 3^k−1) |
| ∞ | gcd(3^(qk)−1, 2^k−1) |
| +1 | gcd(2^(qk)−1, 3^k−2^k) |
| −1 | gcd(2^(qk)−1, 6^k−1) |

These constraints imply both base powers at e equal one. Every prime with proper joint order dividing e divides gcd(2^(e/r)−1, 3^(e/r)−1) for some prime r dividing e. Strip that common GCD's entire prime support in one exact modular-power GCD operation: if current candidate is C>1, remove gcd(C, pow(G, bit_length(C), C)). The exponent is at least every valuation in C, so this removes all copies of each unwanted prime. A remaining prime has exact joint order e and fulfills the selected slope constraint. A remaining integer equal to one proves nonexistence for that k without a prime cutoff. This differs from the specialist method by imposing the slope GCD first and stripping maximal proper divisor support with a single modular-power operation per divisor.

All 2,627 candidate-order checks and 20 prime witnesses passed. Witnesses independently trial-divided and checked via modular order reductions.

| q | k_min(0) | k_min(∞) | k_min(+1) | k_min(−1) |
|---|---:|---:|---:|---:|
| 13 | 28 | 340 | 26 | 90 |
| 17 | 84 | 79 | 210 | 200 |
| 19 | 108 | 29 | 160 | 156 |
| 23 | 254 | 224 | 120 | 72 |
| 29 | 240 | 55 | 70 | 82 |

The q17, −1 witness is p=224401 (e=3400) and would be missed by the source p≤200000 census. The primitive common GCDs for q^r, r=1..3, equal one except q=23,r=1 gives 47. This only certifies that finite range of powers, not all depths.

## Template and density proof

Assume one target coset per distinct selected prime, a common finite period P with q|P and each e|P, every selected prime having q|e, and all projected cosets are restricted to the four specified families and line offsets. In (Z/PZ)^2 the map (x,y)↦2^x3^y modulo p has image size e. Restricting to a fiber of reduction mod q gives a coset of the subgroup of q-th powers of that image, of size e/q=k, with every output equally frequent: because x,y vary by multiples of q and the induced homomorphism on (Z/(P/q)Z)^2 is onto that subgroup. A target coset is empty on an incompatible fiber, otherwise has relative mass 1/k. Its projection is the line determined by the corresponding projective direction above, since raising to e/q gives u^x v^y.

For the fixed integer cover template, the line sets are x∉A (axis m=0), y∉B (m=∞), x+y∈C (m=+1), x−y∈D (m=−1). Constructed each full line independently and counted the vertices with multiplicity one across their union. Every line contains at least one exclusive point. The 32/36/44/56 lines and 120/150/218/332 exclusive points at q=17/19/23/29 all match the specialist record. The complete lift fiber of an exclusive point must be covered only by primes projecting to its unique line; hence sum over such primes of 1/k≥1. Distinct lines do not share primes, so summing gives a separate mass demand of L_m lines in each direction. This proves the original simple counts via k≥k_min.

## New stronger finite low-order mass cutoff, same restricted model

Choose K=500. For each q=17,19,23,29, each of the four directions, and each k=1,...,500, compute the exact stripped slope GCD B by the above method. Each distinct prime dividing B has exact order qk and therefore lies in the arithmetic progression 1 modulo lcm(qk,2). The product of the first c positive integers greater than one in that progression is a lower bound for the product of any c distinct such primes. Comparing that exact product to B gives an upper bound c_k for how many distinct primes can occur at order qk; no primality or factorization assumption is needed for this conservative cap.

For a direction with L_m exclusive lines, let N_m be the number of selected distinct primes in that direction. Each contributes at most 1/k; each with k>K contributes at most 1/(K+1). Consequently, with the finite exact cap,

    L_m ≤ N_m/(K+1) + Σ_{k=1}^K c_k(1/k−1/(K+1)).
    
Take the ceiling lower bound on N_m separately in each direction, then sum. Each direction is disjoint, so no double debit. All 8,000 low-order candidate GCD cases were computed exactly; no primes with k>500 are enumerated or assumed absent. The unrestricted tail uses the stated conservative density bound.

| q | Original bound | axis 0 | axis ∞ | +1 | −1 | New bound |
|---|---:|---:|---:|---:|---:|---:|
| 17 | 4760 | 4495 | 2991 | 6509 | 2002 | **15997** |
| 19 | 4124 | 5502 | 3989 | 6509 | 2001 | **18001** |
| 23 | 8346 | 7514 | 6011 | 6507 | 1996 | **22028** |
| 29 | 7268 | 10518 | 9010 | 6506 | 1995 | **28029** |

These are necessary lower bounds in the fixed four-family, exclusive-line model, not existence, optimality, or global Erdős exclusions. The assumptions excluding additional projected line directions and primes with q not dividing e are essential. Joint offset assignments still are not constructed, general lifts remain open, and a larger finite cutoff cannot by itself close Issue #4.

Replay from the review directory:

```sh
python3 -B -O council/bridge_peer.py --input crt/independent_crt.json --out /tmp/bridge_peer.json
cmp /tmp/bridge_peer.json council/bridge_peer.json
```
