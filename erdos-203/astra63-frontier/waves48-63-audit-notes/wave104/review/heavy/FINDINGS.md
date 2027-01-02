# Track 2 independent audit — scoped PASS, generic helper needs repair

## Mathematics and count

For p>3, two exponent points share residue iff p divides their difference after factoring out powers of 2 and 3. For a 40×50 rectangle, a signed displacement has a representative i>0, -49≤j≤49, or i=0,j>0. All such differences occur; no primitive-direction simplification is permitted. Thus the complete union of prime divisors of the 3,910 normalized differences is exactly H(S). Three distinct equal-residue points imply at least two distinct displacement sign classes, though the normalized integers need not differ.

An independent implementation generated the corner-lift differences, factored unique values via GNU factor, checked every exact product, and counted residue multiplicities directly by reducing each integer point value. **3,910/3,910 classes completed, 3,886 distinct normalized values >1, 5,170 heavy primes; 962 triple primes; total excess 9,746.** All matching summary fields and tail integer-log floors for 40×50, 15×15, 20×20, 25×25 agree with source.

| threshold | # heavy | # triple | maximum w | sum(w−1) |
|---:|---:|---:|---:|---:|
| 50,000 | 3744 | 411 | 7 | 4277 |
| 200,000 | 3301 | 300 | 6 | 3671 |
| 1,000,000 | 2889 | 235 | 6 | 3176 |

## Primality / provenance

Original source describes sympy.isprime as deterministic, but sympy's >64-bit path is not a proven deterministic primality test. 235 of the 5,170 heavy primes are ≥2^64 (largest = 16444524688003826103579500334809087). Independent evidence closes this mathematical gap for the default grid: recursively checked full p−1 products, Lucas witnesses, and deterministic seven-base MR for p<2^64. Total 253 large Lucas and 5,235 MR64 nodes including dependencies. Pinned factor and primality receipts are independently replayable with no sympy or factor program in verify_pinned.py. Exact integer logarithm floors match every reported value despite original use of floating logs. 

## Generic code limitation

analyze_grid uses verified_factors.get(d_star,{}) and unfactored_cofactors.get(d_star,1), then increments the complete count when the second value is 1. A missing factor map entry can be miscounted as complete. Under -BO, analyze_grid(3,3,[10],{}, {},100000) returned 12/12 complete, H=0, although direct w5=3. Source CLI factors only target differences, but benchmarks may be larger than the requested target. Actual --side-a 15 --side-b 15 runs fail at 20×20 due to missing factor support; --side-a 2 --side-b 2 fails at 15×15. Default target 40×50 subsumes benchmark grids, so this does not invalidate the respective independently reproduced numerical results. Fix by factoring union of all requested benchmark grids or rejecting missing factor keys and checking exact product for every class inside analyze_grid; substitute exact integer logarithms generally.

Completeness of the heavy set gives cutoff-free excess accounting on this fixed rectangle, not a bound on the count of singleton external primes or on unrestricted covering. A separately justified external-prime budget K remains essential.

## Reproduction

- python3 -BO independent.py (exit 0; regenerates factorization, primality, weights, and receipt)
- python3 -BO verify_pinned.py (exit 0)
- original source CLI alternate-grid failures as noted above.

- Stock full -BO CLI: exit 0 in 15.376s. Entire target_grid, tiny_next_tail_oracle and benchmarks fields match original JSON exactly.
