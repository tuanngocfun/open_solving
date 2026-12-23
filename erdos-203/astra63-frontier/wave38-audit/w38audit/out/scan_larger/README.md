# Larger smooth periods: exact all-index scan and independent replay

**Scope:** finite pure covering systems whose joint-order LCM divides one of 27 explicitly enumerated trial periods. All 27 trials are excluded. No size bound on primes or index is imposed because the GCD census is complete. This is not a proof for every period below 4M, for hybrid covering systems, or for Erdős #203 itself.

## Proof
For a fixed period L, every prime $p>3$ with joint order $e_p\mid L$ divides $G_L=\gcd(2^L-1,3^L-1)$. Exact GMP arithmetic produces $G_L$; the archived prime powers multiply back to $G_L$, and the independent verifier checks every asserted prime by trial division (largest prime 235,065,601). Joint orders are independently certified by modular powering and minimality under prime divisors of e.
A prime hit is either empty or a coset of the kernel of the map $(x,y)\mapsto2^x3^y\bmod p$. Adding arbitrary nonempty cosets for empty/unused rows enlarges any possible cover. Each event has mass $1/e$. Two joint maps are onto their product precisely when their reductions modulo each common prime $r\mid\gcd(e,f)$ have rank two. This follows by CRT and the elementary local invertible-determinant criterion; coprime orders impose no shared constraint. The verifier checks each claimed pair by explicitly enumerating the image of the pair map on $\mathbb{F}_r^2$, so each surjective pair has intersection mass exactly $1/(ef)$, regardless of translations.
For the anchor core, use actual coset bitmasks on the period $M$ = lcm of its orders except $e_{23}=11$. p5 and p7 are independent, so translation allows both offsets fixed to the identity. Exhaust all remaining offsets, even if some offsets would be unrealizable for a common m. The p23 coordinate is CRT-independent from all other core orders. Use the exact maximum core coverage C. Contract this core into one graph component and add a forest of certified pair-independent edges; orient trees away from their roots (the core is a root of its component). Every non-root event intersects some already counted event by at least the one edge mass. Thus coverage $\le C+\sum_{p\notin\text{core}}1/e_p-\sum\text{forest edge weights}$; each edge is counted once and cannot reuse a row debit. The checker verifies the contracted acyclicity, exact pair mass, exact core maximum, and final bound.
## Results

| L | Prime rows | Max order | Exact upper | Decimal upper |
|---:|---:|---:|---:|---:|
| 1,108,800 | 104 | 1,108,800 | 62254799/66528000 | 0.935768383 |
| 1,164,240 | 99 | 194,040 | 9697/10584 | 0.916194255 |
| 1,330,560 | 97 | 221,760 | 4619729/4989600 | 0.925871613 |
| 1,386,000 | 104 | 1,386,000 | 77131289/83160000 | 0.927504678 |
| 1,441,440 | 114 | 480,480 | 142369/147840 | 0.962993777 |
| 1,496,880 | 103 | 498,960 | 41339983/44906400 | 0.920581098 |
| 1,663,200 | 119 | 554,400 | 9520117/9979200 | 0.953996012 |
| 1,801,800 | 124 | 600,600 | 8236427/9009000 | 0.914244311 |
| 1,829,520 | 98 | 457,380 | 9115199/9979200 | 0.913419813 |
| 1,940,400 | 113 | 1,940,400 | 1093447/1176000 | 0.929801871 |
| 1,995,840 | 113 | 1,995,840 | 10169909/10886400 | 0.934184763 |
| 2,162,160 | 132 | 2,162,160 | 18045389/18532800 | 0.973700088 |
| 2,217,600 | 112 | 1,108,800 | 125040583/133056000 | 0.939759071 |
| 2,328,480 | 110 | 194,040 | 5186875/5588352 | 0.928158248 |
| 2,494,800 | 132 | 623,700 | 9525907/9979200 | 0.954576219 |
| 2,522,520 | 114 | 1,261,260 | 13475807/15135120 | 0.890366710 |
| 2,661,120 | 111 | 221,760 | 148425103/159667200 | 0.929590442 |
| 2,772,000 | 117 | 2,772,000 | 78098869/83160000 | 0.939139839 |
| 2,882,880 | 126 | 576,576 | 167290757/172972800 | 0.967150656 |
| 2,993,760 | 114 | 498,960 | 16741519/17962560 | 0.932022997 |
| 3,243,240 | 140 | 1,621,620 | 12716881/13899600 | 0.914909854 |
| 3,326,400 | 140 | 3,326,400 | 63785329/66528000 | 0.958774185 |
| 3,492,720 | 130 | 3,492,720 | 385997/415800 | 0.928323713 |
| 3,603,600 | 150 | 3,603,600 | 30550141/30888000 | 0.989061804 |
| 3,880,800 | 125 | 1,940,400 | 7831667/8316000 | 0.941758899 |
| 3,963,960 | 114 | 660,660 | 439786/495495 | 0.887568997 |
| 3,991,680 | 122 | 1,995,840 | 224699303/239500800 | 0.938198549 |

All raw union bounds exceeded 1; each new certificate strictly improves it. Tightest upper is 30550141/30888000 for L=3,603,600; margin 337859/30888000. No unknown residual remained: one residual 3,127,689,095,731,201 factored as 13,305,601×235,065,601; both are certified prime by direct trial division in the independent verifier.

## Replay
The discovery tool uses `sympy` only for bounded residual factor proposals; the independent verifier ignores proposal provenance and checks exact factor product + trial division. Compile GMP helper locally, generate new exact GCDs, verify.

```sh
g++ -O3 gcd_batch.cpp -lgmpxx -lgmp -o gcd_batch
./gcd_batch < targets.txt > gcds_verified.txt
python3 -B -O verify.py
```

Optional producer rebuild: `./gcd_batch < targets.txt > gcds.txt; python3 -B -O scan.py > results.jsonl`. The scanned target set is explicitly defined in verifier and targets.txt; no claimed exhaustive interval. No bare assert. No external action.
