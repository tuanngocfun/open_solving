# Track 3 independent audit (Wave 104)

**Verdict: PASS bounded data/math; HOLD global conclusion.** Exact archive source not changed. Independent native computation does not import the supplied implementation.

## Independent arithmetic and all-case replay
`recompute.cpp` regenerated all primes up to 5,000,000 with a smallest-prime-factor sieve, tested both modular exponentiations at L=1,057,002,999,212,160,000, reduced orders using the prime factors of p−1, and compared the entire ordered tuple list (p,ord2,ord3,joint_order) against the supplied TSV. Exact 2,190/2,190 match (including all omissions, duplicates and ordering).

Reconstructed 2,000 actual distinct points (a,b)=(i//45,i%45), enumerated all 5,005 center-fibre tuples including empty choices, computed exact residual fibre sizes using native bitsets, and all K=0..250 instead of sampled K. See recompute.log.

| Cutoff | Population | Singleton | H | B |
|---|---:|---:|---:|---:|
| 100k | 670 | 392 | 3895 | 3180 |
| 500k | 1170 | 877 | 4415 | 3700 |
| 1M | 1424 | 1124 | 4678 | 3963 |
| 2M | 1721 | 1419 | 4977 | 4262 |
| 5M | 2190 | 1888 | 5446 | 4731 |
| order ≤100, restricted to L | 24 | 0 | 2357 | 1759 |
| order ≤200, restricted to L | 43 | 0 | 2669 | 2008 |

All values match supplied report. 1M→5M: +766 eligible primes; +764 singleton, +2 doubleton (1492993 order746496;1990657 order31104); both H and B increase by exactly768. Ord≤100 restricted base and external eligible list up to5M yields F(18)=1999 <2000 and F(19)=2010≥2000, hence Kcrit=19, Kmax=18. Not global.

Reproduce:
```bash
g++ -std=c++17 -O3 -Wall -Wextra -Werror recompute.cpp -o recompute
./recompute ../../source/w103_ultra_hp19_pool_5m.tsv
```

## Caveats / mathematical scope
- Supplied Track3 CLI checks primality only, not complete sieve membership, true orders, duplication, or exact TSV order. Independent replay fills that gap for the packaged data, not arbitrary substituted inputs. MR witness comment “n<3.317e24” is overstated for the listed first 12 bases; valid here because p≤5M.
- Reciprocal lower-bound direction is correct **conditional on** sum(1/q)≥delta and q>Q0: K/Q0 > sum(1/q)≥delta, hence K>delta*Q0. But covering Z² with one residue for each prime has density 1/e_q, where e_q=joint order, not 1/q. Since e_q≤q−1, this does not establish sum(1/q)≥delta from coverage, nor provide an upper bound on K. Mertens calculations use floating point asymptotics; label as heuristic and not exact certificates. For fixed Q0, estimated ln(Qmax)≈ln(Q0)*exp(delta), not a certified modulus cap. Estimated count should use π(Qmax)−π(Q0) rather than π(Qmax), especially for small delta.
- For any fixed finite collection of distinct nonnegative exponent pairs, the positive integers 2^a3^b are distinct by unique factorization. Choose n distinct primes exceeding the maximum value (and any fixed finite forbidden set). Assign each prime the residue of one point; injection holds on the grid. This constructs an arbitrary finite-grid cover even if no base primes are used, so no unconditional bound on K follows from a fixed-grid top-K inequality alone. This is NOT a global infinite cover and does not rule out other arithmetic constraints.
- Order≤100 and order≤200 results are restricted to the ultra_hp19 L, not all primes. Independent finite GCD scan for e=1..200 finds 29 global primes with ord≤100 (additional 47,59,83,167,431) and 59 with ord≤200 (16 additional); every prime ≤6553. Never call the restricted 24 or 43 primes the global pool.
- H3 (global density/order transfer) in the report is a proposed condition, not a derived global theorem.

## Alternative proof direction
For finite prime pool with joint orders e_p dividing L, select M|L and center set with e_p|M. Work on actual uniform exponent torus (Z/LZ)^2. Let U⊂(Z/MZ)^2 be center-covered cells and T its complement. Set d=gcd(e_p,M). Raising each residue to e_p/d projects H_p to its cyclic quotient of size d; χ_p(x) projected factors through (Z/MZ)^2. Given a cell whose projection agrees with target, its lifts cover fraction d/e_p, since 2^M,3^M generate exactly the residue image subgroup of size e_p/d. Hence exact upper bound across all center and tail targets:

`max_U (|U| + Σ_(p∉C) (d_p/e_p) max_r |T ∩ χ_(p,d_p)^(-1)(r)|) / M²`.

This replaces artificial finite-grid singleton cost by exact density. Group identical projected fibre partitions and use rational weights d/e. A strict value below 1 certifies only the stated finite pool. Unknown prime tail still needs independently controlled total reciprocal-order density; no global result.

A secondary necessary condition for an inclusion-minimal full cover: for every prime q dividing L and some e_p, let S_q={p:q|e_p}. If sum_{p∈S_q} q^{-v_q(e_p)}<1 then by CRT primary decomposition, choose a q-primary coordinate to avoid all S_q while preserving every condition for p outside S_q. Thus any cover can discard S_q, contradicting inclusion minimality. This peeling criterion is exact and assumption-free for finite fixed pool; in this particular 5M pool no q satisfies it (all eight sums >1), so do not claim progress by peeling.

Exact independent test: M=60, C={5,7,11,13}, all 2190 eligible primes ≤5M, 308 exact projected fibre partitions and 5005 center states. Maximum density bound = 3761064367820154163/3337904208038400000 ≈1.1267742; no exclusion. See global_density_projection.py/json. This is numerically stronger than the finite 2000-point fan ratio 2.3655 but not an equivalent bound or proof of cover.

Independent exact global-order-cap census and fan in global_order_cap.py/json: 29 primes at order≤100, H=2580, B=1896<2000 (104 margin); 59 primes at order≤200, H=3058, B=2277≥2000. Factorization products matched complete gcd for every e=1..200 and each prime deterministically trial-divided. The order≤100 result applies to all primes of joint order≤100 without fixing L; it does not constrain unrestricted order or external primes. No novelty claim relative to historical finite-order results.
