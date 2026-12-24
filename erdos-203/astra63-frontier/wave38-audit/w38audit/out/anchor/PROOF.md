# Full-census geometry-independent overlap exclusion for the five W37 survivors

## Model and scope
For fixed $L$, consider any finite set of distinct primes $p>3$ with joint order $e_p$ dividing $L$. The corresponding valid cells, if nonempty, are affine cosets of the kernel of

```math
\phi_p:(\mathbb{Z}/L\mathbb{Z})^2\to\mathbb{Z}/e_p\mathbb{Z},\qquad(k,l)\mapsto a_pk+b_pl.
```

If a row is absent or its target is not in the generated subgroup, choose an arbitrary dummy nonempty cell; this only enlarges coverage. Thus to disprove a cover it suffices to bound the union of all genuine primes dividing $G_L=\gcd(2^L-1,3^L-1)$, with one completely arbitrary offset per prime. This proof is for finite pure periodic covering only, not the original question of whether every term can be composite. No limit on prime size or index is assumed.

## Independent pair lemma
A single cell has uniform mass $1/e_p$ because $\gcd(a_p,b_p,e_p)=1$. If $e_p=e$, $e_s=f$, and

```math
\gcd(a_pb_s-b_pa_s,\gcd(e,f))=1,
```

then the joint map to $(\mathbb{Z}/e\mathbb{Z})\times(\mathbb{Z}/f\mathbb{Z})$ is surjective. To prove this, apply CRT prime by prime. At primes dividing just one modulus a row has a unit coefficient and every target is achievable. At primes dividing both, the determinant is a unit and the two-row matrix is invertible modulo the larger prime power; lift the target of smaller depth arbitrarily. CRT across prime powers gives surjectivity. Therefore the mass of the intersection of the two affine cells is **exactly** $1/(ef)$, independent of offsets, including coincident choices in other coordinates. No Jamison lower bound on lines is used.

## Forest lower overlap lemma
For any forest of independent pair edges, orient each component from a root and insert rows after their parents. The first row contributes at most its own mass. For any subsequent row $p$ with parent $s$, its incremental uncovered mass is at most

```math
\frac1{e_p}-\frac1{e_pe_s}
```

because the parent's cell is already in the union. Sum over rows:

```math
\mu(\text{union of all rows})\le \sum_p\frac1{e_p}-\sum_{(p,s)\in\text{edges}}\frac1{e_pe_s}.
```

The same reasoning works with an exact precovered anchor core: contract all anchor vertices into one super-root, bound their union separately, and take a forest on the contracted graph with independent edges to specific original anchor cells. This bound subtracts disjoint incremental row charges, not arbitrary pair intersections.

## Independent complete census
The producer uses direct integer GCD per divisor, exact factor extraction, and discrete log BSGS in the genuine joint-order subgroup. The consumer `verify_exact.py` independently recomputes the full exact GCD, proves every listed factor prime using trial division (max p=565111 across all five), strips every power, checks residual exactly one and distinctness, verifies each order minimal by its prime divisors, and reconstructs the subgroup generator using extended GCD on $(a_p,b_p,e_p)$ to verify both actual gradients. All checks raise explicit exceptions under -O. Thus even if the historical producer's Miller–Rabin or factor routine were defective, the consumer proves the finite census. The consumer also regenerates an independent maximum-weight Prim forest, rather than the producer's Kruskal tree.

## Exact certified deficits
Deficit=1 minus the upper union bound. Strict positive deficit rules out all arbitrary-offset finite pure covers whose order LCM divides the named $L$.

| L | genuine primes | plain pair-forest deficit |
|---:|---:|---:|
| 360360 | 82 | 28913/432432 >0 |
| 1081080 | 109 | 222107/4989600 >0 |
| 166320 | 72 | 13919/498960 >0 |
| 277200 | 81 | 1669/118800 >0 |
| 720720 | 99 | -769/45045 (not enough) |

For $L=720720$, the clustered method gives three independently verified variants:

| anchor core | base modulus M (without p23) | all offset maxima covered points | tested offsets (fix p5,p7) | final exact deficit |
|---|---:|---:|---:|---:|
|5,7,13,19,23|36|618/1296|216|2063/196560|
|5,7,11,13,19,23|180|17220/32400|2160|5165/144144|
|5,7,11,13,17,19,23|720|294900/518400|34560|84275/1729728|

Here $p=23$ has order $11$ coprime to $M$, so CRT gives exact combined anchor-union maximum $`1-(1-\text{max\_core})(10/11)`$. Translation of the torus makes $p=5,7$ offsets zero simultaneously since their joint map is surjective; every remaining offset is explicitly enumerated in independent bitsets. This makes all three core maxima exact under arbitrary offsets. A maximum-weight independent forest on the contracted core gives the listed deficits. The largest core yields the strongest checked deficit, about +0.04872.

These five cases are now rigorously excluded without relying on the invalid W35/36 two-fibre argument or the W37 $q/(2q-1)$ line-count step. The other W35–37 period exclusions must be individually validated, not inherited automatically. The new proof applies to fixed prescribed $L$; no extrapolation to all $L$ or infinite covers is justified. It is an independently verified alternative proof when a period is already known excluded by earlier results.

## Replay
From this directory:
```sh
python3 -B -O verify_exact.py
```
The standalone replay is stdlib-only and uses the complete census table `census.jsonl`. Optional regeneration from historical factorization producer:
```sh
python3 -B -O census_hunter.py
python3 -B -O cluster.py
```
The producer imports original W37 source and sympy; the consumer does not.
