# Independent factorization-free residual Hunter review

**PASS (fixed explicit periods only).** The argument is exact for all finite pure periodic covers with joint-order period dividing the specified $L$; no index or prime-size cutoff is imposed on a hypothetical cover. It does not solve Erdős #203 or exclude a continuous interval of periods.

## Proof audit
For $e\mid L$, $G_e$ divides $G_L$; reducing powers modulo $G_L$ before taking gcd gives exactly $G_e$. Prime support of joint order $e$ is obtained by removing all support already belonging to proper divisors; the producer uses maximal proper divisors $e/q$ and this covers every proper divisor. Retaining powers of genuine primes is harmless for upper counts. For unknown $p$ dividing primitive residual of order $e$ and known anchor $s$ of order $f$, a nonzero vector $(u,v)$ in anchor kernel mod $q\mid\gcd(e,f)$ lies in unknown kernel exactly when the two rank-one directions agree. Modulo $p$ the identity is $2^{ue/q}3^{ve/q}=1$. Thus gcd with the corresponding relation selects precisely all dependent prime supports, not necessarily all powers. Saturation $\gcd(n,b^{\operatorname{bit\_length}(n)}\bmod n)$ recovers full valuations; either this method or repeated division is exact.

If shared directions differ at each common prime $q$, rank two over $\mathbb{F}_q$ gives a unit determinant on the common prime-power component; for unequal depths solve the stronger system at max depth and reduce to the smaller. CRT proves joint surjectivity, so every pair of nonempty affine fibres intersects with uniform mass $1/(ef)$. Missing or empty known rows can be augmented by arbitrary nonempty fibres; obtaining a contradiction for the enlarged configuration suffices to exclude any actual cover. Each unknown row has at least one selected known anchor when credited, and is charged at most $(1-1/f)/e$ for its additional uncovered mass. This bound is independent of unknown-unknown overlap and does not double-debit any row. Known-core union maximum and one edge per new row are likewise safe.

Distinct unknown primes exceed $C=1000$ and are congruent to $1$ modulo $d=\operatorname{lcm}(2,e)$. The product of $N$ distinct such primes is bounded below by the product of $N$ least *integer* congruence candidates $>C$, which divides no claim of primality; it is $\le$ residual support integer containing their product. This is an upper count even if residual has repeated prime powers. Taking the min of aggregate raw and partitioned upper sums is valid.

## Independent execution
Generated four full $G_L$ with standalone C/GMP implementation; compared byte-values to supplied cache. Independent Python verifier uses sequential proper-divisor support stripping, direct null-vector character relation instead of producer dlog, finite core masks via cyclic generator, checks every known oriented forest edge, residual group weights and direct congruence product capacities. All exact fractions match:

|L|Known primes | Nontrivial residual order buckets | Upper | Verdict |
|---:|---:|---:|---:|---|
|3603600|52|86|30550141/30888000|EXCLUDED|
|4324320|55|87|255778031/259459200|EXCLUDED|
|7207200|54|105|216472547/216216000|HOLD|
|9369360|48|70|35857561/37477440|EXCLUDED|

Core $M=720$ and maximum 294900/518400 on 34560 unnormalized remaining offset assignments after normalization of 5 and 7, with independent p23 combined by CRT. Stress tested 1,465 actual prime-order support products with exponents 1..6, including 427 events where the raw relation has strictly partial p-adic valuation; all saturated decompositions and distinct-prime capacities passed.

Replay from this directory (only GMP compiler required to regenerate exact GCDs; verifier is stdlib only):
```bash
g++ -O2 gcd_exact.cpp -lgmp -o /tmp/w38_council_gcd
printf '3603600\n4324320\n7207200\n9369360\n' | /tmp/w38_council_gcd > fresh_gcd.txt
python3 -B -O check.py
```

The extra seven excluded periods have producer and existing independent exact logs; this council freshly recomputed the tightest 27-period case and three supplemental cases, not all 35. The unresolved L=7207200 is not evidence for a cover.

## Supplemental repair of prior HOLD L=7207200
Reviewed target_core construction and independent direct-power-map logs. Its conditional projection from $A_p$ to a core modulus $M$ is a uniform coset with modulus $\gcd(M,e)$: the adjustable multiples of $M$ generate $\gcd(M,e)\mathbb{Z}/e\mathbb{Z}$ because primitive character coordinates jointly generate the cyclic character. Coprime core components remain independent after conditioning, since target constraint splits by CRT (including extra prime factors not present in the core). Dropping nonsurjective anchor restrictions is a lower bound: for arbitrary offsets each may be made empty, and even if nonempty has no negative contribution. The exact minimum conditional union multiplied by $1/e$ is an all-offset lower intersection with core; no simultaneous attainment is assumed. Replacing known union bound by this stronger weighted-forest bound is safe because each known vertex is counted once. The inherited unknown row residual term already bounds contribution outside the same known union via one guaranteed anchor intersection and is independent of any numerical known-union maximum. Hence no additional overlapping deduction or changed unknown partition.

check_repair.py verifies equality of known inventories and sums the unchanged 105 residual bucket terms from the independently checked prior factor-free certificate. Together with the separate target-core exact replay, the result is:
- previous known upper 41598793/43243200;
- new known upper 6461/7200;
- unchanged residual 201871/5148000;
- combined $803581/858000<1$; deficit $54419/858000$.

**PASS, L7207200 now EXCLUDED** (previously HOLD). No residual factorization or index cutoff. This conclusion relies on the separately verified target-core conditional minima, not arithmetic reconciliation alone.
