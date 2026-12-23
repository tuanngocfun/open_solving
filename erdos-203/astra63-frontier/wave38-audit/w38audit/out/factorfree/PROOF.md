# Factorization-free residual Hunter certificate

## Mathematical statement and scope

Fix an integer $L$. Let $G_L=\gcd(2^L-1,3^L-1)$. For each prime $p>3$ dividing $G_L$, let $e_p$ be the joint order of $2$ and $3$ modulo $p$. Every nonempty row is an affine fibre of a surjective character from $(\mathbb{Z}/L\mathbb{Z})^2$ to a cyclic group of order $e_p$ and has mass $1/e_p$. To disprove any pure cover of period dividing L we may augment all missing/empty rows by arbitrary nonempty fibres. This only enlarges coverage. No upper bound on prime $p$ or index is assumed. This certifies **only the specified finite periods**, not the original Erdős #203.

### Recover every primitive support from one GCD

For every $e\mid L$, $G_e$ divides $G_L$ and

```math
G_e=\gcd(G_L,2^e-1,3^e-1)=\gcd(G_L,(2^e\bmod G_L)-1,(3^e\bmod G_L)-1).
```

Thus only one large integer GCD per period is required. Define $P_e$ by stripping from $G_e$ the entire prime-power support of $G_{e/q}$ for each prime $q\mid e$, by repeated GCD division. If $p$ divides $G_e$ and has smaller joint order $f<e$ dividing $e$, then $f\mid e/q$ for some $q$. Conversely, a prime of order $e$ divides none of these smaller GCDs. Hence the prime support of $P_e$ is precisely all primes of order $e$. Repeated powers are retained where harmless; we only use integer products to upper bound the number of distinct primes. The independent consumer uses all proper divisors instead of $e/q$.

A complete trial-prime list only through a chosen cutoff $C$ (here $C=1000$) is enough to extract the known prime rows. Strip all powers of these known primes from $P_e$; write $R_e$ for the positive residual. Every unknown prime in $R_e$ is genuine, of exact order $e$, exceeds $C$, and satisfies $p\equiv1\pmod{\operatorname{lcm}(2,e)}$. The method never requires factoring any $R_e$.

### Direction partition and guaranteed intersection

For genuine unknown $p$ of order $e$ and $q\mid e$, $a=2^{e/q}$, $b=3^{e/q}$ in $\mathbb{F}_p$ are $q$-torsion and not both $1$. The unique projective normal is $(0,1)$ if $a=1$, else $(1,t)$ with $b=a^t$. For a known anchor $s$ of order $f$, dependence at $q\mid\gcd(e,f)$ is equivalent to the unknown normal matching the known anchor normal $(c,d)$, i.e. $a^d=b^c$. This congruence identifies precisely that prime support by taking $\gcd(R_e,a^d-b^c)$, using modular powers. Take the union of dependent supports over shared $q$, then strip all powers of these supports from $R_e$. The remaining integer contains exactly the prime supports that are independent of the anchor at *every* common $q$. The other factor contains all dependent supports. They are coprime, disjoint and their product is $R_e$.

If all shared normals differ, the joint character maps to $(\mathbb{Z}/e\mathbb{Z})\times(\mathbb{Z}/f\mathbb{Z})$ surjectively: on each prime-power component dividing both moduli the determinant is a unit and the two-row system lifts arbitrarily; where only one modulus is present, the row has a unit coefficient. CRT combines these solutions. Therefore for every offset the two rows intersect in mass $1/(ef)$. This is a standard Hunter debit; no averaging of offsets or assumptions about parallel lines are used.

Process known anchors in nondecreasing order of $f$. Partition each $R_e$ into residual groups by its first independent anchor, with a final group for primes independent of none. This direction test is factorization-free even when residual primality is unknown; it needs only known anchor normals and modular GCDs.

### Distinct-prime capacity

If $N$ distinct unknown primes are supported in a group integer $B$, their product divides $B$. Every such prime exceeds $C$ and lies in the residue $1\bmod d$ where $d=\operatorname{lcm}(2,e)$. Define $j_0=\lfloor(C-1)/d\rfloor+1$. The $i$-th smallest possible integer candidate is $1+d(j_0+i)$, so

```math
 \prod_{i=0}^{N-1}(1+d(j_0+i))\le B.
```

Taking the maximum such $N$ gives an exact integer upper bound on multiplicity. It is valid even though some integer candidates are composite, and even when the underlying support has prime powers. The producer accumulates these factors by repeated integer division; the independent consumer uses direct multiplication. No explicit factoring is performed.

### Union certificate

Bound the union of the known rows first. Its anchor core is one of $\{5,7,13,23\}$, $\{5,7,13,19,23\}$, $\{5,7,11,13,19,23\}$, $\{5,7,11,13,17,19,23\}$ according to availability; exact union maxima on respective small tori are enumerated after normalizing both offsets of independent $p=5,7$ to zero, and combining independent $p=23$ by CRT. The independent consumer enumerates actual finite multiplicative maps rather than copied gradient constants. A maximum-weight independent forest attaches the other known rows, one debit per new row.

For each unknown group $B$ assigned to anchor $s$ with order $f$, the incremental contribution of each unknown row outside the already-covered known union is at most $1/e-1/(ef)$; if no independent anchor exists, use $1/e$. Multiply by the capacity $N(B)$, and sum over the disjoint groups and over all primitive support $e$. The bound is monotone for any actual subset (all weights nonnegative). For each $e$ we also have the alternative unsubtracted upper capacity $N(R_e)/e$; take the smaller of these two valid bounds. There is no debit for an unproved intersection, and no double counting of covered pairs: only each *new* unknown row pays one Hunter debit to a known row. The final sum strictly below one excludes all affine pure covers for that $L$.

## Replay and provenance

The text `gcds.txt` is a cache of exact integer $G_L$ values in hexadecimal, generated directly by GMP `gcd_batch.cpp`. It was independently rebuilt byte-for-byte with `cmp`. No claim of completeness may be based merely on modular vanishing, which confirms a divisor but not the full GCD. The consumer therefore requires exact $G_L$ computation, either rebuilding with GMP or its optional independent Python `--stdlib` route. All subsequent arithmetic is exact stdlib Python, explicit exceptions even under -O, and no approximation to prime counts.

```bash
g++ -O2 gcd_batch.cpp -lgmpxx -lgmp -o gcd_batch
./gcd_batch < targets.txt > gcds_replay.txt
cmp gcds.txt gcds_replay.txt
python3 -B -O factorfree.py --gcd-file gcds.txt --cut 1000 > pilot_replay.jsonl
cmp pilot1000.jsonl pilot_replay.jsonl
python3 -B -O verify_exact.py
# expensive pure-Python direct GCD alternative
python3 -B -O verify_exact.py --stdlib
```

`pilot1000.jsonl` and `verify_exact.log` certify all 27 periods in `targets.txt` with no bound on $p$ or its index. All have nonempty residuals (43–86 primitive residual orders each), deliberately **not** factored; these are not claims that the factors are intrinsically uncomputable. The largest certified upper is 30550141/30888000 for L=3,603,600, leaving exact positive deficit 337859/30888000. The smallest is 439786/495495 for L=3,963,960. The comparison is with the earlier complete-factorization method, not a literature novelty claim.

## Supplemental extension (8 explicit periods)

Generate the eight periods $L=720720j$, $6\le j\le13$. All use the same residual scheme, trial cutoff 1000. Seven of eight are excluded; one is still HOLD (upper >1, not evidence of a cover).

| L | Exact upper | Status |
|---:|---:|---|
| 4324320 | 255778031/259459200 | excluded |
| 5045040 | 5292103/5503680 | excluded |
| 5765760 | 47995319/49420800 | excluded |
| 6486480 | 76751231/77837760 | excluded |
| 7207200 | 216472547/216216000 | HOLD |
| 7927920 | 1809767/1887600 | excluded |
| 8648640 | 42830819/43243200 | excluded |
| 9369360 | 35857561/37477440 | excluded |

Raising cutoff to 2000 does not tighten the HOLD case; this diagnostic is saved as `pilot_repair.jsonl`. Do not infer a continuous period bound from these selected periods.

```bash
./gcd_batch < targets_extra.txt > gcds_extra_replay.txt
cmp gcds_extra.txt gcds_extra_replay.txt
python3 -B -O factorfree.py --gcd-file gcds_extra.txt --cut 1000 > pilot_extra_replay.jsonl
cmp pilot_extra.jsonl pilot_extra_replay.jsonl
python3 -B -O verify_exact.py --extra
```
