# Wave 72 independent global lifting review

**Verdict: finite restricted obstruction PASS; unrestricted covering HOLD.** A local line in a projected exponent lattice is not a whole covering cylinder unless its remaining cofactor imposes no further condition.

Let a finite list of distinct primes (p>3) have joint orders (e_p) and primitive log pairs ((a_p,b_p)) modulo (e_p). Any chosen list of intercepts (c_p) can be realized jointly by choosing $m\equiv-g_p^{-c_p}\pmod p$ and $m\equiv1\pmod6$, via CRT. One prime supplies only one intercept; primes outside the list are irrelevant to that chosen family, though they can provide additional covers. Given a full periodic cover, choose arbitrarily large positive (m) in this residue class so the terms exceed every chosen divisor, proving compositeness (including exponent pair zero). This construction does not prove existence of any cover.

The conditional fiber inequality at modulus (Q=q^2) is necessary because restricting exponent increments to multiples of (Q) yields a surjective map onto the subgroup of size $e_p/\gcd(Q,e_p)$; for compatible intercepts the fraction covered is $\gcd(Q,e_p)/e_p$. It is not sufficient: identical projected normals/intercepts can overlap, and the same cofactor restrictions may coincide. The all-hit sums in Wave 72 only concern G1/G2 primes up to 50 million. Neither all other directions/depths nor tail primes have been excluded. Chebotarev-positive-density families with $e_p\le p-1$ even force unrestricted reciprocal sum divergence by partial summation, so a global upper bound on this sum needs additional support/cardinality constraints.

## New rigorous cofactor peeling lemma

Take a finite family of congruences $a_i x+b_i y=c_i\pmod {e_i}$, with primitive log pairs, and let $L=\operatorname{lcm}_i e_i$. Fix a prime $r\mid L$ and $s=v_r(L)$. Define $H=\{i:v_r(e_i)=s\}$. If the entire family covers the lattice, but (H) has fewer than (r) members, then deleting **all** of (H) still covers it.

Proof: suppose some point avoids every congruence outside (H). Keep its residue modulo (L/r) fixed and vary its top (r)-adic digits, equivalently vary ((x,y)) by multiples of (L/r) modulo (L). This gives an affine plane of (r^2) points. Every congruence outside (H) has modulus dividing (L/r), so remains avoided at every point. Every member of (H) intersects the plane in either zero points or exactly (r): when compatible with the lower digits the remaining equation is a nonzero affine linear equation modulo (r), since its primitive pair cannot have both coefficients zero modulo (r). Fewer than (r) such lines cannot cover (r^2) points. Contradiction.

Consequently every inclusion-minimal finite covering requires at least (r) **distinct primes** whose joint orders attain the maximal (r)-adic valuation, for every $r\mid L$. If exactly (r) occur, the same argument applied to a point missed after deleting them shows the (r) top-digit lines must be all compatible, mutually disjoint, and parallel with distinct offsets on that fiber; any nonparallel two intersect. Their projective log normals modulo (r) must therefore agree. These are necessary conditions; they do not by themselves prove a cover. If every prime with a particular cofactor factor is unique at the maximal valuation, it cannot appear in any minimal cover restricted to that family.

## Next experiment (concrete and bounded)

Export the existing 50M hit census as a set of prime/order records; for each selected prime subset or entire restricted family, repeatedly peel groups (H) with (|H|<r), updating (L) after deletion. If all candidates are removed, no finite cover can be formed from that family (coverage is monotone under adding candidates). For groups with exactly (r) distinct primes, independently recover projected log directions modulo (r); disagreement similarly forces deletion of the entire group because they cannot cover any uncovered top-digit fiber. Apply this iteratively to eligible G1/G2 subsets and larger mixed-depth families, and record exact removal witnesses. An optional stronger variant weights the (r^2) top-digit points by known escape-set constraints. This turns cofactor compatibility into a useful finite combinatorial reduction rather than assuming independent prime arrivals or trying ever-larger prime cutoffs. It remains restricted to the supplied support, since adding unconstrained tail primes can restore multiplicity.

### Executed independent finite experiment

The new count-only cofactor reduction ran directly on the regenerated Wave 72 hit census (75,249 rows across all six q). The initial and surviving candidate counts after successive simultaneous rounds are:

| q | Initial | Remaining | Rounds |
|---:|---:|---:|---:|
| 5 | 48,510 | 7,381 | 3 |
| 7 | 17,536 | 1,779 | 4 |
| 11 | 4,407 | 224 | 6 |
| 13 | 2,682 | 83 | 6 |
| 17 | 1,263 | 0 | 5 |
| 19 | 851 | 0 | 4 |

Simultaneous deletions are justified by the inclusion-minimal cover argument: any candidate with maximal r-valuation in the current pool belongs to a maximal-r group of size less than r in any putative minimal covering subset that contains it, contradiction. Thus every deleted prime is excluded from any minimal cover using that pool. The scan used only multiplicities, not normals. At q=17,19, the entire restricted pool peels away; this is an exact finite structural obstruction independent of the weight sums and intercept choices. Above-cap, other-slope, or mixed-depth primes can restore multiplicities, so this does not prove global nonexistence. Reproduce with `python3 -B -O peel_cofactor.py <regenerated_hit_records>`.
