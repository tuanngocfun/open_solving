# Wave 86 research council — priorities after Wave 85

**HOLD** remains appropriate. The following are ranked by expected number of rigorous new exclusions, reusable theorem value, validation burden and computational cost, not by an ungrounded probability of resolving Erdős #203. Current independently established baseline is 35 T01 + prior rows, plus four independently promoted block rows (39/557, 518 outside). Exact top-16 packing gives 102 initial known-only screens, including four now promoted; 98 remain screens, not complete exclusions. Historical ledger identities must be joined, not subtracted mechanically.

| Rank | Track | Impact /5 | Cost | Stop condition |
|---:|---|---:|---|---|
| 1 | Promote next 12 high-margin block screens using full GMP GCD + exact AP residual bins | 4.9 | Moderate CPU, embarrassingly parallel | Every candidate has a strict rational bound or an explicit unresolved residual; no probable-prime assumptions |
| 2 | Extend block bounds to non-Cartesian full-pair triples via exact image-size inclusion–exclusion, then exact hypergraph packing | 4.7 | Low/moderate | Verify arbitrary offsets mathematically and independently enumerate small images; publish only witness-based exact savings |
| 3 | Apply directional conditional obstructions with certified residual-bin tail to all remaining GE100 rows | 4.6 | Low after factor/GCD work | Report new distinct strict exclusions only; no global fraction claim |
| 4 | Historical #3 exact-ID/provenance reconciliation and replay | 4.3 | I/O and missing evidence dominated | Resolve original gaps or identify exact unavailable records; no closure by new numerical rows |
| 5 | Extend delayed AP minimum-slot results to more than two output additions and actual-prime lift constraints | 3.8 | Moderate/high | Separate retained projection and arbitrary output-multiplicity regimes, provide exact certificates |
| 6 | Increase pair/triple CRT K without removing support restrictions | 2.1 | Potentially large CPU | Stop unless analytically new tail control or global-to-local bridge appears |

## Track 1: next batch and exact residual policy

Prioritize descending known-only exact margin, excluding the four already promoted. The first twelve candidates from the independent packing JSON are:

| L | Shard | Exact known-only margin |
|---:|---:|---:|
|10071600|17|291377/7553700|
|10940160|19|242527/6564096|
|10741500|19|43031/1193500|
|10884720|19|83063/2332440|
|10064340|17|97915/2787048|
|10441200|18|6229/178992|
|10082160|17|12643619/415889100|
|10684080|19|25738109/881436600|
|10553400|18|10428761/379922400|
|10187100|17|690847/25467750|
|10177200|17|9069619/335847600|
|10414800|18|4619651/171844200|

Compute full GCD directly and cross-check against the modular-power route. Strip all exact valuations of known primes; each period here is below 22M, so residual p>22M cannot divide L. Partition residual into genuine order bins by ascending divisors with modular GCD and LTE, exhaust every bin and reconstruct product. For bin of order d, count distinct residual primes conservatively by multiplying distinct minimal progression values p>22M congruent to 1 modulo lcm(d,2), allowing composite progression values in the bound. Charge count/d. Compare exact known-only mass plus tail against 1. The 10137600 extra screen has now been promoted: its full GCD has residual one, with margin 27877/66908160. Do not rerun it as a new candidate. Full factorization is unnecessary if a conservative bin cap suffices. If the cap fails, rank unresolved bins by count/d and attempt deterministic primality/factoring only on bins capable of reversing the failure. Reuse only independently pinned prior arithmetic, not unverified output from another period.

## Track 2: genuine new bound beyond Cartesian groups

Do not restrict all triples to full product. For a block S of primes define the simultaneous image G_S of the map from the finite exponent torus to the product of its joint cyclic subgroups and its order n_S. For arbitrary specified target offsets the intersection mass is either zero (target tuple not in image) or exactly 1/n_S (surjectivity onto image and equal fibers). In a triple with every pair full Cartesian, all three pair intersections are exactly 1/(e_i e_j). Therefore

$$
U_{ijk} \le \frac1{e_i}+\frac1{e_j}+\frac1{e_k}
-\frac1{e_i e_j}-\frac1{e_i e_k}-\frac1{e_j e_k}+\frac1{n_{ijk}}.
$$

Whenever the resulting saving is positive, this is a valid offset-uniform block even if the triple fails full Cartesian. Compute n_S by finite Abelian group lattice/SNF or modular subgroup cardinality, not by pretending independence.

Concrete independent check: p=(5,7,11), e=(4,6,10), every pair full, triple image 120 vs product 240. Enumerating the exponent torus modulo 60, then every target tuple, gives maximal union 53/120 and saving 3/40, exactly the formula. This supplies a useful block even though the previous triple-gcd criterion rejects it. On quads and higher groups derive conservative inclusion–exclusion using certified lower intersections for negative terms and certified upper intersections for positive terms; never debits an intersection whose target compatibility is not guaranteed. The triple formula avoids this dependence because all pairs are full. Test small blocks by complete image enumeration and every offset. Then add disjoint blocks only and use integer bitmask DP to find optimal packing at top-16; add top-20/24 with bounded branch-and-bound, compare certified witnesses, do not claim optimality when timed out. Use strict known-only screen joins. A stronger bound may change the candidate order for Track 1.

## Track 3: directional bounds with residual bins (new finite-period extension)

The independent directional formula for the known primes K is a bound on the average within a union of q-k avoiding parallel projected lines:

$$
B_K=M_K-W_K+\frac{q}{q-k}(W_K-S_k).
$$

For residual primes with joint order d and count cap c_d, the fiber lemma gives average conditional mass at most c_d/d if q does not divide d (uniform projection), and at most q*c_d/((q-k)d) if q divides d. The latter uses that each prime contributes on one affine line only, which intersects each of the q-k avoiding lines once if transverse, or can coincide with one retained line if parallel. Both possibilities are bounded by the worst parallel case. Thus

$$
B_K+\sum_{q\nmid d}\frac{c_d}{d}
+\sum_{q\mid d}\frac{q c_d}{(q-k)d}<1
$$

is a sufficient exact obstruction despite unknown residual directions or factor primes. Scope: finite fixed L, prime q dividing L, one offset per distinct prime, complete known GCD strip / certified residual order counts, q-k>=1. This is not an upper bound on the full torus covered fraction. The result needs a peer and targeted empirical execution; the proof does not depend on assigning unknown residuals to known directions. Rank candidate q,k by exact inequality deficit, and scan all outstanding rows (including known-only additive >1) before requiring full factorization. The existing 35 fully factored rows all already pass q=2 and hence are regression controls only, not new counts. Stop if no improvements after this adaptive scan; don't simply widen q/K in hopes of extrapolation.

## Tracks 4–6: governance and theory guardrails

Issue #3 remains OPEN pending 65,145-row residual reconciliation, 10,163 exact archived Stage B GCD claims, recovered or explicit replacements for missing provenance, and historical exact-ID joins. Numerical replacements are separate from historical originals. Issue #4 remains OPEN pending original reciprocal branch/rank/root/convolution fixes on all specified rows, all-k derivations, actual prime assignment and unrestricted support/lift questions. More scoped local obstructions cannot justify a blanket merge.

For AP output multiplicity, the verified two-extra-slot minimum lives in the fixed retained AP family (q>=23, tilt m congruent to -1 modulo q but not equal modulo q^r); explore new partitions for other multiplicities only after this explicit minimum is retained. Actual prime-specific feasibility may fail even where abstract combinatorial lifts exist.

**No global proof claim and no default merge.** Prefer inexpensive certificates with a clear advancement in the finite ledger over mechanically expanding restricted CRT tables.
