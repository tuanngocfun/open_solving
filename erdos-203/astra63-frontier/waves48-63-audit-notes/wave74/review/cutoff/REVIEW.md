# Independent Track 03 math and exact-order audit

**Scoped PASS, global HOLD.** The submitted Track 03 checker returned PASS, including live replay of 192 exact GCD factorizations. Its additional case fractions and CRT partitions are hardcoded, however; they do not parse or derive the low-order list from the pinned certificate. The independent script in this directory verifies all 192 exact factor products and trial primality, computes individual multiplicative orders of 2 and 3 then the LCM, derives the G1/G2 list from the normalized slope, independently constructs coprime CRT connected components, and checks exact bounds.

## q=17 cutoff-free bound

In the finite, inclusion-minimal cover of the full projected escape obligation using distinct-prime depth-at-least-two G1/G2 cosets only, write $Q=289$, $k=e_p/Q$. The exact GCD certificate enumerates all low $k<42$ for primes of any magnitude. The only G1/G2 primes in this list are $p=6359$, $k=11$ and $p=13873$, $k=24$. Other G1/G2 primes have $k\ge42$.

The escape-set dual requires total weight $\sum 1/k\ge16$. If the selected cover has at most 669 primes, each of the following upper bounds is valid:
- Neither low prime: $669/42=223/14<16$.
- Only $k=11$: $r=11$ in the period of an inclusion-minimal cover forces at least 10 other selected primes with $11\mid k$, since its highest 11-adic layer has at least 11 lines. The highest layer may be higher than that of the low prime: in that case there are at least 11 others, more than needed. Their $k$ are at least 44. The resulting bound is $1055/66<16$.
- Only $k=24$: maximum 2-adic depth is at least 3. At least one other selected prime has $8\mid k$, hence $k\ge48$. Bound $5357/336<16$.
- Both present, choosing ten extra multiples of 11 and one extra multiple of 8 disjointly: bound $59135/3696<16$.
- Both present with a shared chosen row: that row has $88\mid k$, $k\ge88$; nine other multiples of 11 remain. Bound $3694/231<16$.

In every case the margin is strictly positive, as in the independent log. The top-digit cofactor lemma is appropriate for both $r=2,11$ because $r\ne q$: varying lifts modulo $L/r$ does not change the projection modulo $Q$. A nonminimal cover can first be reduced to a minimal one; absence or presence cases then apply to that minimal subset. Thus $K\ge670$ is necessary under the restricted pure G1/G2 family, without a numerical prime cutoff. It does not include arbitrary depth-two slopes, shallow depth cosets, or all global compatibility constraints. The positive upper bounds at $K=670$ do not show a cover exists and are not obstructions: they only mean this particular estimate no longer contradicts the required charge.

The prior $q=13$ bound $K\ge680$ was also reverified with exact positive deficits $2/1239$ and $16747/58233$ for the two cases at $K=679$ (the high-prime case $r=47\ne q$).

## Five CRT component gains

All five submitted component partitions arise directly from the complete low-order list, using a graph joined by shared prime divisors of $k$. Distinct components have coprime LCMs. On each fixed compatible base point modulo $Q$, lift coordinates separate by CRT; the uncovered lower bounds for each component multiply. Compatibility failures can only weaken the cover. Exact results:
- $q=11$, any depth-two: $2/33$.
- $q=13$, G1/G2: $460/987$.
- $q=17$, any depth-two: $559/1386$.
- $q=17$, G1/G2: $115/132$.
- $q=19$, any depth-two: $98813/117990$.

All are strict gains over a single union bound, but only on the enumerated low-order sets. Adding larger orders can enlarge and connect the components. The $q=13$ unrestricted low-order set has no positive CRT product bound (one component's nominal charge exceeds one).

## Reproduction

Run from the repo root:
```sh
b=erdos-203/astra63-frontier/waves48-63-audit-notes
python3 -B -O "$b/wave74/review/cutoff/independent_cutoff.py" "$b/wave72/review/tail/low_order_certificate.json"
```
Original and independent logs are separate. No new GCD range or extra periods are claimed.
