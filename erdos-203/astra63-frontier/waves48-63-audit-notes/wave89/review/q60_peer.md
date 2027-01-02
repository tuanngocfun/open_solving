# Independent Q60 reconstruction

Four periods are certified by full direct-power GMP GCD and independent modular GMP route. Direct route trial-strips every prime through 22,000,000 (fresh Eratosthenes), recording all multiplicities. Both GCD routes agree exactly. The Python checker deterministically tests each known prime, exact joint order and valuation, and strict residual product identity. All remaining prime divisors exceed 22M > L; ascending divisor bins recover exact orders of residual primes without requiring their factorization and conservative AP capacities bound their number. This is not a replay of T01/T02's literal witnesses.

## Conditional CRT inequality

For modulus q a divisor of L, write g=gcd(e,q) for the order e of any one prime-event. Its mod-q projection is uniform on one primitive affine equation modulo g. Given a primitive direction n modulo q, the strip label n·x on that event ranges over q/h equally probable labels, with h=gcd(g,det(n,m)), where m is its primitive normal mod g. Indeed, reducing first modulo g, change coordinates by an invertible matrix with first row m; n is then a linear combination with the transverse coefficient equal to det up to a unit. A selected set of k excluded strips leaves at least q-k strip labels, so the ratio of conditional event probability to global event probability is at most min(h,q/(q-k)). This covers q=4 and g=2 as well as g=4. For unknown residual events use h<=g. Selected events projecting to a single selected strip are absent entirely; selecting the same prime in different moduli is permitted and still removes that event. Product CRT on coprime moduli multiplies these inflations; uniformity on a prime-event is inherited from its full finite torus equation. Sum inflated remaining event probabilities and residual bounds; if <1 the finite pure cover cannot exist. The code scans all nonempty normal groups and prefixes sorted by largest weight, selecting the least exact bound.

All four records use moduli (3,4,5), k=(1,1,3), normals ((1,2),(1,3),(1,3)). Selected primes along mod 3 and mod 4 are p=7 and p=5; along mod 5 are p=11,211 and the additional p indicated in q60_peer.json.

| L | known | tail | total |
|---:|---:|---:|---:|
|10090080|52303759/60540480|1/672672|4023373/4656960|
|10200960|25584877/30602880|1/1020096|25584907/30602880|
|10533600|321161/383040|17/526680|504701/601920|
|10810800|24069007/25945920|1/1081080|3438433/3706560|

The totals match the incoming synthesis, but its literal T01/T02 certificates incorrectly give k=(1,1,1), mod-4 and mod-5 normals (1,1), and zero residual tails. Those literal fields must not be accepted: p=5 has mod-4 normal (1,3), not (1,1). All four exclusions are nevertheless reconstructed soundly from the full public data. No claim about other periods or unrestricted global theorem.

## Reproduction

With REPO a pinned checkout at a188d1a and `B=$REPO/erdos-203/astra63-frontier/waves48-63-audit-notes`:
```sh
g++ -O3 "$B/wave86/review/direction_extra_a_gcd.cpp" -lgmpxx -lgmp -o direct
g++ -O3 "$B/wave85/review/council/promotion_modular_gcd.cpp" -lgmpxx -lgmp -o modular
./direct 10090080 10200960 10533600 10810800 > direct.tsv
./modular 10090080 10200960 10533600 10810800 > modular.tsv
python3 -B -O q60_peer.py --repo "$REPO" --direct direct.tsv --modular modular.tsv --out checked.json
```
