# A mod-36 and multi-line certificate for the bounded 53-smooth pure pool

**Result.** The worst of the 12 exact cover upper bounds is
**0.982461579496**, at representative `(0,0,0,0)`. The exact bound is

```text
135674011019806236170228125045237518434088239139170273
/ 138095996679500689725765410714700054528000000000000000
```

Thus the weighted escape mass is at least `0.017538420504`.
The certificate specifies 94 odd-coordinate anchors and the four
mod-36 anchors, selected on the raw pool without reverse peeling.
It is an independent construction, not a replay of unpublished
LP weights from the Neon report.

Scope: finite **pure** covers using primes with 53-smooth joint order
at most 100,000. The test uses all 2,506 rows, not just the peeled core.
There is no final-fiber pencil argument and no hybrid or unrestricted claim.

```sh
python3 erdos-203/combined-screen/tools/verify_mod36_smooth53.py --full
```

This replays all 10,503 eligible gcd indices, checks the prime/order data,
and verifies the integer probability vectors in
[`smooth53_mod36.json`](../data/smooth53_mod36.json). No LP solver is needed
for verification. The optional `--generate` path uses SciPy/HiGHS only to
propose rationalized weights; the proof is not a claim about LP optimality.

## Why the bound is uniform in the targets

Work modulo a common multiple of 36 and the joint orders. The base
measure is a distribution on the mod-36 pair, independent of the odd
primary coordinates `q ≥ 5`. Use uniform lifts to higher digits.

The base distribution avoids the target cosets of primes 5, 7, 13, and
19, with orders 4, 6, 12, and 18. The verifier checks these four linear
characters against modular powers. Translations modulo 36 attain all
24 offset pairs for 5 and 7. After fixing those offsets to zero, the
54 stabilizing translations act on the 216 remaining pairs, giving
12 disjoint orbits of size 18. For each representative the certificate
provides nonnegative integer point weights with total one billion.
Translating the measure back permutes each row's coset masses so their
maxima cannot increase. This argument does **not** normalize the
power-constrained hybrid variant.

For each odd coordinate the certificate lists chosen primes whose
projected mod-q lines have distinct directions. Delete those lines
at their actual offsets, whatever the offsets may be. With k≥2 lines,
the union has at most q+(k−1)(q−1) points, since each additional line
meets at least one earlier line. The complement has at least
(q−1)(q−k+1) points. Each line meets at least one deleted line (or is
itself deleted), so its conditional mass is at most 1/(q−k+1).
For k=1, transverse lines have mass 1/q and parallel lines have
mass at most 1/(q−1). Absence of a target coset causes no difficulty:
one can assign it an arbitrary dummy offset for these estimates.

The verifier computes the local linear character of every surviving
prime on the mod-36 quotient of its order. Writing g=gcd(e,36), the
base mass of a row is bounded by the largest coset mass on that
quotient, multiplied by g/e and by the appropriate odd-coordinate
inflations q/(q−k+1) (or the k=1 parallel factor). The factor g/e
accounts for the uniform digit lifts and the uniform odds before
inflation: a primitive linear form has equally many solutions at
every compatible deeper offset. The maximal cap is valid even if
the target does not occur at all.

Finally, let A and B be the summed caps for rows whose full orders
are respectively supported on {2,3} and coprime to 6. These two
unions use disjoint coordinates, so their union mass is at most
A+B−AB when A,B≤1. All mixed rows contribute their individual caps C.
The verifier computes A+B+C−AB in exact fractions for every orbit.
