# Council peer: W93 Exp4 complete fixed-period gcds

**Scoped exact PASS; no exclusion or actual-prime cover proved.**

An independent second replay (`python council_power.py`) reads only the reported fixed-period factor lists and rationals from `power.log`. It does not import `power.py` or upstream arithmetic. It recomputes each gcd by Euclid's algorithm, tests reported factors by an Eratosthenes sieve, divides each factor out with exact `divmod`, verifies the reported multiplicities, and checks that the final residual is 1. It also multiplies the full factor lists back to the exact gcd. It obtains exact minimal orders by enumerating all divisors of L in increasing order, rather than reducing L by prime factors as in `power.py`. Fermat divisibility and both reciprocal sums are checked exactly with rational arithmetic.

| L | gcd bits | Distinct prime factors | Sum 1/(p−1) | Sum 1/joint order | Excess of joint sum above 1 | Verdict |
|---:|---:|---:|---:|---:|---:|---|
| 55,440 | 489 | 55 | 281857/266112 | 21493/18480 | 3013/18480 | exact PASS |
| 65,520 | 506 | 56 | 230569/224640 | 4519/4095 | 424/4095 | exact PASS |

For any prime p dividing both 2^L−1 and 3^L−1, the smallest orders of 2 and 3 exist and divide L, and conversely. Thus these lists exhaust the prime set for the **two fixed periods only**; multiplicity is checked but not counted twice in reciprocal sums. The two factors 110881 and 332641 are both prime (sieve verified), and their product is the composite 36883566721. This resolves the previously reported composite remainder for L=55,440.

The two exact complete joint-order sums exceed 1. This is a failure of the strict necessary-condition exclusion bound, **not** a demonstration that any residue assignment produces a cover; it does not prove simultaneous realizability or exclude either period, and does not close a global proof or issues #3/#4. The source helper's missing nonunit rejection (e.g. base 0 mod 7) remains a separate defect outside the scoped arithmetic. Earlier Capelli and mutation findings are not independently re-run by this peer check; the independent primality, factor, and order replay corroborates the complete-factor claims only.
