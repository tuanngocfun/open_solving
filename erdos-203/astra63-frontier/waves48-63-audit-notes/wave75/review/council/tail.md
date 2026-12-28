# Independent cutoff-free tail council

**Scoped PASS; global HOLD.** Independent implementation `check_tail.py` verifies the exact same 192 GCD factorizations, using divisors of the exponent to compute the separate orders of 2 and 3, their LCM, and literal normalized slopes. Trial primality, distinct factor keys and exact factor products were checked; the low-order G1/G2 lists were empty except q=13 (p=4057,k=2; p=28393,k=42; p=15887,k=47) and q=17 (p=6359,k=11; p=13873,k=24).

## Necessary-only capacity bounds

Restrict to a finite cover of the full escape obligation solely by distinct primes of exact joint order e divisible by Q=q² (depth at least two), with slope in G1/G2. Write k=e/Q. For a compatible residue point, the conditional lift charge of a prime is at most 1/k; each primitive projected line covers at most q−1 of the (q−1)² escape points (in the two escape coordinates). Consequently the uniform escape dual requires total charge at least q−1, as in Wave 72. No claim is made for a system involving other slopes or shallower depths.

For fixed k, all distinct primes p of exact joint order Qk divide the integer G=gcd(2^(Qk)−1,3^(Qk)−1), and e=Qk divides p−1. Thus p≥e+1. If c such primes exist, their product divides G, hence (e+1)^c≤G; the largest integer satisfying this inequality is a safe upper capacity. The new check uses a stronger version: sort distinct p_i ascending and write p_i=1+j_i e. Since j_i are distinct positive integers and p_i is odd, j_i≥i, or j_i≥2i for odd e. Then

$$
 G \geq \prod_{i=1}^c p_i \geq \prod_{i=1}^c (1+e i(1+(e\bmod 2))).
$$

The rightmost product is increasing; use integer multiplication only to compute the largest c with product ≤G. This overcounts eligible G1/G2 primes, which is conservative. No factorization beyond the 192 pinned low-order factorizations is required.

For each q, let t=ceil(X/Q), where X is the exact cutoff in the pinned certificate. Include the known low primes k<t, and c(k) hypothetical slots at each k=t,…,t+w−1. Fill all further K slots without limit at k=t+w. Sort all fixed slots by increasing k. The largest possible charge of any actual K distinct primes is bounded above by the sum of the K largest hypothetical weights 1/k, filling beyond the finite slots with 1/(t+w). If this is strictly less than q−1 at K=K₀−1, no smaller cover can exist. This argument uses no top-digit minimality assumption, only distinct primes and the escape charge requirement. It is a relaxation, not an existence result.

| q | W75 lower bound | Width 8 basic capacity | Width 16 distinct/parity | Width 32 distinct/parity | Strict gap at last excluded width-32 K |
|---:|---:|---:|---:|---:|---:|
| 5 | 52 | 82 | 107 | 146 | 799741/41993952 |
| 7 | 108 | 153 | 196 | 273 | 2637197/179071200 |
| 11 | 250 | 329 | 404 | 547 | 343169/152108775 |
| 13 | 680 | 770 | 859 | 1032 | 8749589376211/887313518451360 |
| 17 | 670 | 795 | 919 | 1163 | 58490265641/23060776939200 |
| 19 | 738 | 882 | 1025 | 1307 | 38502331405/13952808821952 |

Width eight basic results agree with the cutoff specialist's six bounds; the stronger product capacity gives the same integers for width eight, with improved margins for q=5,13,17. At width 32, basic capacity yields 139,272,545,1031,1160,1307, so the distinct/parity improvement itself is nonnegative for each q. The window extension is exact but still a finite computation bounding an infinite tail by a uniform charge; it is not a uniform bound for arbitrary q.

## Tightness warning in source T07

The original T07 log prints `cofactor_tight_at_680=False` for q=13 yet its final summary prints PASS, because `cofactor_ok` is not a required assertion. The abstract multiset [2]+[60]*5+[59]*674 is an independently checked witness at K=680 with total charge 12+5/708 and satisfies the r-top-digit count constraints for r=2,3,5,59. This repairs tightness only for the unrestricted multiplicity abstract charge/top-layer-count model. It cannot represent actual distinct primes: the exact GCD for k=59 equals 1. Similar caution applies to the q17 abstract witness, since the actual capacity at k=42 is at most three. None of the reported cardinalities is sufficient for existence of a cover or establishes a global obstruction.

## Reproduce

From a pinned clone at the Wave 74 head:

```sh
b=erdos-203/astra63-frontier/waves48-63-audit-notes
for w in 8 16 32; do
  python3 -B -O /path/to/check_tail.py "$b/wave72/review/tail/low_order_certificate.json" "$w"
done
```

Separate logs `check_tail.log` (width eight) and `check_tail_extended.log` (16 and 32). No new prime list or private period queue generated. This result does not close Issue #3 or #4, does not establish B1–B5 and does not support default-branch merge of an unconditional theorem.
