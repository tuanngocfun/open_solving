# Independent third council — restricted arithmetic mass cutoff

**PASS, scoped.** A third standalone implementation, `mass_peer.py`, independently recomputes every one of 8,000 low-order caps, every mandatory-line count, each exact offset and integer bound. It does not import either other arithmetic script.

## Exact support

Let e=qk and p>3. First compute the exact common GCD of 2^e−1 and 3^e−1. For each distinct prime ell dividing e, remove repeatedly all common factors with gcd(2^(e/ell)−1,3^(e/ell)−1), using modular residues to avoid huge intermediate integers. Any proper common order divides at least one e/ell; every exact e prime survives these removals with its whole valuation. Filter the remaining integer for directions 0, infinity, +1, −1 by gcd with 3^k−1, 2^k−1, 3^k−2^k, 6^k−1, respectively (or their residues modulo the remaining integer). Thus its prime support contains precisely the eligible exact-order primes in that direction; no finite prime-size cutoff or primality assumptions needed.

Each such prime is odd and 1 mod e, hence 1 mod lcm(e,2). If c distinct such primes divide the filtered integer G then their product is at least the product of the c smallest distinct positive integers >1 in that progression. Increasing the product until it exceeds G safely upper-bounds c, regardless of factorization or integer primality. Multiplicities only increase G. Distinct k and directions correspond to distinct exact-order support.

## Exclusive fiber charge

Independently enumerated every projected cell and confirmed every prescribed line has at least one cell lying exclusively on it (under the fixed four-family support). If a finite periodic cover uses only primes with q|e_p and projected lines from that support, each distinct prime occurs at most once, a common period is divisible by q and every e_p, and no other projected lines participate, then per-prime conditional measure on a cell on its projected line is q/e_p=1/k. This is the ratio of sizes of fibers of surjective group maps of order e_p and its quotient of order q; an empty coset gives zero. At an exclusive point all other prescribed lines contribute zero. Union bound on one exclusive fiber per line implies sum of 1/k >=1 for primes assigned to that line. Each distinct prime is assigned to exactly one line, hence summation across all L mandatory lines in a direction requires sum of 1/k >=L.

For a direction with N distinct primes, and c_k an upper bound on all eligible distinct primes at order qk, we charge every prime at base 1/501 plus a correction only if k<=500. The correction 1/k−1/501 is positive for k<=500. The tail k>=501 never exceeds the base. Thus

`L <= N/501 + sum_{k<=500} c_k*(1/k-1/501)`.

The correction is global across the direction, not reused on every line. Taking exact rational ceil gives a necessary integer lower bound; separate direction counts can be added because a prime's direction is unique. The 8,000 caps and all offsets/rational-ceil values match the prior calculation:

| q | slope 0 | infinity | slope +1 | slope −1 | total |
|---:|---:|---:|---:|---:|---:|
| 17 | 4495 | 2991 | 6509 | 2002 | 15997 |
| 19 | 5502 | 3989 | 6509 | 2001 | 18001 |
| 23 | 7514 | 6011 | 6507 | 1996 | 22028 |
| 29 | 10518 | 9010 | 6506 | 1995 | 28029 |

Reproduce from this directory: `python3 -B -O mass_peer.py --reference bridge_peer.json --out mass_peer.json`. Actual run exited 0 and printed `PASS 8000 {'17': 15997, '19': 18001, '23': 22028, '29': 28029}`.

These bounds exclude only sparse realizations of the fixed four-family projected template on the stated arithmetic finite-period model. They do not imply those cardinalities suffice, a universal lower bound for all covers, or global nonexistence. Allowing other projected directions or primes with q not dividing e_p destroys the exclusive-cell charging argument as stated. Keep Issue #4 OPEN.
