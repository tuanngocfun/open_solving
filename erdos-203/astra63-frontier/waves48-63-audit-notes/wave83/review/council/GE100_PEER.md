# Wave 83 GE100 independent council peer — scoped PASS

**Method:** re-read the three public target lists (557 distinct IDs), verified all
13 IDs against these lists and their shard labels, and reran full GMP GCDs in
a third implementation (`mpz_mod` pre-reduction followed by `mpz_gcd`).
All 13 lines of output match the independent direct-GCD specialist file byte
for byte. The exact integer GCDs also match the live Wave 83 preflight report.

The separate Python peer computes each individual base's multiplicative
order by enumerating divisors of the prime's p−1 in ascending order, with
trial-division primality. It takes the LCM, checks e divides L, and verifies
the product of all recorded prime powers equals the complete GMP GCD. There
is no omitted residual. For matched primes, a rectangular enumeration of the
products of powers of generators 2 and 3 in the product group gives exactly
e_p e_q distinct pairs; this is independent of the specialist's lattice-minor
criterion and source's cyclic quotient test. All matched pairs are disjoint
by prime, and all exact rational masses, overlap discounts and final bounds
agree with both the specialist and live source.

If two matched nonempty cosets have product-surjective maps, their intersection
has density 1/(e_p e_q), so their union has density at most
1/e_p+1/e_q−1/(e_p e_q). If a predicate is empty, the expression is still at
least each individual density. Summing disjoint pair groups and singleton
primes is a valid uniform union upper bound. All 13 bounds are strictly below
1. This covers only pure finite-period systems with eligible joint orders
dividing the specified L, not arbitrary periods/global hybrid covers.

The four residual prime values beyond 22M were independently trial-division
certified: 24536401/350520 and 140208001/701040 (prime/order) at L=10515600;
32544331/248430 at L=10930920; 22515001/142500 at L=10260000. All valuations
are 1. The other ten GCDs have no residual prime beyond 22M. Thus the
source's use of MR probable prime beyond its deterministic range has no
impact on these records. For future data, a probable composite residual
cannot be charged as a single prime to prove a strict upper bound. Require
primality certificates or conservatively AP-cap uncertified order bins
including all multiplicities; prefer the source's already-reported pure
AP-cap result where strict.

**Result:** 10 newly excluded + 3 prior pilots, 13/557 cumulative scoped
exclusions; 544 outside the verified pilot. This is not a claim about
historical missing-ID ledgers, nor does it repair old provenance. Issue #3
stays OPEN; PR #2 stays HOLD. The source's prose GCD expression should be
corrected to gcd(2^L−1,3^L−1).

Reproduce (from this directory):
```sh
gcc -O3 -Wall -Wextra ge100_peer_gcd.c -lgmp -o /tmp/w83_peer_gcd
/tmp/w83_peer_gcd 10057320 10515600 10932480 10467600 10608840 10701900 10443840 10632600 10930920 10292040 10455984 10260000 10167300 > /tmp/w83_peer_gcd.txt
cmp /tmp/w83_peer_gcd.txt ../ge100/direct_gcd.txt
python3 -B -O ge100_peer.py --repo CHECKOUT --review .. --gcd-file /tmp/w83_peer_gcd.txt --out /tmp/w83_peer.json
```
