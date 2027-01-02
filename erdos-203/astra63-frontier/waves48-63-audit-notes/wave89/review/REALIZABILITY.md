# Independent realizability scan

The W89 T03 script emits literals rather than performing the stated scans. We implemented and ran a deterministic full sieve on p in [5,N], for N=1,000,000 and 50,000,000, then computed exact powers for q=23,29,31,47,53. Let n=(p-1)/q^v, A=2^n mod p, B=3^n mod p. Decrease Q=q^v while both A^(Q/q) and B^(Q/q) equal 1. Then Q=q^r is the q-primary part of the joint order (not necessarily the q-primary part of p-1). For Q>1, the projection onto order q has m=-1 exactly when A^(Q/q) != 1 and (AB)^(Q/q)=1. In this case A has exact order Q, and B=A^m uniquely defines m. The exact m=-1 modulo Q condition is AB=1. We recover each m by direct discrete log in this q-group for qualifying r>=2 cases.

Replay:
```sh
g++ -O3 -std=c++17 realizability_peer.cpp -o /tmp/realizability_peer
/tmp/realizability_peer 1000000
/tmp/realizability_peer 50000000
```

TSV W rows: q, p, Q, m, exact-neg1 flag. S rows: q, q|p-1 count, q²|p-1 count, q|joint-order count, r>=2 count, r=1 neg1 count, first r=1 prime, r>=2 delayed count, r>=2 exact-neg1 count.

|q|1M q divides e|1M r>=2|1M delayed|50M delayed|50M exact neg1|first exact|
|---:|---:|---:|---:|---:|---:|---:|
|23|3567|157|5|238|6|12171233|
|29|2813|93|6|123|3|11240807|
|31|2592|76|1|106|2|22583501|
|47|1700|35|0|33|0|none observed|
|53|1473|29|0|22|0|none observed|

Counts agree with the supplied pasted text for the 1M scan, and the ZIP synthesis's 50M reported exact-neg1 witnesses and q47/q53 delayed counts. The ZIP T03 literal 1M e-divisible count is incorrect for q=23,29,31 and r>=2 count incorrect for all five q. Correct first delayed examples q23 p259211 m298 mod529; q29 p23549 m231 mod841; q31 p297911 m23931 mod29791; q47 p2306197 m986 mod2209; q53 p7112389 m1430 mod2809. This proves finite local existence, not joint compatibility of primes in an entire cover. Issue #4 remains open.
