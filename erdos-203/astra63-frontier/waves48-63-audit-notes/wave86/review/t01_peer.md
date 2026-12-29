# T01 independent peer replay — PASS (12/12 strict finite exclusions)

Pinned predecessor: `a433e534a5a64e7676dff765343410f8248e9124`. Received Wave 86 ZIP SHA-256 `64e794db5effdd5783e0c40b77ecdebb4aedd6f7febed13b380ee386c9887c8e`.

The independent C++ program computes the full direct GMP gcd of $2^L-1$ and $3^L-1$, then uses an independent Eratosthenes sieve to strip every prime at most 22,000,000 directly from that gcd; it does NOT use the source census to select factors. The Python replay checks exact product reconstruction, trial-divisibility primality, exact valuations and minimal joint orders. It directly factors all five nontrivial residuals by deterministic trial division (7/12 have residual 1). This is stronger than the source's safe AP-bin cap. Every prior block witness is checked for disjointness, exact order and full primary rank using brute discrete logs rather than the source BSGS. The exact union bound within each Cartesian block is $1-\prod(1-1/e_i)$; across disjoint blocks we use only the union bound. All 12 bounds match the new synthesis and are strictly below 1.

| L | Remaining prime factors (p, joint order) | Strict upper bound |
|---:|---|---:|
| 10071600 | (25491219601,335720) | 14524691/15107400 |
| 10940160 | (37863211,85470) | 2257987/2344320 |
| 10741500 | none | 1150469/1193500 |
| 10884720 | none | 2249377/2332440 |
| 10064340 | none | 2689133/2787048 |
| 10441200 | none | 172763/178992 |
| 10082160 | (27725941,2520540) | 19378125793/19962676800 |
| 10684080 | none | 20560431989/21154478400 |
| 10553400 | (31660201,5276700), (98498401,1758900), (105534001,879450) | 28422643/29224800 |
| 10187100 | (70177801,1131900) | 49553851/50935500 |
| 10177200 | none | 3925844837/4030171200 |
| 10414800 | none | 4018003511/4124260800 |

Reproduce:

```sh
g++ -std=c++17 -O3 t01_peer_gcd.cpp -lgmpxx -lgmp -o /tmp/t01_peer_gcd
/tmp/t01_peer_gcd 10071600 10940160 10741500 10884720 10064340 10441200 10082160 10684080 10553400 10187100 10177200 10414800 > /tmp/t01_peer_gcd.tsv
python3 -B -O t01_peer.py --repo /path/to/pinned/checkout --inventory /tmp/t01_peer_gcd.tsv --out /tmp/t01_peer.json
```

Artifacts `t01_peer_gcd.tsv`, `t01_peer.json` record the actual exact replay. Source review note: the unused fallback `try_deterministic_factor_bin` calls unbounded trial primality on the remaining cofactor before testing its size limit, so reuse on huge cofactors can be prohibitively expensive. This path was not needed for these 12 strict AP-capped results. The source's known-order check checks powers but relies on the pinned complete census for minimality; this independent pass addresses it directly.

These are 12 finite-period exclusion certificates, not a proof of the historical census or unrestricted Erdős #203. No claim to resolve issues #3 or #4.
