# Wave 90 T03: independent realizability review

**Disposition:** PASS for the finite computational scope. No implication that Issue #4 is resolved.

Recompiled the published W89 independent C++ prime scanner (`g++ -O3 -Wall -Wextra -std=c++17`) at pinned commit `366e539b86d83561a62ef86555ddc678398558d2`. Fresh 1M and 50M runs were byte-for-byte equal to the published TSVs; results are `realizability_w90_1m.tsv` and `realizability_w90_50m.tsv`. Python W90 T03 live output agrees with the 1M TSV in all nine columns per five rows, the prime count, and the entire 12-witness list. Independently checked the 11 reported exact witnesses by trial-division primality, modular primary orders and exact multiplicative-order minimality.

Counts exclude primes 2 and 3:

| Limit | primes | q | q dividing joint order | primary exponent ≥2 | r1 exact neg1 | delayed | exact neg1 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1M | 78,496 | 23 | 3567 | 157 | 153 | 5 | 0 |
| 1M | 78,496 | 29 | 2813 | 93 | 81 | 6 | 0 |
| 1M | 78,496 | 31 | 2592 | 76 | 75 | 1 | 0 |
| 1M | 78,496 | 47 | 1700 | 35 | 37 | 0 | 0 |
| 1M | 78,496 | 53 | 1473 | 29 | 31 | 0 | 0 |
| 50M | 3,001,132 | 23 | 136250 | 5926 | 5479 | 238 | 6 |
| 50M | 3,001,132 | 29 | 107076 | 3747 | 3321 | 123 | 3 |
| 50M | 3,001,132 | 31 | 99759 | 3194 | 3017 | 106 | 2 |
| 50M | 3,001,132 | 47 | 65257 | 1393 | 1328 | 33 | 0 |
| 50M | 3,001,132 | 53 | 57615 | 1098 | 1042 | 22 | 0 |

Exact witnesses (q=23: 12171233, 13898947, 20452199, 36383563, 43803317, 44781967; q=29: 11240807, 17366651, 45267667; q=31: 22583501, 33852187) all have primary exponent r=2 and m=q²−1, with nontrivial reduction mod q. No exact witnesses at q=47,53 within 50M.

## Limits and review points

W90 T03 itself only scans the 1M census and checks a prescribed list of 11 50M witnesses; its TSV match flag checks only q-div-e and r≥2, not all field equality. Our independent complete scan provides the missing census coverage and actual all-column comparison. The verifier could also require that all stated p are <=50M, distinct, and proven prime directly, and enforce its 1M count and exact classes in the producer's overall status rather than relying on the separate validator.

These witnesses establish finite local existence for individual primes, not simultaneous actual-prime assignment, unrestricted shifts/replacements or full covering. Both PR #2 and Issue #4 remain HOLD/OPEN.
