# Wave 107 v2 track 8 census — RELEASE finite data; HOLD generic producer gate

Compiled original source with g++ -O3 -std=c++17 -Wall -Wextra -Werror -lgmpxx -lgmp. Full 100,000 run took 288.879s under concurrent audits and produced both TSVs byte-for-byte identical to the package. No order/post residual/unfactored failures. Independent verify.cpp reconstructs every G(d) via LTE from the claimed minimum orders and exact base multiplicities; compares against freshly computed GMP gcd from incrementally generated powers, without invoking producer factoring code. All 100,000 GCDs equal, all 14,856 distinct prime factors deterministically trial-divided by primes up to sqrt(p), and all minimum joint orders checked via prime divisors. All five stats checkpoints agree. At 100k: 254,441 distinct (d,p) pairs; 267,194 sum of p-adic valuations, maximum p=2,839,915,919, raw gcd 605 bits at 98280, pre-new residual 71 bits at 88740. One 71-bit cofactor's factors multiply exactly and appear in the ledger, all individually verified prime. Track6/7 60k pools both identical to independent sorted census subset (9299); 35k pool 5713 exact.

Profile.py verifies summary hashes and all profile statistics under -B/-BO: heavy labels 12, 18, 36 mean d mod 36 with zero encoded as 36; not gcd(d,36), which would also include d=24 mod36. At cap100k 3419/14856 are in those residue classes, not an unrestricted density theorem.

Negative producer CLI: M=0 returns exit 0 with only header; sharing both output paths returns exit 0 with corrupted output; stock main returns zero even when nonzero post-strip/order/unfactored counters. These are generic gate weaknesses, not counterexamples to pinned finite census. Stock source includes probabilistic fallback for >deterministic bound, but no such call is needed for validated dataset; independent certificate avoids probable primality entirely.

Reproduction (from review/census; replace INPUT with unpacked input path):
```sh
g++ -O3 -std=c++17 -Wall -Wextra -Werror verify.cpp -lgmpxx -lgmp -o /tmp/verify_census
/tmp/verify_census INPUT/track8_census_100k/track8_census_100k.tsv > independent.log 2> pool60k.txt
g++ -O3 -std=c++17 -Wall -Wextra -Werror INPUT/track8_census_100k/track8_census.cpp -lgmpxx -lgmp -o /tmp/stock_census
/tmp/stock_census 100000 replay.tsv big.tsv > stock.log
```
Run python -B profile.py INPUT and python -BO profile.py INPUT; both run under -B and -BO with exact same log. Replay files omitted as they byte-match original except the separately generated sorted pool, also byte-matching both package pools. SHA256s retained.
