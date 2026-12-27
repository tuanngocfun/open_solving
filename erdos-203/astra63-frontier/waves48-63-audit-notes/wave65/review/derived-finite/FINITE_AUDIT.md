# Wave 65 finite replay review
Status: Issue #3 remains OPEN; no global Erdős #203 claim.

## Missing D1 evidence
The supplied Wave65 ZIP contains no 625-row, 14-column D1 ledger, generator, or 12 independent GMP spot-check outputs. The arithmetic `27500 + 625 = 28125`, `32031 - 28125 = 3906` is consistent, but the new rows are reported, not verified from the supplied artifact. Request the actual rows, input queue hashes, factorization and bound evidence, and checker outputs.

## S17 structural checks
Original portable script reproduced 191/191 stored-row arithmetic checks and original aggregate 999443; Wave64 input gate reproduced 8/8 unit checks and 18/18 pinned file identities. The original script accepts a negative qR with correspondingly adjusted qTot, non-hex G_hex, and negative bits/nz/tcap. Each corruption of the first actual S17 record passed `OVERALL=PASS` in independent tests. The derived shape checker rejects all three actual mutations and passes the original 191 rows, and 10/10 separate unit checks. It also rejects duplicated/noncanonical input IDs, duplicate prior rows, truncations, malformed hex, G bit-length inconsistency, and inconsistent zero residual metadata. It requires explicit AST source paths rather than silently auditing itself. It does not reconstruct GCD, prime census, bounds, or historical S18/S19 source ledgers. No claim of semantic proof-gate closure.

Replay the derived checker with the same first seven positional arguments as the supplied portable checker, plus explicit stage and GCD source files:
```sh
python3 -B -O verify_s17_in95_w65_shape_checked.py \
  <s17_in95_100.txt> <s17_in95_100_sb_w64.tsv> <s17_ge100.txt> \
  <s17_sb_closed_cumulative_w62.tsv> <s17_sb_w63_half1_closed.tsv> \
  <s17_sb_w63_half2_closed.tsv> <new-extremals.txt> \
  <stage_b_s17_gmp.py> <verify_gcd_indep_gmp.py>
python3 -B -O test_s17_shape_checked.py
```

## S20 new 100 rows
The new 100 IDs are exactly the first 100 of the old 6,176-row remaining Stage B queue; they are unique and disjoint from previous 200 closures and GE100/in95 classes. Exact aggregate: 304490 + 22092 + 200 + 100 = 326882 closed, 6076 Stage B unresolved, and 6451 total unresolved (181 GE100 +194 in95 +6076 Stage B). Worst new total is 5187515/5505192 at L=11010384.

Independent C++ checker (different from archived split-GCD implementation) verifies all 100 stored-G rows. It regenerates a prime sieve through 22M, strips known primes directly from the stored G, computes each exact joint order, then enumerates divisors of L in ascending order; gcd strips exact-order residual support and counts the smallest possible arithmetic-progression representatives, matching qS, qR, nz and tcap exactly. Since p>22M>L, p does not divide L, and LTE guarantees no extra p-adic multiplicity between a minimal joint order and its multiples dividing L; thus the full-power support computation is consistent with the original order-specific gcd cap. Independent direct full GMP GCD was checked for L=11009952 and 11010384. Other G entries are conditional on the supplied hex unless independently replayed.

```sh
g++ -O3 -std=c++17 -Wall -Wextra independent_s20.cpp -lgmpxx -lgmp -o independent_s20
./independent_s20 <s20_sb_w65_batch1_100.tsv>
```

The overall Issue #3 closure gates remain the integrated proof-grade input/schema checks, complete semantic D1/GT1 bound verification, the 11 missing historical raw S18 shards, and batched complete replay; neither this patch nor the S20 batch closes them.
