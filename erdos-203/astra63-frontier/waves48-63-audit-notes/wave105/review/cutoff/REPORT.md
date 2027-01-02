# W105 cutoff-free H(40x50) independent audit

## Verdict

**Numerical conditional mathematics: PASS. Standalone receipt contract: HOLD.** The package's 16 witness checks pass but do not establish the universal upper-bound classification by themselves. Independent certification below supplies the missing exhaustive arithmetic, conditional only on an externally established external-prime budget. No unconditional K bound has been obtained; no new canonical period exclusions follow.

## Reproductions

1. `python3 -BO w105_cutoff_free_receipt_verifier.py --heavy-tsv w105_heavy_weights.tsv --witnesses w105_cutoff_free_witnesses.json --out ../review/cutoff/stock_replay.json` completed in 5.320s, exit 0, 16/16 witnesses, drop +3.
2. Byte SHA of the W105 heavy TSV equals the previous independently certified W104 heavy TSV (`d7a5dcea56b24d9a24425dbabbaf33964e1897606e224671bd2f18df31cd214d`). I freshly obtained the earlier factorization and primality evidence from exact commit `41bc2c7ea236f38e52e2500b0f0f88014c3edd4e`, and replayed `verify_pinned.py` with the W105 TSV: **3910 classes, 3887 unique normalized values, 5170 heavy primes, 5488 primality nodes, exit 0**. Full integer factor products, deterministic MR64/Lucas primality, normalized-difference equality and all weights/hits were checked. This is a replay of earlier proof evidence, not regeneration of factor searches. W105 itself does not contain these proof files.
3. Independently regenerated every listed maximum full-grid fibre weight using Python arbitrary-precision modular residues (groups.py): 5170/5170, 962 weight>=3, excess 9746, 1,760,262 collision groups, 4,012,864 incidences. Three base-heavy counts are 48/30/29.
4. Obtained candidate base pools from exact prior commit's topk/gcd_inputs.txt; independently recomputed GMP GCD of two huge integers, trial-divided every listed prime to sqrt, rejected duplicates and divided out every valuation until remainder **1**: 76/41/40 distinct primes; 916/429/424 GCD bits. Singleton counts are therefore 28/11/11 (50 distinct incidences). Exact independent base replay in exact_base.cpp and log.
5. Independent C++17 sparse group scan uses all 5,005 assignments (including zero/empty residue options for every center), picks residual maxima of each fibre after deleting center union, and sums top-K residual weights with an external baseline of 1 for nonempty residuals. Both bounds for each case reproduced (scan.cpp, scan_fast.log). Compiled `g++ -O3 -Wall -Wextra -Werror scan.cpp -o /tmp/w105scan_fast`; 5.471s; all 8 pairs match.

| L | q lower | cap | Kmax | B(Kmax) | B(Kmax+1) |
|---:|---:|---|---:|---:|---:|
|10004400|1000|200k|46|1996|2001|
|10004400|1000|all|46|1996|2001|
|10208880|1000|200k|74|1996|2000|
|10208880|1000|all|74|1999|2003|
|10462320|500|200k|62|1998|2003|
|10462320|500|all|62|1998|2003|
|10462320|1000|200k|75|1997|2001|
|10462320|1000|all|74|1996|2000|

The maximum over all states is monotone in the number K of external primes permitted; hence strict bound at Kmax and first threshold crossing at Kmax+1 give the specified threshold of this upper-bound method, not the minimal actual covering number. Primes outside the exhaustive heavy list cannot collide on the grid: if they did, they would divide one normalized difference in the complete factor ledger. Thus each contributes at most one for a nonempty residual T, zero for empty. Top-K exact heavy excess over that baseline is a valid upper bound for any permitted external set. Sum of maxima may overcount overlapping points, so crossing 2000 does not prove a cover. The set of primes extending the base pool is not proven to have size <=Kmax. 
   
## Blocking contract issue (not a numerical refutation)

`w105_cutoff_free_receipt_verifier.py` loads the pinned TSV and checks summary counts at lines 74–136, then evaluates only declared witnesses at lines 173–316. It hard-codes expected 8 pairs and singleton counts; the declared witness's base tail becomes its own declaration minus independently computed heavy contribution, then checks equality with hard-coded singleton count. It does not check underlying primality, normalized-difference product completeness, full exact base GCD, or enumerate every center assignment. A witness that attains a small bound is not itself proof of a global upper bound; the output `EXHAUSTIVE_CONDITIONAL_BOUND` is too strong as a standalone verification receipt. W105 hashes prove byte identity of the census, not the mathematical completeness of its inputs. The present independent evidence resolves the **specific** published values, not the generic contract. Recommend shipping a deterministic exhaustive proof payload or binding the exact prior proof artifacts and replaying them, with the independent all-center scan and exact base factorization, before classifying it exhaustive. Also use strict type/range/schema checks instead of int coercion and include an explicit center convention.
