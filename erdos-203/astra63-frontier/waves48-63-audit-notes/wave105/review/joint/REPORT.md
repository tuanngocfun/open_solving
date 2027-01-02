# Wave 105 Track 6 — independent joint-order audit

## Replay

Compiled the unmodified `w105_joint_order_engine.cpp` with `g++ -O3 -std=c++17 -Wall -Wextra -Werror ... -lgmp`. Ran `python3 -BO w105_joint_order_audit.py --engine <binary> --tsv w103_ultra_hp19_pool_5m.tsv --output replay.json`. Exit 0, reported PASS, 5.551 s overall / 3.385 s 5M, stock TSV exact equality 2190/2190.

## Independently established arithmetic

The independent Python implementation in `independent.py` uses an Eratosthenes sieve to 5M, modular exponentiation with the fixed period 1057002999212160000, exact order by factor stripping, direct arbitrary-precision integer-grid residues, and exact integer bitset masks for each fibre.

* The complete sieve produces 2190 qualifying primes, with exactly the supplied 2190 ordered tuples (prime, ord2, ord3, joint_order).
* Across each e=1..300, exact integer gcd(2^e-1,3^e-1) factored by trial division. All 82 distinct factors are <=6553, and the 300 complete factor-stripping checks and exact order membership hold. This validates the concrete census deterministically independently of the GMP probable-primality branch in stock code.
* The stock native replay yields M=119: 1998 / 1991, M=120: 2015 / 2009 on the row-major first 2000 points, respectively 45 columns / 50 columns. It reports 5005 centre tuples including the empty choice for each of {5,7,11,13}. Since all centres are available by M=12, strict exclusion at 119 also excludes all smaller caps by subset monotonicity. The transition at 120 is the loss of this specific exclusion certificate, not existence of any cover.

## New actionable finding: supplied TSV mismatch accepted

The wrapper `w105_joint_order_audit.py:143-149` includes a TSV only when the path exists, and never checks `engine_data["tsv_verification"]["exact_match"]`. Native `w105_joint_order_engine.cpp:536-550` reports mismatch without returning a failure, and the wrapper returns PASS.

Observed live run in `truncated_result.json`: the TSV consists of the exact header plus one valid tuple, but stock -BO reports `{"checked":true,"exact_match":false,"expected_count":1,"computed_count":2190}`, `verification_status=PASS` and exit 0. This does not invalidate the stock 2190-row census, which independently matches exactly. It does invalidate fail-closed claims for the reference input contract. A missing supplied path is silently ignored; native token-stream parser also does not reject malformed trailing data. Fix by strict header/row parsing, requiring exact end-of-input, and explicit checked/exact_match/count enforcement whenever a reference path is specified. Master regression invokes the wrapper at lines 201–208 and therefore currently fails to enforce this acceptance criterion.

A second scope warning: GMP's calls to `mpz_probab_prime_p` at engine lines 247 and 709 are not general deterministic primality evidence. The finite <=300 census is nonetheless deterministic after the independent trial-division check described above. The present engine should either explicitly document probable primality discovery and independently validate returned factors or use deterministic trial division for this small concrete pool.

## Decision

Numerical concrete census supported. Do not infer a cover at M>=120, nor unrestricted global exclusion. Require reference-verification gate correction for a fail-closed release; no new frontier exclusions claimed. Independent fan cross-check will be appended on completion.

## Fan arithmetic justification

For any proposed cover, fixing its centre choices defines the actual centre union U. Every noncentre contributes at most the largest cardinality of the intersection of one residue fibre with the residual S\U. Hence the cover's cardinality is bounded above by |U| plus the sum of these per-prime maxima; maximizing this upper bound over exhaustively enumerated centre choices remains a valid upper bound. Summing allows overlap, so equality or a bound over n is inconclusive. Independent execution uses exact integer masks and includes the empty choice; for the grids here residual nonemptiness is directly checked for every centre tuple. Singleton contributions are thus exactly 1 in these inputs (rather than an unsafe general assumption).

## Final independent fan result

`python -B independent.py` exited 0. The full seven 5M cases match every population, singleton, H, B, maximizer count. Both independent grids match all 10 reported order cap snapshots, plus five critical-bracket rows at M=118..122 (28 independent grid/cap evaluations). All 5005 centre choices each include the empty option, and no residual is empty. For cap 300 B=2473 (45 columns) and the other grid value is in `independent.json`; for critical 119→120 the independently calculated transitions are precisely 1998→2015 and 1991→2009. Concrete result PASS independent of native source.
