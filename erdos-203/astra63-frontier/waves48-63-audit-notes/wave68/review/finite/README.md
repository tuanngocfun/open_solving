# Issue #3 — HOLD

P0: W68 run_replay uses g_full % G_int == 0 instead of equality after removing the known cutoff factors. Authentic pinned L=2430234 has residual 55123030142539=5670547*9720937 (joint-order charge 5/2430234). Changing only residual/closure fields to G=1, status FREE_EQ_1, zero residual charge and consistent margin passes W68 with exact_gmp=1. The independent executable reproducer runs actual GMP, retains the authentic known/saving pin and demonstrates that the prior W67 exact checker accepts the authentic row and rejects this mutation. Restore exact stripping and n_stripped equality, not simply more structural tests. The current preflight discards n_stripped. D1_7 genuine header differs from the W68 expected header; do not silently reinterpret legacy rows. Sample count 1 or 7 of 10 selects two endpoints; empty track list accepted. Stage-B pmax-only cap is not the tight progression product bound used in prior independent replay; non-default pmax is ignored by index generator. Keep proof and diagnostic paths separate.

S17 genuine mismatch: fresh exact GMP at L=10328400 yields 798-bit GCD, 64 stripped primes, residual 48199201, qS=44141/45904, qR=1/3442800 and total=206911/215175 (<1). Historical qR=287/344280, total=662689/688560 (<1); difference exactly 1/1200. It is a conservative historical overbound, not proof of false closure; mechanism attribution to omitted e=1200 is reported, not separately traced end-to-end.

S18: root reran original W68 producer/provenance entrypoint using the actual W67 dependencies, regenerating 877,656 CNT_E lines, 8,690,536 bytes with exact pinned SHA256 e3c4728f680416e5a9ec5d8d2f86466c1454c7d14204075ea24778c4e789e893. All ten new rows match all 90 non-timing fields. Independent finite reviewer also recomputed full direct GMP GCD, all qS/qR/nz/tcap/closure fields using an independent Eratosthenes sieve (1,389,259 eligible primes 5..22M) and progression product bound; 10/10 pass. Exact qTot:

| L | qTot |
|---:|---:|
|10358040|2473073/2589510|
|10364640|30501/31408|
|10364760|220355/230328|
|10366560|3332597/3455520|
|10368000|413623/414720|
|10368540|5026877/5184270|
|10369800|1102777/1152200|
|10370880|10156513/10370880|
|10371240|2541779/2592810|
|10371600|10079441/10371600|

S18 cumulative independent regenerations 30/875, not new closures. D1 27750/32031 and S20 326982/333333 unchanged. 845 S18 rows still outstanding. Root reran 3/3 existing W67 strict producers, 590/590 S18 unit checks and 46/46 malformed-input checks, no new C++ fix in W68. The W68 provenance checker does not enforce fixed external digest, 33 unique entries, or exact unique [10,20) output IDs; authentic file checks pass but empty manifest or duplicate records could overstate coverage. The 688-target queue was located and verified privately; no upload of the private archive member (see provenance).
# Final original replay-suite re-run

Root ran original `test_replay_semantic_w68.py` with the actual W66/W67 dependencies and `python3 -B -O`. 19/19 shipped tests pass, 476/476 structural preflight, 10/476 sampled rows labeled exact by source. That label is not valid for D1 residual equality (see independent countermodel). S17 191, S18 187, S19 106 structural preflights. This successful suite is not proof: the separate genuine L=2430234 false acceptance demonstrates the missing invariant. Original combined gate blocked by absent GP; portable pinned primality proof completed separately. No change to HOLD.
