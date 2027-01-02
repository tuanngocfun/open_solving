# Wave 103 council — ledger/governance cross-check

**Verdict: preserve both scoped registers; 0 new full-pool fixed-period exclusions demonstrated in W103. HOLD PR #2; Issues #3 and #4 OPEN.**

Direct JSON set comparison of the prior review branch files `wave101/review/finite_ge100_register.json`, `wave102/review/finite_beyond_ge100_register.json`, and current `w103_hybrid_coupled_report.json`, `w103_gate_v3_positive_fixture.json`:

* W101 prior set 160 and new set 397 have empty intersection and union equals canonical set 557 exactly. W102's 32 distinct IDs are disjoint from canonical 557. No basis to revise 557/557 or 32/32.
* Four W103 coupled fixed-list cases are **three distinct period IDs, all already in canonical GE100**: 10,004,400; 10,208,880; 10,462,320 (two cases). Every associated W103 pinned P_L entry is explicitly `exact_completely_factored=false`. The fixed-list finite bound is useful but not itself a full-pool certificate, and even a full-pool correction does not add IDs. Do not count four new periods or infer arbitrary K-subset exclusion.
* Gate v3 positive fixture IDs 11,060,280, 11,302,200, 11,466,000 all belong to W102's already ratified 32. A replay of these or all 32 is strengthened verification, not new exclusions.
* The dense ultra_hp19 experiment counts finite eligible primes ≤5M, not full G(L), and the strict order-thinned bound B=1,759 at n=2,000 applies to a restricted pool of only 24 primes, not the complete pool. The 1M/5M dense pool barriers are upper bounds exceeding n, not witnesses of covering.
* W103's concrete L12 and L60 Lean statements certify explicit lists (prior tiny arithmetic), not additional GE100/Beyond-GE100 register rows.

N17=12,252,240 and N19=232,792,560 belong to neither canonical register, and W103 does not replace the already recorded exact pure-cover exclusions. W102 council had independently verified the 16 factorization registers and prior numerical values: N17 192 primes, 2,432 bits, line bound 69743/70720<1 and r-primary 93511/165888<1; N19 322 primes, 4,697 bits, r-primary 71495179/119439360<1. Four of the register IDs divide N19; the prior pure-period divisor transfer remains as before. No W103 evidence revokes these limited results, and their prior fan-optimizer status SKIPPED_MISSING_SOURCE is not a claim of openness under every method.

Exact prior historical 748 remains UNKNOWN_UNSUBTRACTED; original Batch1B remains NOT_EXECUTED. W103 H3 retains 48/48 local survivors and does not complete uniform actual-prime transfer. Scoped release of diagnostic/verification progress is compatible with the HOLD on merge and both issues.
