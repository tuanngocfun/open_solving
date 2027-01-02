# Wave 105 independent mega-swarm — verdict

**HOLD PR #2; keep Issues #3 and #4 OPEN.** RELEASE only specifically independently verified finite calculations and conditional statements. Erdős #203 remains OPEN. Canonical GE100 557/557 and separate Beyond-GE100 32/32 are unchanged. All three new cutoff-free cases refer to already counted periods; zero new canonical period exclusions.

Input ZIP SHA-256 `3708627ce28918ff3172e39d58ed39ea4af30f0c2b42c90bbec06ecb1167ef07`, 201,161 bytes, 43 members; CRC 43/43, file hash and length 42/42. Preserved source byte-for-byte. Previous review anchor `41bc2c7ea236f38e52e2500b0f0f88014c3edd4e`. Actual default branch is `erdos-203-binomial-hybrids` at `b4437020f3761252f5f7538008176fa3496f2009`, not main.

## Actual root master replay

Unmodified stock master: **29/29 PASS in both -B (576.345 s) and -BO (601.547 s), exit 0**, no reported SyntaxWarning. This includes a static Lean text check, not the kernel. Actual Lean 4.19.0 independently fails the original; separate repaired copy passes. See [root replay](root/REPLAY_STATUS.md).

## Independent results

| Domain | Evidence | Decision |
|---|---|---|
| Receipt gate | 144/144 brute enumeration comparisons, 12/12 fixtures; native 32/32 both flags (4,962 factor entries, valuation sum 5,102) | RELEASE finite-list arithmetic; HOLD proof authentication |
| Cutoff-free | Complete base GCDs, 5,170 heavy primes, 962 triple, 5,488 proof nodes; all 5,005 center assignments independently scanned; 16/16 witnesses | RELEASE conditional `K=46,74,62,74` |
| H3 reciprocal | 44/44 control; 356,573 expanded q=7 minimal-D configurations, 50,939 with A1=0; true Lagrange moment identity | RELEASE local; HOLD reduced transfer |
| H3 r=1 | 25,347/25,347 cases; 59 ledger survivors; all 165 actual size-3 reciprocal sequences fail fixed higher-weight model by r=3 | RELEASE conditional |
| H3 local survivor | 81,675 A,B,slope graphs, 0 balanced (3,9,5,5) covers across nine slopes; second council 4,455 normalized cases and 9,123,840 direct C assignments | RELEASE balanced exclusion; broader claim FALSE |
| H3 all48 | Both flags, 511 roots / 218 live / 0 unfactored; independent 523 root-count incidences and 170 deterministic prime certificates; 26/26 invalid selectors | RELEASE exact replay, not global transfer |
| Joint order | Independent 2,190-row 5M sieve, 82 primes through e≤300, all 28 cap-grid calculations; M119→120 gives 1998→2015 and 1991→2009 | RELEASE exact finite arithmetic; HOLD generic gate |
| CRT-primary | 5,005 centers / 308 groups, exact 3761064367820154163/3337904208038400000 >1; eight peel sums match | RELEASE finite projection, inconclusive |
| Lean | Original actual Lean 4.19.0 FAIL at line979; separate tactic-only repair passes twice; 63 active theorem axiom inspections, no sorryAx | RELEASE repaired conditional formalization only |
| Provenance | 42/42 internal hashes; nine actual Git ancestor edges; 7 inherited files identical | RELEASE current input identity, not missing historical archives |
| Mutation suite | 10/10 both flags, unique codes, synthetic contracted state checks | RELEASE synthetic smoke, HOLD production coverage |

### Mathematical progress from independent council

- Cutoff-free exact boundary pairs: (1996,2001), (1999,2003), (1998,2003), (1996,2000). Complete external-order census for the explicitly restricted family `e_p≤300` yields outside-base populations 1,2,8,2 respectively (strict cutoff as specified for each case), directly satisfying the four K budgets. This is a new **restricted hybrid** statement, not an unrestricted K theorem. See [council K](council_k.md).
- True reciprocal moment equations equivalent to vanishing of the local cover polynomial on the finite rectangle when all rectangular-basis weighted moments are included. Translation covariance explains why centering can force A1=0. The reduced r=1 theorem needs separate derivation and singular cases. See [H3 bridge](h3bridge/REPORT.md), [H3 next](council_h3_next.md).
- Broader absence of covers with c+d≤10 for all slopes is false: exact graph enumeration gives 605 such configurations each at m=7 and m=8, although no balanced (5,5) cover. Stock m=2 theorem survives; do not transfer it across slopes. See [survivor](survivor/REPORT.md).

## Blockers and actionable acceptance criteria

1. Receipt certification: authenticate actual complete period/GCD support and evidence of K premise, rather than accepting syntactic hashes/declarations; distinguish finite-list maximum, relaxed-envelope refutation, and actual cover. For cutoff-free exhaustive certificates bind the complete heavy proof and actual all-center scan. No unrestricted K follows from finite collision census.
2. Joint/density exact-order gates: require exact minimal orders, declared complete domain, and explicit failure on missing or mismatched reference. Intact data independently correct; generic gate not sound for arbitrary input.
3. H3: preserve actual reciprocal (not truncated coefficient) equations; prove reduction under specified normalization, singular branch transfer, and exact support certificate authentication. Narrow m=2 and (3,9,5,5) claims. Retain 218 live branches as not globally closed.
4. Lean: original source has one kernel diagnostic, verified separately repaired copy; integrate genuine kernel step rather than static keyword check. See [Lean audit](lean/REPORT.md).
5. Historical archive: original S17/S18/S19 / legacy748 UNKNOWN_UNSUBTRACTED. Original Batch1B NOT_EXECUTED despite alternate-method exclusions. Manifest internal integrity is not historical recovery. Issue #3 remains open.

## Council / evidence

21 distinct subagents (10 specialists and 11 council), plus root. Specialists: receipts, cutoff, h3bridge, survivor, h3all, joint, density, lean, provenance, redteam. Council: receipts, h3, density, lean, provenance, gate, next, replay, k, h3-next, final. All scoped RELEASE/HOLD findings and independently executable checks are in their own folders. [Final council](council_final.md), [next routes](council_next.md), [replay status](root/REPLAY_STATUS.md).

Wave 106 priority ratings (engineering judgments, not probabilities): production proof dependencies 5.00/5; actual H3 reduction 4.50; Lean kernel gate 4.50; CRT-primary overlap 4.00; historical provenance 3.75; unrestricted structural K 3.25; further numerical sweeps 2.75. Do not widen claims solely because a bounded test passed.
