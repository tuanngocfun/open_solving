# Post-W105 independent deep research swarm

**21 distinct subagents (10 specialist, 11 council), plus root. Scoped RELEASE of new methods, local results and bounded verifier prototypes; HOLD merge, PR #2 draft, Issues #3/#4 OPEN.** This is deliberately a separate follow-up, not a Wave 106 package supplied by Neon.

Input Git anchor `48a9e21f498af2189c2ad94ba92b8aa63e110352`; W105 178/178 hashes rechecked. Prior GE100 557/557 and separate Beyond-GE100 32/32 unchanged; zero new canonical period IDs. No historical archive recovery, no original Batch1B execution. Erdős #203 remains OPEN.

## Critical baseline comparison (root adjudication)

The existing repository already records the stronger pure-cover result at joint order 35,000 in [ORDER35000_MOD36.md](../../../combined-screen/notes/ORDER35000_MOD36.md), and a 1,200-prime lower bound for pure and Theorem-4 hybrid covers without an order cap. These earlier results have not received a public verdict. They are a **stronger repository baseline**, not retracted by this follow-up. The new order 1,350 bound is an independent alternative route and improvement over W105's quotient/fan method, **not a new overall pure-order record**. The q23 pivot was independently validated; its transferable value is a sharpened conditional overlap term, to be tested against the existing mod-36/reverse-peeling certificates and hybrid models rather than reporting a weaker bound as a world record.

## Most consequential results

| Workstream | Independently established result | Scope |
|---|---|---|
| H3 true structural theorem | For prime q≥5, a=3, b=q−2, m≠0,1, c+d≥q−1; equality entails c+d/m²=(c+d/m)² over Fq. Balanced case entails 3m²+2m+3=0; hence no balanced local cover at any slope for q≡5 or 7 mod8. | All such primes; not general H3 transfer. |
| H3 singleton extremes | Exact classification at m=3/2 and m=2/3 up to affine normalization; 573,345 normalized graphs through q67, 498 independent direct graph oracles. | Interior dimensions remain open. |
| H3 genuine moments | Actual row range corrected; h3 coefficient vanishes at the weight-zero root. For balanced (3,7,4,4), (p,m)=(29,16),(607,295), independent weight-six 2×2 determinants 17 and 490 force h2=h3=0 and contradict distinct roots. | Two explicit local exclusions, not a universal transfer. |
| CRT primary + conditional-independent pivot | Complete all-prime order cap 1,350: 312 primes, 72 strict peel steps, 108 residual; exact 5,005 quotient states; upper 1102520570029/1142762100480 <1. Independent exact five-center enumeration 62,062 symmetry representatives also strict, 94349934175157/95230175040000. | Alternative pure one-target-per-prime certificate. Existing stronger pure cap35,000 noted above. Cap1,400 pivot inconclusive. |
| Exact joint-order census | 10,000 complete GCDs, 1,859 deterministic primes and exact minimal joint orders, max prime 11,321,831. | No prime-size cutoff; census not exclusion. |
| Coupled bounded-order base+external | Exact cardinality-only caps 802/1030/647/1030. Actual coupled all-center caps 934/≥1100/695/≥1100, 5,005 centers; rechecked complete base GCD support 76/41/40. | Four explicit W105 base/strict-q families; not unrestricted K and not new canonical IDs. |
| Proof receipt prototype | 384+589 independent finite-grid oracle cases, 17+13 negative CLI tests, authenticated complete GCD and actual order-family K. | L≤4096, M≤300, not production large-L. |
| Exact order gate | 2,190/2,190 exact 5M rows; 24 CLI + 900 original independent census comparisons, council 954 exact-order and 13 negatives. | Explicit finite reference. Float metadata type strictness remains minor gate issue; downstream proof not authenticated. |
| Lean | 6 new abstract finite union/avoidance theorems; actual Lean4.19 kernel compile both independent reviewers and no sorryAx. | Arithmetic CRT mapping/quotient density not formalized. |

## Method proof priorities

1. **H3**: use genuine full moment recurrence and structural Hall/multiset identities on the remaining interior and singular branches; classify other candidate roots. Do not transfer the invented expanded-row system to actual covers.
2. **Production verifier**: bind complete large-L GMP support, actual independent proof artifacts, exact minimal orders, exact scope, all-center/pivot/peel proof; enforce real main-entrypoint mutation tests.
3. **CRT method**: compose new pivot with existing order35k/mod36/1,200-prime baseline, not just another smaller global order sweep. Try weighted pivot overlap and digit peel at higher-orders while preserving independence conditions.
4. Lean arithmetic bridge for subgroup image order and conditional densities.
5. Original S17/18/19 and historical748 source archives, original Batch1B proof protocol. No subtraction until authenticated; original Batch1B remains NOT_EXECUTED.

Detailed specialist work directories and [final council](council/FINAL.md) contain the raw scoped votes; this root baseline addendum supersedes any ranking suggesting cap1350 itself exceeds the prior repository bound. Exact numerical claims are not statements of public referee acceptance or solution.
