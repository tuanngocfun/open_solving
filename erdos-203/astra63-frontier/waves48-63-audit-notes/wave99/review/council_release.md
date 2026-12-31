# W99 release council: final governance vote

**Vote: HOLD PR #2 and retain Issues #3 and #4 OPEN.** Release independently established mathematical components only, on the review branch with explicit finite scope. Neither large target period is excluded. The default branch should stay unchanged. No authorization to execute Batch 1B follows from W99.

## Evidence reconciliation

The incoming 11-file ZIP matches its declared digest. With OR-Tools installed, both master regression modes replay 12/12 and dual checker parity 17/17. The initial clean runs without OR-Tools produced 11/12; this is a documented dependency failure, not a mathematical counterexample. Record the dependency/setup instead of describing the source-only archive as dependency-free.

| Track | Scope acceptable for release | Limitation preventing wider acceptance |
|---|---|---|
| M1 | 202 exact GCD reproductions, 89 empty pools and 382 prime rows | Joint masses for large periods remain >1, no general exclusion |
| Minimal cores | Complete arithmetic pool and all 27 deletion witnesses; sizes 2,4,4,9,8 in the 4×4 window | Only five small fixed periods; L12/L24 identical pool/events; do not add GE100 exclusions |
| Binder | 858 independent finite decisions, correct integer core/proof result | Advertised full metadata contract not implemented consistently; type/shape and count discrepancies must reject |
| RUP | 7,070 finite CNFs, 4,000 UNSAT proofs, 4,876 exact independent RUP additions | Tested RUP only; do not generalize to full LRAT/RAT |
| Junction-tree | RIP inequality, exact width-two fan 88/78 and width-three 98/89 on 400-point windows | General receipt contract incomplete; bound gaps 40/30 at width three, no large-period UNSAT |
| CEGAR | 186 captured witnesses; 10,813 exact point checks; deterministic offline replay | Incoming receipts link hashes without all raw witness data; terminal appended set unsolved. Both runs time-limited |
| QR/H3 | Local analytic determinant/rank, independent cofactor theorem across fields | Original H3 matrix not shown equivalent; all-48-row and exceptional-characteristic specialization obligations remain |
| Archive | Independent raw four-pin verification; 49,240 census rows; eight exact GMP GCD/directional replays; unchanged partition | Manifest alone did not verify source references; historical 748 missing, 152 inherited exclusions not all re-proved |

The modern canonical cohort has 557 distinct periods, 160 previously certified (152 inherited plus eight archived canaries) and 397 unresolved (53 old claims plus 344 other claims). The historical 748 count is unknown/unsubtracted. The actual audit recovers the W92 pinned bytes independently, not by extending the incoming manifest's meaning.

## Claim conflicts to correct before broader release

- A successful stock self-test is evidence for those test cases, not evidence of recursively complete typed certificate validation or authenticated provenance. Use scoped terms.
- Report the stronger apples-to-apples width-one star baseline 64/57 as well as the historical 62/54. The corresponding relative gains to 88/78 are 37.5% and approximately 36.84%, rather than 42–44% on the older weaker baseline.
- A complete-pool UNSAT subset of a fixed torus excludes that fixed torus; the five local core results can be stated this way without implying either large-period exclusion. Minimum cardinality on the 4×4 window differs from full-torus minimum.
- CEGAR contemporaneous SAT assignments and unsolved appended sets are prefixes, not counterexamples or certified UNSAT; time target is soft and counts vary by execution.
- QR full rank and the stronger codimension-one minor statement do not discharge the original H3 obligations. For q=1 mod 4 (prime q), principal codimension-two minors vanish; for q=3 the codimension-one extension has an exception. The council's q=3 mod 4, q≥7 principal codimension-two identity is another local result only.

## Ranked next steps and stopping criteria

1. **P0: freeze typed semantic evidence contracts.** Make canonical regenerated receipt equality (not just digest/link equality) cover binder, junction tree, CEGAR, and provenance. Bind independent input/cohort identities and actual artifact roles. Verify raw per-round mathematical witnesses and exact terminal state before accepting proof claims. Stop on inconsistent or missing evidence; maintain separate status for SAT prefix, proof-verified UNSAT, budget reached, and malformed inputs.
2. **P0: Issue #3 historical reconciliation.** Require authenticated legacy raw CNT_E, S17/S18/S19 shards and original ID sets, verify disjoint partitions and full arithmetic for new exclusions, reproduce integrated proof gate with true inputs. The four modern pins can be reused from the parent checkout without pretending they establish historical provenance. Only unlock Batch 1B after documented complete gate acceptance.
3. **P1: pursue the strongest complete-pool finite bounds.** Explore width-three/four fan centers or compatible disjoint-bag conditional improvements on fixed point windows. The monotonic fan theorem makes this worthwhile; stop when time/domain caps bind. For L=55440 and L=65520, require strict redundancy lower bound exceeding H−n or an independently bound complete-pool UNSAT proof before claiming exclusion. No ranking or proof target should be mistaken for a result.
4. **P1: Issue #4 original theorem, not QR variants.** Fix the original four-factor polynomial conventions and support union, exact projective/mixed RHS terms, reciprocal moments, and all 48 rows with authenticated prime certificates. Then address all-k specialization including r=1, singular characteristic/slope cases and denominator/terminal roots; explicitly establish transfer from local residues to actual eligible primes with the right quantifiers.
5. **P2: package reproducibly.** Preserve original W99 bytes, record dependency versions and exact commands, group audit artifacts and separate new theorem/pilot results. Use review-only commits, verified attachment hashes and concise issue comments. Do not close issues on review consensus alone.

No global Erdős #203 theorem, no new canonical GE100 exclusion, no default merge. This is a positive audit of substantial scoped progress with explicit material blockers, not a rejection of the genuine math.

Council tree follow-up: conditional choice of third center subsequently improves fixed-width 3 lower bounds 98/89 to 100/90, remaining gaps 38/29. All earlier bounds remain valid.
