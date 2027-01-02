# Wave 107 v2 independent audit — scoped RELEASE, integration HOLD

**21 distinct subagents** (specialist replays, independent oracles, and counsel) plus root synthesis. All three supplied external SHA-256 pins matched; 47 CRC checks and 45 manifest payload hashes form an exact bijection. Preserve the stock source separately from repairs. No default-branch merge or issue closure is justified.

## Ratified scoped results

| Result | Independent evidence | Scope |
|---|---|---|
| Joint-order census to 100,000 | 100,000/100,000 exact GMP GCD vs independently reconstructed prime powers; 14,856 exact trial-division primes/minimum orders; 254,441 distinct (d,p) valuations, 267,194 multiplicity sum | finite census, not unrestricted primes |
| Pure cap 60,000 | all 12 orbits exact; 9,299 complete pool -> 2,538 residual; peel [1650,4]; 286 triangular anchors on 21 coords; 10610118112622342996804142400530445577053/10629799706854491443971891200000000000000 < 1 | pure order bounded, not global |
| Cardinality >= 1,506 | all 28 exact orbit maxima, independent C++ allocation oracle and 18 tail envelopes | finite pure-cover and Theorem-4 admissible hybrid models; no covers with <=1,505 fixed primes; support-assisted replay, not stock standalone |
| Earlier >=1,292 | recovered (26,18) schedule, 28 exact orbits in dual modes, 0.999946082480 / 0.999948267014 / 0.957496226444 | same scope; superseded |
| H3 local ledger | 48 rows, 511 roots, 218 live=59 impossible sizes+12 full diagonal+5 positive+11 named negatives+131 unclassified. Nine new negative controls proved independently. | local only |
| H3 arithmetic census | 1,373 multihole +14 one-hole roots, 19,618 nonzero determinant checks; orientation reversed relative to W106, so 9d=7 in that convention. Both pure branches excluded at low weight in 265/1373; mixed not checked | necessary conditions, no full exclusions claimed |
| Hall interior sweep | 25 primes, 12,129,032 stock graphs; extra 91,932 m=-1 omitted graphs independently tested, total 12,220,964; no additional deficiencies | finite; Hall size4 universal proof absent |
| Lean | stock exit 1; proof-only repair exit 0 on actual Lean 4.19.0; 15 checked axiom reports, no sorryAx; statements unchanged | abstract finite counting and integer algebra, not global arithmetic/CRT or Hall4 |

Cardinality 1506 maxima: pure 499956314298419642955067/500000000000000000000000; hybrid noncube 499956575415919642955067/500000000000000000000000; hybrid cube 23878014841562440988807/25000000000000000000000. The original 60k weights already proved strictness (0.998189985746); fresh LP sharpens to 0.998148451074. Earlier preflight cap 51k is superseded; the originally reported W107 50k value 0.983567901293 was not reproduced by the v2 50k file (0.984254565641).

## Blockers

- Stock gate fails the actual external-pinned archive in both Python modes, RC14, unhandled census.log. Further probes fail AST (19 asserts), required --cert and GMP flags. Repinned six independent semantic false positives and a separate post-validation child rewrite passed both modes; these are verifier countermodels, not bypasses of the original external hash. The 18/18 toy suite succeeds only on intended fixtures. The independent archive helper is integrity-only, not a proof certifier.
- Track6 generic verifier accepts cap100000 from the incomplete 60k pool and a nontriangular q79 anchor with q83 dependency cycle. Fixed original receipt independently checks out. Bind authenticated complete census, strict cap, valuation and triangular anchor tests.
- Track7 raw standalone missing imports and hardcoded paths; exact replay uses pinned 86c9cfd dependencies; optional C++ residual verifier calls probabilistic primality. Package portable semantic commands and dependencies.
- Track2 absent; Track3 two recurrence stubs. W106 coefficient convention differs from W107 ordered labels. Mixed branch and arithmetic-to-local transfer unresolved, 131 branches still open. Stock classifier has malformed-input/unsupported-size defects.
- Track5 omitted m=-1 and accepts empty range; proposed patch not a proof of Hall4. Full-range sanitizer result not claimed (only sampled ranges confirmed).
- Track8 invalid M=0 and coinciding output paths exit 0. Pinned finite data verified independently.
- Lean original fails at line254; separate repair retained. Actual formalization does not close H3 or global CRT mapping.
- Historical 748 UNKNOWN_UNSUBTRACTED, original Batch1B NOT_EXECUTED. Canonical GE100 557/557 and separate Beyond32 unchanged. Erdős #203 OPEN, PR2 DRAFT/HOLD, Issues3/4 OPEN.

## Reproduction and evidence
Source is the unchanged externally pinned ZIP payload. Specialist reports and council checks are grouped in this directory. Some independent scripts were executed in a disposable /tmp/w107v2 tree using input/ and review/ directories plus a checkout at 86c9cfd00251509ea422f7da2655eb4b1c2336b9; reproduce with those paths or adapt their local workspace constants. The production gate should not rely on such paths. The empty additional cap/full_gcd.log is not evidence of a separate full replay: census/independent.log records completed independent 100k exact product equality. See FINAL_COUNCIL.md for ranked proposed next work, distinct from achieved results.

## Council and next priorities
1. Fail-closed semantic gate with read-only authenticated inputs and explicit mandatory per-track commands; real CLI negative tests.
2. Complete domain/anchor authentication, portable exact cardinality dependencies.
3. Integrate the checked Lean proof-only correction and kernel axiom policy.
4. Mixed H3 recurrence, actual ledger transfer, and remaining 131 branches.
5. Universal Hall size4 proof and historical provenance/Batch1B before global claims.

No mathematics or user-visible governance changes beyond the scoped audit.
