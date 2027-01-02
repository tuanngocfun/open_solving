# W97 compact AMO council — scoped mathematical PASS, proof-production HOLD

Independent linear-AMO, density, and hierarchical-commander reports agree that pairwise AMO is untenable under the 200,000-clause proof cap, whereas merely switching to Sinz sequential AMO trades the clause bottleneck for a variable bottleneck. The two separately tested 4-ary commander implementations give identical size counts on equal seed sets. This is an encoding/projection result, not a new fixed-period exclusion.

## Actual retained trace vs size forecasts

The completed bounded CEGAR audit ends with 144/145 points, and already crosses the pairwise cap at 113/114 points. These are distinct from random sample forecasts and the original 328/371-round report. At the actual terminal sets, commander4 would encode 6,899 variables / 17,050 initial clauses (L=55,440) and 6,977 / 17,233 (L=65,520). These encodings were sized, not solved. At hypothetical 500-point extensions of those exact point sets, the corresponding estimates are 17,447 / 43,746 and 17,174 / 43,062.

For same-seed 400-point sample sets, the following values reproduce the independent sizing reports. The ordered pairs are variables / initial clauses, including coverage clauses. Headroom is remaining variables / maximum clause additions under the *cumulative* original-plus-learned 200k cap (deletions do not recover this quota). Negative headroom means the instance is not admissible at all.

| AMO | L=55,440 size | Headroom | L=65,520 size | Headroom |
|---|---:|---:|---:|---:|
| Pairwise | 11,165 / 1,667,868 | 8,835 / -1,467,868 | 11,068 / 1,613,737 | 8,932 / -1,413,737 |
| Sinz | 22,275 / 33,675 | -2,275 / 166,325 | 22,080 / 33,380 | -2,080 / 166,620 |
| Commander3 | 16,730 / 33,614 | 3,270 / 166,386 | 16,583 / 33,317 | 3,417 / 166,683 |
| Commander4 | 14,885 / 37,232 | 5,115 / 162,768 | 14,754 / 36,900 | 5,246 / 163,100 |
| Commander8 | 12,759 / 56,740 | 7,241 / 143,260 | 12,653 / 56,212 | 7,347 / 143,788 |
| Block8 | 13,942 / 54,368 | 6,058 / 145,632 | 13,826 / 53,861 | 6,174 / 146,139 |
| Binary | 11,575 / 96,654 | 8,425 / 103,346 | 11,486 / 95,308 | 8,514 / 104,692 |

The 200,000 proof-step limit is separate: an input satisfying both size limits can still exceed the number of steps, and even unused clause-addition headroom cannot guarantee proof replay. Commander4 at 500 points remains below both caps (17,449 / 43,751 and 17,127 / 42,941); commander3 leaves just 394/755 variables at those sizes. Block8 passes both caps at 600 (18,521 / 72,465 and 18,058 / 70,616), leaving more than 127k clause additions. Binary passes both at 800 (18,282 / 169,858 and 17,814 / 163,823), but leaves just 30,142/36,177 clause additions. These are seed-dependent engineering forecasts, not observed proof sizes.

## Projection and unit propagation

Pairwise: immediate direct exclusion of all other primary choices when one is true. Sinz: the selected primary fixes the prefix flags forward/backward and excludes other primaries. Binary implication: one true primary fixes its unique code; each other code differs on at least one fixed bit and therefore its corresponding primary is excluded. Block8: within-block pairwise handles local exclusion; selected input forces its block flag, sequential flags exclude all other blocks, and their negative flags exclude their members. Hierarchical commander: the true leaf forces ancestors; sibling flags or leaves are excluded by pairwise AMO at each branch, and excluded flags propagate down through child-implies-parent clauses. Each encoding also detects two true primaries by unit propagation. Thus they all have the expected primary-level AMO propagation property, as well as exact existential projection (zero or one true; no hidden ALO). Pairwise has one-hop propagation; binary has two hops, hierarchical trees have logarithmic height, and prefix chains can require linearly many links. These structural observations do **not** rank CDCL speed: clause/variable memory, branching on auxiliaries, propagation schedule and learning/proof shape may dominate; a measured benchmark is required.

## Recommendation and acceptance bar

1. Prefer commander4 for a first 400–500 point proof-model experiment because it balances variable headroom against the most generous usable clause-addition headroom. Retain Block8 and Commander8 as alternatives (more variable room, higher clause counts), and binary as a low-auxiliary fallback for long point sets; do not predeclare runtime winners. Commander3 is near the variable cap at 500. Sequential and pairwise remain useful small controls. Decouple exploration using native CP-SAT AMO from proof-specific CNF generation: avoid building the quadratic pairwise ledger before compact exploration.
2. First repair generic CDCL early-termination proof emission, and create an integrated verifier: regenerate exact GCD and complete prime records; canonicalize point set/order, primary variable mapping and disjoint deterministic auxiliary namespaces; regenerate exact clause bytes for versioned encoding and check all hashes. Verify primary-projected SAT witnesses; save points, mapped variables, CNF, selected encoding version, proof and arithmetic receipts.
3. Benchmark same actual persisted point sequence, same reproducible runtime caps and recorded hardware, checking total/cumulative clauses, total variables, proof steps, elapsed time and peak memory. Independently compare small instances with pairwise and exact multiplier oracle. Keep actual proof failures separate from solver truth-status failures.
4. A new result requires a finite selected-point UNSAT proof whose authenticated CNF and exact mathematical mapping are independently regenerated, whose RUP certificate is checked in both implementations, and whose original arithmetic is complete. A conditional SAT result or failure to find uncovered points is not a cover proof; a budget limit is inconclusive. The positive density surplus rules out capacity-only contradiction, not coupled cut methods.

**Decision:** scoped PASS for the compact AMO mathematical candidates; proof pipeline and broad merge/issue closure HOLD. No new large-period exclusion or claim of superior solver speed. Existing 160/557 unchanged, historical 748 not subtracted; Batch 1B not run.
