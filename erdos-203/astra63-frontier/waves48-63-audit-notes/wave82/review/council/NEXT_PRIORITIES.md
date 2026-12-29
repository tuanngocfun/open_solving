# Wave 83 priorities — council rank and stopping criteria

**Decision:** HOLD PR #2 against the actual default branch `erdos-203-binomial-hybrids`. Keep Issues #3/#4 open. Wave 82 makes substantial independently checked *local/finite-model* progress; no global proof is established.

## Ranking method

Scores (0–5, higher is better) are qualitative **council recommendations**, not measured probabilities. Four axes: proof relevance (weight 40%), marginal progress (25%), independent checkability (20%), and tractability/compute (15%). A rank is not a guarantee of success. Parallel feasibility matters: run the finite exclusion pilot while a separate algebra team investigates the global compatibility condition.

| Rank | Path | Relevance | Marginal progress | Checkability | Tractability | Weighted score |
|---:|---|---:|---:|---:|---:|---:|
| 1 | GE100 full GCD + disjoint CRT overlap on remaining public periods | 5 | 5 | 5 | 4 | 4.85 |
| 2 | Global arithmetic/CRT bridge for explicit local covers | 5 | 5 | 3 | 2 | 4.15 |
| 3 | Historical finite census/provenance recovery and independent replay | 5 | 3 | 5 | 2 | 4.05 |
| 4 | Generic rank-two and residual singular algebra beyond classified ledgers | 4 | 3 | 4 | 3 | 3.60 |
| 5 | M6 tightening within inherited restricted mass model | 2 | 2 | 5 | 4 | 2.90 |
| 6 | More necessary moments on already exhibited covers | 0 | 0 | 4 | 4 | 1.40 |

## 1. GE100 now has a demonstrated route, not just a hypothetical pilot

Three **actual** pure finite-period exclusions are supported by fresh full GMP GCDs and peer independent replays. S17 `L=10057320` and S19 `L=10932480` have residual 1 after all primes through 22M are stripped. S18 `L=10515600` has two certified residual primes, 24536401 and 140208001 at orders 350520 and 701040, contributing total 1/233680. Uniform disjoint-matching union bounds including all residuals are 1393033849/1470883050, 3578409217/3785616000, 5821937/6149520 respectively, all <1.

Remaining **554/557** public GE100 targets are not closed by this result. Suggested bounded pilot:

1. Independently rank all remaining public IDs by known-only disjoint-matching margin (not additive mass alone); if using optimization, retain exact matching witnesses, disjointness and product-image certificates. A greedy matching is safe but may be suboptimal. Check the best eligible candidate twice with independent implementations.
2. Choose the ten most promising positive-margin candidates. Fresh full GMP GCD, independently verify exact support/valuations/order bins and conservative residual charges. Include omitted-prime contribution before testing strict <1. Record every result, including failures.
3. Expand in batches only after measuring resource/runtime per period and closure yield. A nonpositive known-only margin is a no-go **for that specific matching**; consider maximum-weight matching or richer union inequalities only when a clear gap remains.
4. Produce one public disjoint ledger of IDs, exact rational upper bounds, full-GCD digests, witness files and scope. No extrapolation from 3 to 557; no private queue access. Issue #3's historical originals and full census obligations remain distinct.

## 2. Stop trying to eliminate genuine local covers by necessary identities

The independent T01 polynomial oracle closes both zero-v2 singular branches and classifies the 78 specialization roots as 74 eliminated/4 explicit local covers; the eight W4/W6 exceptions are 4 eliminated/4 explicit local covers. These ledgers overlap with other finite survivors and should not be naively added. Two previously undecided rank-two cases have actual 44/44 witnesses. Thus another valid local necessary moment cannot exclude these witnessed configurations. Retain them as regression positives.

The corrected q17 T02 modulo classification is 60 C-only /14 D-only /14 both, 74 constraints and 16 rectangles, not 76/22. At proper q>=19, 76/22 is correct. With singleton A,B,C, fixed projected residues, and nontrivial m+1 modulo q^r, the unimodular affine system forces 16 distinct D slots (29 output total) and an explicit construction attains it at all depths. This is sharp **only in that model**.

Next derive necessary arithmetic constraints for actual prime-label eligibility and joint orders, then test whether these are compatible with one of the surviving local covers. Keep parity, zero-free translations, local slope congruences and full actual prime/order assignments separate. A diagonal CRT local embedding is valid; a naive independent Cartesian product can fail. Prioritize explicit non-singleton A/B or replacement projections only where a proposed bridge genuinely requires it. Publish exact witness or obstruction model, not a global claim. Stop/reframe if the constraints omit actual prime arithmetic, or if search only reproduces unrelated local feasible sets.

## 3. Provenance is a release gate, not an optional clean-up

Separate numerical closure (e.g. all 85 public S19 gap periods independently certified, exact products checked) from historical original restoration and authenticated complete census. In particular 85 historical S19 originals and 678 S18 historical delta rows remain unresolved. Recompute independently from public inputs if possible, explicitly label as replacement rather than historical recovery, and revise claim scope transparently when an original cannot be authenticated. Require disjoint identity-list coverage, full GCD equality, prime/order certificates, replayable relative paths, and exact arithmetic. Counts alone are not IDs. This is essential to Issue #3 and not replaced by the three new finite exclusions.

## 4. Remaining algebra is worthwhile only with a specified candidate universe

Review the four generic rank-two strata, other surviving finite cases, and required all-k recurrence derivation including singular/r=1 cases. State the legal parameter universe and centered/normalization assumptions explicitly. Do not add overlapping ledgers or generalize a nonzero second-moment calculation to zero branches. Before an elimination is released, require a direct coefficient oracle, exact modular/rational elimination, branch completeness, and explicit genuine-cover positives. Substantial scope obligations of Issue #4 survive these classified ledgers.

## 5. M6 is validated but lower marginal value for the global question

The independent finite capacity table and exact penalties support K>=1424/1503 in the narrower width64 genuine-capacity models and K>=2136 in the width128 joint safe-atom relaxation. The latter improves 2135 by one. Both inherit the maximal cofactor law and restricted pure depth>=2 G1/G2 model; 12096 in the older width1024 mass count is already numerically larger. Only continue this line if it can be connected to a proved arithmetic bridge or a new strong necessary condition. Avoid spending another wave on tiny numerical improvements alone.

## Cross-cutting release and gate policy

The fresh W82 full preflight passed 577/577 pins, 17/17 negatives, 9/9 tracks and 103 report checks. T08 reports 134/134 negative mocks and nine positives. This is test evidence, not a proof of all prose claims. Future report-schema checks should bind exact mathematical fields to their witnesses (especially T01 partitions, T02 residue counts and multiplicities, T03 nonempty pilot arithmetic and full-tail status, exact M6 deficits and aggregate totals). Maintain independent old-source replay unchanged and report corrections in separate reviewed artifacts. No default merge or issue closure based solely on green preflight.

**Council recommendation:** prioritize 1 and 2 simultaneously, assign a bounded independent provenance team to 3, and guard against scope regressions before publication. Erdős #203 remains open.
