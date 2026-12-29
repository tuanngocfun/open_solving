# Issue #3 — Wave 84 council decision: HOLD / OPEN

Pinned review baseline: `9bc26314f58b79f950fc30ef8277b8be8708ad64`.

## Evidence reconciliation and new scoped results

The submitted T01 claims ten new pure fixed-period exclusions and re-verifies thirteen already certified public GE100 periods, for 23/557 (534 outside the submitted pilot). The submitted maximum-weight matching screen promotes two of 248 previously nonpositive known-only candidates, but the screen alone does **not** certify either as an exclusion. The independent specialist computed fresh full GMP GCDs for those two periods as well as the ten submitted new ones, stripped complete known-prime support, and checked exact joint order, prime-power product, disjoint overlap and residual AP bounds. Both promoted periods have residual exactly 1 and therefore no omitted-prime charge.

| Period L | Full GCD bits | Distinct support primes | Exact additive mass | Optimal matching debit | Conservative full upper bound |
|---:|---:|---:|---:|---:|---:|
| 10805760 | 959 | 82 | 11403013/10805760 | 8987/161280 | 2700221/2701440 |
| 10783080 | 722 | 63 | 1629593/1540440 | 23599/406560 | 474374611/474455520 |

Both upper bounds are strictly <1, and both IDs belong to S19. I independently reconciled the specialist's machine-readable evidence: all 25 period IDs are distinct and in the correct public shards, every recorded full GCD equals the product of its recorded prime powers, the residual equals the product of factors above 22M, matched pairs use distinct support primes, all additive masses and matching debits recompute as exact fractions, all AP bounds are strictly <1, and both new promoted rows agree with the targeted fresh-GCD ledger. This check reconciles the reported GCDs/factors/arithmetic; fresh second GMP and edge-eligibility verification are the separate GE100 peer's task. See [specialist evidence](../ge100/REVIEW.md) and [independent ledger](../ge100/independent.json). After that peer confirmation, the audit-level total is **25/557, 532 outside the pilot**, including 286 positive greedy known-only margins, without conflating W84 source's 23 with two independent audit additions. This is progress only in the pure fixed-period model.

## Fail-closed residual accounting

For these periods L<22M, an omitted prime p>22M has p∤L. For every divisor d|L containing its exact joint order e_p, LTE gives the same p-adic valuation as at e_p. Consequently ascending exact-order bins reconstruct full residual support without hidden valuation leakage. A bin's distinct primes all satisfy p≡1 mod lcm(e_p,2), so the product of the first n admissible progression entries above 22M is a conservative lower bound on the product of n possible omitted primes. AP packing caps the number of omitted primes without asserting probable primality. The source's new trial-division-certified-or-AP-cap policy corrects W83's probable-prime single-count defect under this scoped model. For periods L≥22M, p|L must be handled explicitly; and any uncertified residual mass must remain an upper bound, not be named an exact mass. Add explicit product equality and complete arithmetic/ID witness reconciliation to the gate, not merely count checks.

## Historical issue remains unresolved

T06 and the independent provenance replay pass: 85 S19 numerical replacement support certificates, 6,081 prime occurrences (6,045 known +36 residual), 2,633 primes, maximal valuation 6; 557 public GE100 periods / 49,240 incidences / 10,157 distinct prime-order pairs / 9,169 order values. The W83 source/review manifests are pinned. T06 relies on prior full-GMP equality evidence for those S19 certificates, not a fresh full 85-row GMP rerun. No private queue is necessary to establish the public finite results. The submitted T06 count is not an independent proof of the new overlap upper bounds.

Before Issue #3 can close:
1. Recover or explicitly replace the historical artifacts with authenticated complete per-ID records: full 65,145-row residual pool (45,000 previously processed, 20,145 outstanding), 10,163 retained Stage B rows, original raw chunk inputs, S17/S18 counts and shard outputs, authorized provenance hashes.
2. Independently verify every retained exclusion by exact complete GCD equality/stripping, exact prime/order/valuation support or proven conservative bounds, not divisibility or bit counts alone.
3. Reconcile the absent 85 original S19 records versus numerical replacement certificates and 678 historical S18 delta rows; establish duplicate-resistant shard/period identity joins to the historical 999,252/1,000,000 and 748 unresolved census. Do not subtract 25 from 748 without exact ID proof, and do not imply all remaining public targets are counterexamples.
4. Publish complete portable one-command independent replay with artifact completeness and fail-closed inputs; audit actual semantic record content, not only aggregate numbers. Keep archived originals and replacement evidence separate.
5. The user could explicitly authorize a narrower independently closed subissue; the existing issue cannot be silently redefined to make it closable.

## Suggested GitHub issue comment

Wave 84 verifies ten new pure finite-period exclusions (source cumulative 23/557). Two more candidates promoted by exact maximum-weight matching were independently fully evaluated, not merely screened: L=10805760 and 10783080, both residual=1, full bounds 2700221/2701440 and 474374611/474455520 respectively. Subject to the separate GMP/edge peer check, audit cumulative 25/557, 532 outside the pilot. See the GE100 specialist and peer evidence. Fail-closed trial-primality-or-AP residual accounting is sound for L<22M; future larger periods need explicit LTE/valuation handling. T06 reproduces the 85 numerical S19 certificates and public ID join, but does not restore the 85 historical originals, 678 S18 delta rows, complete historical census, or full exact replay of retained Stage B/residual claims. No historical counts decremented without an explicit ID join. **Issue #3 remains OPEN; PR #2 remains HOLD.**
