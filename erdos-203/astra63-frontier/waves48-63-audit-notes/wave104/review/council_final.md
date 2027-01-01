# Final independent council: Wave 104

**Verdict: scoped RELEASE of the independently checked arithmetic and repaired Lean proof; HOLD PR #2; keep Issues #3 and #4 OPEN.** The declared default branch is `erdos-203-binomial-hybrids`, not literal `main`. This wave supplies useful bounded results, not a proof of Erdős #203.

## Checked release scope

- Independent finite Top-K implementation reproduced 4/4 rows (11,520 center choices) with complete GCD support in all three distinct periods. The separate cutoff-free sweep explicitly included 5,005 center states per case; all 16 maximizing witness recomputations agree. K below means a **sufficient conditional budget**, not a proved independent bound on the external-prime count.
- Complete 40×50 nonzero signed-displacement census: 3,910 classes, 5,170 heavy primes (962 triple), exact integer products. Independent primality proof supplies 253 Lucas and 5,235 deterministic MR64 nodes; 235 heavy primes ≥2^64 are covered. This repairs the original probable-prime evidentiary gap only for the independently audited finite data.
- Scope table: all base pools complete, external prime distinct and disjoint, given lower cutoff, grid n=2000.

| L | q_min | finite q≤200000 Kmax; B(K),B(K+1) | cutoff-free Kmax; B(K),B(K+1) |
|---:|---:|---:|---:|
| 10004400 | 1000 | 46; 1996,2001 | 46; 1996,2001 |
| 10208880 | 1000 | 74; 1996,2000 | 74; 1999,2003 |
| 10462320 | 500 | 62; 1998,2003 | 62; 1998,2003 |
| 10462320 | 1000 | 75; 1997,2001 | 74; 1996,2000 |

Cutoff-free uses K + largest positive heavy excesses on nonempty residual cells (zero on empty residual); all residual singleton padding is legitimate. Crossing 2000 is inconclusive, not a cover. True torus density is 1/e_p, not 1/p; the reciprocal-prime argument cannot upper-bound K. Unrestricted finite-grid coverage can be achieved by distinct singleton primes and CRT with one common parameter m. This does not give an infinite cover. The 5M census remains 2190/2190, B=4731; global complete order≤100 census 29 primes, B=1896<2000, vs order≤200 census 59, B=2277. These are distinct from 24/43 restricted-order subpools of the ultra_hp19 period. The tested density projection is 1.1267742, not an exclusion.

- H3 proxy: pinned 48/48 rows, 170 distinct primes, 523 incidences, 511 tested and 218 live; prior independent deterministic primality checks pass. Row32 missing support now fails closed. Reciprocal q13 witness covers 44/44 with A6=7, A8=3 despite |A|=4. Fixed-A full-row recheck rejects 24/25 formerly consistent singular cases at r1, one N=10,p=11 survives through r2. New conditional full-row r1 theorem for normalized ε=1, p≥5, N≥4, A1≠0: consistency iff N+1=p^e. Independently brute-forced 873 modular systems in council, and 25,347 in specialist check. Neither proves applicability of A1≠0 or the entire coefficient model to actual covers.
- Stock Lean 4.19.0 file fails with eight diagnostics. Separate repaired file ebec61f2… compiles independently twice, no custom axiom/sorryAx; 56 original theorem signatures unchanged. Formal claim remains finite given E and independent K, with bound for every center assignment. Concrete L12 example 12<16; not proof of four large rows or global conjecture.
- Input ZIP 30/30 CRC, 29/29 manifest, all eight Git ancestry links verified independently. GE100 557/557 remains disjoint from separate Beyond-GE100 32/32. All three W104 Top-K IDs already canonical; zero newly excluded IDs.

## Confirmed release blockers

1. Gate Top-K witness path is not a global-bound verifier: witness ≤B is inconclusive and witness >B refutes the claimed residual upper bound, not proves a cover. It can return PASS for an unbound empty prime pool and cannot independently establish the full GCD, external domain, complete heavy census or K premise. It also incorrectly rejects a valid global B=7 on 2×4: prefix and universal maxima coincide at 7 although one local residual alternative is larger than prefix. Distinguish witness observation, refutation and exhaustive bound proof.
2. Heavy helper can label missing factor map entries complete (3×3 reports 0 heavy though w5=3). Require each class's exact factor key/product and deterministic proofs, including benchmark union.
3. H3 CLI reversed/empty index selection passes with zero evaluated rows. Require exact nonempty unique selectors and differentiate partial/full48 receipts; ship verified prime certificates, not BPSW for >64 bits. Reciprocal A/B geometric bridge remains open, all 218 branches live.
4. Master only does static Lean hygiene, 4/48-row sample in Track6, doesn't execute new Top-K mode in Track8. Ten redteam tests are synthetic summary-unit checks, not end-to-end proof verifier tests. Keep positive replay scope separate from broader verifier correctness. Original Lean source, not just repaired copy, must be fixed upstream.
5. Provenance v8 verifies its local internal manifest but does not independently establish expected complete evidence membership, actual Git ancestry or historical provenance on its own. Historical 748 remains UNKNOWN_UNSUBTRACTED; original Batch 1B remains NOT_EXECUTED.

## Suggested GitHub comments (draft only, no publishing by council)

**PR #2:** Independent W104 council votes HOLD / scoped arithmetic RELEASE. Exact archive 30/30 CRC and 29/29 hashes; GE100 557/557 and separate 32/32 register unchanged. Independent Top-K and complete heavy-prime census establish cutoff-free conditional thresholds 46,74,62,74 (given stated q_min and full pools); no independent K premise. Repaired Lean compiles, stock file does not; new Top-K witness semantics and generic completeness remain unresolved. Keep draft and base unchanged. Publish independent evidence on review branch only.

**Issue #3:** Keep OPEN. Complete finite positive receipts do not certify arbitrary supplied lists, witness observations or missing historical evidence. Split observation/refutation/exhaustive-bound types and bind grid, period, GCD factors, complete external scope and K premise. Fix default-success on omitted factor classes and require exact deterministic proofs. Add real CLI regression for valid B=7 on 2×4 with local prefix gap; add full-scope replay tests rather than only synthetic summary flags. Historical 748 UNKNOWN_UNSUBTRACTED and Batch1B NOT_EXECUTED stay unchanged. No new period IDs.

**Issue #4:** Keep OPEN. Pinned full48 replay: 511 tested / 218 live, 170 distinct prime supports independently certified; q13 original reciprocal witness survives. Full-row r1 theorem gives conditional consistency iff N+1 is p-power under ε=1, A1≠0; it does not establish the premise for actual reciprocal covers. Reject empty/reversed selectors, certify all factors inside portable bundle, bridge actual reciprocal A/B geometry and retain surviving branches. Stock Lean must compile; repaired proof assumes independent K and finite external E. No global resolution.

**Research priority:** (1) exact order/CRT-primary structure and projection on actual finite torus, seeking rigorous order restrictions rather than arbitrary singleton caps, (2) actual reciprocal bridge plus all-row theorem and surviving p-power families, (3) production-grade receipt binding and replay including Lean, preserving historical provenance and explicit scope. Further numerical optimization cannot remove missing mathematical premises.
