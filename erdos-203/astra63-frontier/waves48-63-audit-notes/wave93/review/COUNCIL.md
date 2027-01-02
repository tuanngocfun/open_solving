# Wave 93 final council — scoped release only / HOLD

**Decision:** accept independently reproduced regression and arithmetic checks in their exact scopes. **No new certified ID.** The canonical GE100 finite partition remains **160/557 certified** (152 inherited + 8 W92 Batch 1A canaries), 397 open (53 old unverified claims + 344 outside old claims). These are finite-period results, not a proof of Erdős #203. Batch 1B (12 candidate periods) stays **gated**; PR #2 stays **DRAFT/HOLD**, Issues #3 and #4 remain **OPEN**, and default branch must remain unchanged.

## Evidence accepted

- **W92 Batch 1A regression:** eight already certified IDs, fresh public replay receipt and four W93 two-period joint-GCD receipts; all eight joined to pinned W92 artifacts. Directional arithmetic: 768 known-prime incidences, six residual-prime incidences in six bins, worst (209171/234600<1) at L=10,322,400, margin (25429/234600). No double-counting. The independent wrapper reran and rejected all 11 rehashed negative mutations in peer review. The wrapper alone attests neither fresh census nor full GCD completeness; require and preserve separate upstream replay log and exit status. W93 CLI is joint-GCD-only.
- **Master and experiments:** baseline 13-file inventory, 10 AST/CLI audits and 9 child reports; Exp1 960 independent oracle rows (small-period omission checks only); Exp2 Farkas, linear-combination, positive-hint RUP primitives (1,792 bounded satisfiable CNF probes); Exp3 1,150 exact orbit instances; Exp4 independent complete gcd factorization for 55,440 and 65,520: 55 and 56 distinct factors, joint-order reciprocal sums (21493/18480) and (4519/4095), respectively, both >1. Neither proves exclusion or realizability.
- **Issue #4 local math:** nontrivial incidence premises and 65-line example; 85-line cover attains the unique-omission lower bound; corrected neg1 implication and 533 archived rows, 11 strict neg1 / 0 Kummer on that subset. Not an independent new census or a global assignment proof.

## Why HOLD remains mandatory

| Blocker | Independently observed limitation |
|---|---|
| Gate / provenance | Rehashed self-issued PASS payloads still pass without genuine arithmetic; no independently authenticated record ID/path/digest mapping or full semantic joins. Contradictory synthetic historical intersections 0 and 10,163 both accepted. Keep the historical intersection UNKNOWN/null and LEGACY_PROXY_748 UNSUBTRACTED. |
| Fresh proof verification | Incomplete zero-tail factor lists, duplicated factors and fabricated known mass pass; unbound/empty residual bins can claim positivity. Joint-GCD-only scope does not verify directional residual completeness; TSV modulus ignored and row order/blank lines not enforced. |
| CLI / master | Mixed action modes silently bypass actual verification, and duplicate JSON keys, NaN or conflicting child checks can evade summary guards. Inventory names do not authenticate file bytes. |
| Experiment proof integration | Exp1 is a supplied-prime filter outside its checked omission domain, not demonstrated Bernstein/cyclotomic acceleration; Exp2 certificates are not bound to canonical period data; Exp3 accepts invalid normalized survival and unproved tail-measure bounds; Exp4 nonunit-order helper remains defective. |
| H3 / simultaneous actual-prime assignment | NT-1/NT-2 still require arithmetic transfer; branches H3-b/c need independent upper bounds <=84/<=65, respectively. Common-exponent CRT has cross-base false acceptance; contradictory duplicates are overwritten; incidence aliases/duplicates not canonicalized. Original all-k (including r=1), mixed terms, and simultaneous global assignment remain open. |

## Conditions before Batch 1B or any count increment

1. Make CLI modes mutually exclusive and strict; use closed track-specific schemas, strict JSON decoding, canonical identities, independently anchored provenance and exact membership partitions.
2. Derive every factor, valuation, order, directional mass, residual bin and exact strict bound from authenticated inputs and independent live arithmetic; reject incomplete/forged records even after producer rehashing. Keep proof receipts distinct from fixture/AST/self-test status.
3. Require full upstream fresh replay + scoped peer replay/negative controls, and independent review of each genuinely new, disjoint candidate ID prior to any certification. Never subtract historical cohorts without recovered authenticated original rows.
4. Retain all mathematical and governance holds until their distinct obligations are discharged. A 9/9 structural/selftest result or a newly polished document does not by itself authorize release.

Decision based on review reports `canary.md`, `canary_gate_peer.md`, `council_gate.md`, `master.md`, `fresh.md`, `prov.md`, `filter.md`, `lp.md`, `torus.md`, `power.md`, `council_power.md`, `math.md`, `council_math.md`, and `canary_gate.log`. Archive original incoming W93 separately from independent review artifacts. No remote edits by this council.
