# Wave 94 independent review — HOLD

**Erdős Problem #203 remains open. PR #2 remains draft/HOLD; Issues #3 and #4 remain OPEN.** This review is anchored to `fe59da3d0836d8d05afc8f00c5b501afa9192b65`, with default branch `erdos-203-binomial-hybrids` at `b4437020f3761252f5f7538008176fa3496f2009`. No Batch 1B execution or new mathematical exclusion was performed.

## Confirmed advances

- Original received archive: 58,473 bytes, 14 regular members, CRC clean, SHA-256 `32b1ae909cb27a69729c5b15b8e921898270e248299eddc0fe1b32781ffc6a6c`. All 14 file digests independently match the supplied inventory. The unmodified incoming source is not part of this Git review.
- Independent complete W92 replay, regenerated 22M census (49,240 incidences), native GMP full and folded GCD, exact directional calculation, independent peer arithmetic and cohort join all pass for the same eight pre-existing certificates. W94 live verification passes on the fresh artifacts and its eight listed arithmetic mutations reject. 768 known incidences, 6 residual primes in 6 bins, worst bound 209171/234600 at L=10322400, strict margin 25429/234600.
- Independent canonical census and ID reconciliation recovers 160/557 already certified (85+45+22+8), 397 remaining (53 prior claims, 344 other). The historical 748 remains unsubtracted and historical intersection unknown.
- W94 zero-tail factor completeness improved; 128 exact GCD oracle cases, 70 complete nonunit GCD witnesses and 178 invalid factor/mass mutations tested. Scope is not general nonzero-residual certification.
- Regression master passes 10/10 child tests **only when its hardcoded default real fixture directory is staged**; in a clean package it fails 9/10 due to incorrect synthetic L=12 expectation. Native live replay still passes with explicitly supplied genuine fixtures.

## Release blockers (independently reproduced)

| Area | Confirmed defect | Required action |
|---|---|---|
| Master | Genuine `direction/fold/batch` plus a bogus or non-JSON `join.json` returns PASS. It checks file presence but does not invoke the advertised gate peer. | Pin and parse all records; actually recompute canonical joins. Explicit fixture mode, strict result schemas. |
| General gate | Nine fabricated positive-count PASS records, off-cohort T08 entries and contradictory join totals survive refreshed root hashes. | Execute each track's validator over actual evidence, not a self-issued claim. Exact disjoint membership and no cross-origin duplicates. |
| Direct real-cert CLI | Self-consistent truncated GCD passes; forged residual bin order at L=10701600 passes after rehashing. Master separately rejects mutated direction via its pinned selftest. | Compute full/fold GCD and authenticate census, strip all factors and prove bin membership/count. |
| Fresh residual | At L=12, true known mass 1/4 and residual mass 1/4; fake order bin returns 1/3 total instead of 1/2. | Bind all mass to exact factors or verified order/capacity lemma; distinguish arithmetic-only helper from proof. |
| #3 provenance | Genuine Certified160 mislabeled W90=45; genuine Other344 OPEN mislabeled W91=22; modern 49,240-incidence census mislabeled historical748. Stock CLI PASS. | Correct typed registry, parsed row counts, and exact ID joins; recover actual historical data or explicitly mark unknown. |
| #4 math | Blueprint's literal QR diagonals wrongly use intercept 1; 85 lines miss 11 cells. Working source uses intercept 0 for QR, covers all 1849. H3-b/c as written (at least one omitted direction) are already YES by corrected 65-line core. | Correct formulation, add justified arithmetic side conditions, prove the original branch-union, projective-root, convolution, all-k/r=1 and transfer claims. |

The existing genuine eight-period exclusions are unaffected by these countermodels. No global counterexample, new finite exclusion, or unconditional proof is claimed.

## Evidence map

- [Native replay](live94.md), [root clean regression](clean_selftest.json), [staged regression](staged_selftest.json), [fresh live](fresh_live.json), [master audit](master94.md), [gate audit](gate94.md), [gate council](gatecouncil94.md).
- [Fresh verifier](fresh94.md), [residual-order peer](residual_peer94.md), [independent proof council](proofcouncil94.md), [bounded replay](bounded94.md).
- [Canonical census](census94.md), [provenance](provenance94.md), [provenance council](provcouncil94.md).
- [H3 and realizability](h394.md), [H3 council](h3council94.md).
- [Exp1](exp1_94.md), [Exp2](exp2_94.md), [Exp3](exp3_94.md), [Exp4](exp4_94.md), [exploration council](expcouncil94.md).
- [Council](COUNCIL.md), [final independent council](final94.md), [next priorities](rank94.md), [replay instructions](REPLAY.md).

These artifacts are independent audit results, not the incoming source. Scope-specific passes are worth preserving in the review branch; they do not authorize promotion. The default branch is deliberately left unchanged.
