# Council: CEGAR and propositional proof evidence

**Vote: scoped RELEASE of the captured finite SAT prefixes and sampled RUP arithmetic; HOLD PR #2, Issue #3 and Issue #4.** No large-period exclusions or GE100 frontier increment; Batch 1B remains locked.

## Independently observed

Replayed `cegar_independent.py replay cegar_trace.json` using Python `-B` and `-BO`; both reproduced the two packets. Reran `python -B rup_math.py ../incoming`: 7,070 small CNFs (522 exhaustive, 5,000 seeded, 1,500 dense, 48 initial-order), 3,070 SAT models, 4,000 UNSAT decisions and 4,876 strict RUP additions, identical aggregate to specialist report.

| L | Exact SAT rounds | Accumulated point checks | Terminal set | Terminal vars / clauses |
|---:|---:|---:|---:|---:|
| 55,440 | 88 | 4,884 | 100 points | 5,361 / 13,170 |
| 65,520 | 98 | 5,929 | 110 points | 5,892 / 14,460 |

The independent replay verifies complete prime-power product against the exact GCD, primality, residue map, reconstructed CRT integer, coverage of the current finite points, appended counterexample, and mathematical CNF counts. Each captured witness satisfies its own prefix, not the final set. The terminal set includes the last appended uncovered point, hence that set was never checked by the solver in these two runs.

## Interpretation

- For a fixed period and its complete prime pool, SAT on a proper subset of torus points permits a covering of that subset only; it does not demonstrate coverage of the remaining points.
- A genuine UNSAT certificate for the canonical encoding of even one finite subset suffices to exclude that fixed period: any putative full covering would restrict to a covering of that subset. This implication needs proof that all feasible physical covers are represented by the complete prime pool and encoding. The subset does not need to equal the torus.
- Here both runs stopped at a soft budget and no independently checked UNSAT proof was generated. The solver's native INFEASIBLE response would be a useful lead, not an independently certified exclusion. UNKNOWN or other non-success (including MODEL_INVALID) is not mathematical UNSAT.
- A monotone cursor for finding successive refinements is acceptable as an exploration heuristic, but not as a final global coverage check. Earlier points skipped by previous witnesses must be reconsidered under a new witness if one wants to report an entire torus covered; the 2,000-location local scan is not an exhaustion proof.
- Stock hash-chain verification checks only linked hashes, not the mathematical witness preimages. The outside replay closes those gaps for the actual captured data only; it still does not certify the terminal outcome label or general-purpose typed receipt contract. Do not infer validity of arbitrary submitted receipts.
- RUP test results concern the sampled strict propositional proof format and solver, not arbitrary LRAT/RAT syntax or the full original Erdős problem.

## Next steps and stop discipline

1. Keep `CERTIFIED_UNSAT`, `SAT_SUBSET`, `BUDGET_REACHED`, `INFEASIBLE_UNCERTIFIED`, `MODEL_INVALID` and `SAT_FULL_GRID_VERIFIED` distinct. Only the first can increment a pinned exclusion ledger; only the last can support a fixed-period cover (and only after exhaustive/arithmetic full-grid validation).
2. Persist typed genesis, complete prime pool, raw per-round points and residues, exact CRT integer, canonical digest and terminal counts/status. Explicitly mark whether the terminal set was actually solved. Check all these mathematical equalities independently, rather than relying on hashes alone.
3. Use a bounded external execution budget; reserve time for checkpointing, final proof checking and packaging. A timed-out run retains verified prefixes and triggers no frontier advancement. Repeat with a different refinement heuristic only when it yields new evidence (e.g. tighter bounds, smaller real core).
4. On a native solver infeasibility result, regenerate the canonical complete-pool CNF and require a strict independently validated proof of an empty clause. Verify binding to the exact period and points. No candidate-pool narrowing is allowed for a claimed necessary condition unless separately proved exhaustive.
5. Do not report global SAT just because one round finds no new point by cursor search. Run a proven exhaustive torus/orbit coverage check for any candidate. The two current periods remain unresolved.

The corrected finite minimal cores and sound junction-tree lower bounds are valid results in their respective scopes. Prioritize certificate evidence contracts and proof-producing refinement over simply increasing SAT round count.
