# Wave 100 council: mathematical certificate contracts

**Vote: scoped RELEASE of independently established finite-pool results; HOLD PR #2 and keep Issues #3/#4 OPEN.** The six strict fan inequalities stand on the independent complete-pool arithmetic and enumeration, not on any general binder/provenance/CEGAR claim.

## Independent council cross-check

I reconciled the separately captured JSON receipts and inspected the actual JTree and CEGAR source. Both master logs parse as 12/12 PASS, with optimization flags 0/1 and identical scoped meaning. The independent binder and stock binder pairs and CEGAR offline replay pairs match byte-for-byte across execution modes.

| Mathematical component | Reconciled evidence | Acceptance |
|---|---|---|
| JTree contract | 132 complete small certificates, 82,264 assignments, 41 strict results checked independently; all 12 metadata consistency controls rejected | PASS within scope |
| General non-fan C++ tree | 90 cases, 1,522,115 assignments across six templates; zero discrepancies | PASS for tested valid RIP forests, not an exhaustive parser proof |
| Canonical CNF binder | 858 finite decisions (276 SAT, 582 UNSAT), five corrected small inclusion-minimal cores, 27 deletion witnesses, 30/30 dual-checker minimality receipts | PASS finite integer decisions; strict canonical typed-contract claim incomplete |
| Propositional proof | 7,070 truth-table cases, 2,982 SAT models and 4,088 UNSAT proofs, 5,025 independent proof steps; 4,088 dual-checker matches; stock 1,200 selftest PASS | PASS strict RUP only, not general LRAT/RAT |
| CEGAR | 132 actual bounded SAT witnesses, 5,878 accumulated point checks, 132 next-uncovered checks; independent complete-prime and CRT checks; final 80/76-point sets unsolved | PASS finite-prefix evidence only, neither global counterexample nor proof of exclusion |

For a valid junction forest, let a selected residue assignment activate the indexed point masks. At any covered index, the number of active bag vertices minus the number of active separator edges is at least one: the active edge graph is a forest. Hence the bag-union sum minus separator-union sum bounds actual union coverage from above. Running intersection ensures the per-prime additive counts cancel to exactly one per prime. Consequently minimizing the stock cost equals subtracting the maximum relaxed union bound from H. The DP recurrence correctly minimizes over separator-consistent child assignments; direct witness replay confirms attainability of the reported minimizer, while exhaustive independent optimization (not the witness alone) establishes the required bound over every assignment.

The stock builder should reject noninteger coordinates/bags/edges rather than silently coerce them, whereas a correctly validated integer certificate is unaffected. The binder should enforce recursive canonical typing and shape before comparing regenerated metadata, because ordinary numeric equality is less strict than canonical representation; malformed structures should produce a structured rejection. These interface deficiencies do not contradict independently verified valid integer instances. A valid CNF proof alone does not certify that its input was the complete intended covering problem. Likewise, the CEGAR hash-chain checker alone verifies linked receipts rather than the arithmetical preimages and final state; independent raw witness capture supplies the evidence for the bounded runs only.

## Release boundary

The decisive six fan calculations must reconstruct the complete eligible prime pool, every center assignment and outside maximum, then check the integer strict inequality. The council confirms the independent evidence route supplies these prerequisites. The two periods are outside the canonical 557 GE100 cohort and were already covered by previous results. Report the independent proof route rather than novel global exclusions; 160/557 remains unchanged. The final CEGAR restricted-point SAT results are compatible with those independently established fan exclusions.

Before claiming a fully general certificate gate, complete recursive canonical binding, actual artifact provenance, CEGAR terminal-state semantic evidence, and a separately verified proof for an infeasible instance; retain original historical and H3/all-k acceptance gates. No Batch 1B, no default merge, no issue closure.
