# Wave 98 mathematical proof council

**Scoped PASS for canonical finite instances; general gate HOLD.**

## Evidence and equivalence

For positive integer period L and complete distinct prime pool P(L) dividing G(L)=gcd(2^L−1,3^L−1), a point (a,b) covered by prime p requires the residue r=−(2^a3^b)^{-1} modulo p. A disjunction across primes expresses coverage at that point. At most one chosen residue per prime expresses consistency with one integer multiplier, and distinct primes permit simultaneous realization by CRT. No additional per-prime at-least-one constraint is required: an unused prime may select residue zero, which covers no point. Thus for the actual finite point set and a complete prime pool, compact encoding projection correctness together with canonical CNF regeneration and sound strict RUP proves a valid finite obstruction. This is not a global theorem, nor does a SAT receipt on S certify the entire L×L grid.

The audited independent CDCL enumeration (7066 cases, 3219 SAT/3847 UNSAT, 9429 proof additions) and independent resolution/dual-checker audit (548 UNSAT proofs, 1112 resolution additions, 652 rejected satisfiable controls) support the corrected producer and strict RUP checker. They do not establish broad LRAT/RAT support. The new binder authenticates the actual regenerated formula, rather than a caller-selected incomplete prime subset; however, redundant metadata does not all have exact typed validation (including period, schema, GCD summary, counts and aux namespace). Distinguish actual canonical formula proof from receipt metadata correctness. Dual checker invocation remains optional in binder API.

## Named fixture corrections

Executed independent verify_scope.py, with no dependency on incoming solver/checker or builder. Direct trial factorization and modular evaluations confirm G(24)=455, primes [5,7,13], m=51 covers all four named sample points; G(48)=750295, primes [5,7,13,17,97], m=329913 covers all eight named sample points. Both multipliers leave point (0,4) uncovered in their respective full grids. See results.json for coverage lists. The supplied constants labeled VERIFIED_MINIMAL_UNSAT_CORES in those two cases are SAT on their finite samples, not mathematical refutations of prior different UNSAT cores or period exclusions. The independent six-encoding benchmark reproduced 96/96 decisions on its expressly distinct fixture set; original claimed benchmark data not supplied. Correct labels and require proof and deletion-minimal validation for every named core. Never infer timing superiority from a mismatched corpus.

## Priority

1. Fix named L24/L48 fixtures and validate all named core assertions against canonical proof receipts, including deletion witnesses if claiming inclusion minimality.
2. Enforce canonical typed complete receipt validation and explicit checker mode; handle valid empty-pool periods and unsupported bounds.
3. Keep solver, checker and AMO improvements scoped as verified local mathematics. Then rerun bounded complete-cohort gates with pinned inputs, exact proof receipts and provenance.
4. No new L55440/L65520 exclusion; 160/557 unchanged; no basis to unlock Batch 1B, close Issues #3/#4 or merge PR #2.
