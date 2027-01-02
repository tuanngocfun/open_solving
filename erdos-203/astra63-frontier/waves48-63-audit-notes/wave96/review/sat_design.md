# W96 council: next finite SAT experiment (design only)

**Recommendation:** advance the authenticated restricted-point SAT method, initially on L=55,440 and then L=65,520. Do not start Batch 1B or label either period excluded on the evidence of W96. No new computations are claimed by this design.

## 1. Freeze the arithmetic before building clauses

The independently checked Exp4 receipts contain 55 and 56 distinct primes, respectively; the full GCD bit lengths are 489 and 506. The exact joint-order density sums are 21493/18480 and 4519/4095. Both exceed 1, so ordinary union bounds neither exclude nor establish a cover. Treat the canonical ordered `prime_records` as the only accepted source. Independently recompute GCD via full and folded routes, deterministic primality, valuations, individual and joint orders, GCD product, and all redundant metadata (including `gcd_bit_length`, `primes`, and table digest). Require the reconstructed prime table hashes in `exp4.md`; do not trust a self-declared hash or a receipt-only status. The fixed-period model remains separate from the unrestricted Erdős problem.

## 2. Authenticated finite CNF, with exact mathematical mapping

For an independently specified point set S contained in (Z/L)^2, define

    r_p(a,b) = -(2^a 3^b)^(-1) mod p.

Each prime p divides the expression precisely when the physical multiplier m is congruent to this residue. Since all eligible primes divide the GCD and are distinct, the two bases are units and every residue above is well defined. Use only residue values that occur among points of S, one Boolean variable x[p,r] per distinct (p,r) pair. Canonically order primes, points and residues; reconstruct variable IDs from these data, not from the producer's declarations.

- For each point t, add one positive clause containing x[p,r_p(t)] for every eligible prime p.
- For each prime, add pairwise at-most-one clauses for distinct represented residues. No at-least-one clause is necessary for the exclusion direction. A prime with no represented positive variable may choose any nonzero residue; this cannot destroy coverage already provided by other selected primes. CRT realizes any finite choices at distinct primes as an integer m, including a positive representative. Conversely, any integer m covering S defines a satisfying assignment by turning on the variables matching its choices. Thus UNSAT excludes the full grid under the complete fixed-period pool; SAT establishes feasibility only on S.
- Independently recompute incidence via modular powers and multiplication (or precomputed cycles) and compare every literal, canonical variable map and clause. Check manually constructed toy cases, L=12 and small-period exhaustive oracle, before accepting larger instances. The ordered point set, arithmetic-table digest, variable map, CNF digest and selected period must be bound together in a single externally reconstructed manifest. Hashing only a caller-generated CNF does not prove equivalence.

## 3. Choose points and obtain a proof, not just a solver verdict

First look for direct finite capacity contradictions: let h_p(S) be the largest number of selected points sharing a required residue for prime p. If sum_p h_p(S) < |S|, there is an elementary proof requiring no SAT solver. This necessary inequality may help rank candidate point sets, but failure to obtain it is not evidence of coverage. Prefer diversely distributed points and record the deterministic seed/selection rule. Use the exact residue incidence model, not just prime orders, to rank them.

If a restricted instance is satisfiable, decode its residue choices, extend through CRT, and independently seek a point that is uncovered in the full grid. Add only a genuinely uncovered point, and rebuild the canonical CNF. A candidate point search may be heuristic; an inability to find a counterexample is not a proof of complete coverage. Conversely any actual uncovered point is a valid necessary constraint. Start with small S; record solve time, number of variables/mutually exclusive pairs, clause count, and point-count progress. Stop at a predeclared local resource bound rather than silently relaxing checks. Pairwise clauses are transparent but grow quadratically with the number of represented residues. W96 checker limits are 20,000 variables, 200,000 clauses and 200,000 proof steps. If a larger encoding is required, separately prove and independently test any auxiliary-variable AMO encoding, then explicitly version the proof checker/caps; do not silently truncate.

For UNSAT, require a genuine proof with every addition accepted by a restricted RUP checker, not an unverified solver status or unsupported RAT inference. If an external solver produces a broader proof format, only use the converted proof once it independently passes the exact RUP subset checker, or use a separately verified full proof checker whose scope is explicit. Replay with a second independent implementation, record proof and instance hashes, and ensure the empty clause is derived from the intended original clauses. Record the actually consumed inference count; trailing data after the first valid empty clause is not additional proof evidence.

## 4. Falsifiable milestones and release threshold

1. **M1 arithmetic+mapping:** two independent builders generate identical canonical prime/order records, point residues, variable map and clause ledger; pass the L=12 truth-table control and the small-period direct oracle. A discrepancy is HOLD.
2. **M2 necessary constraints:** for L=55,440 first, generate a bounded series of explicit point sets. The result can be SAT, UNSAT, timeout or checker rejection; distinguish these. A satisfying restricted assignment is not a full-grid proof. Repeat on L=65,520 only after the pipeline itself is validated.
3. **M3 certificate:** to exclude one L, obtain a capacity-count contradiction or independently replayable RUP proof of UNSAT on a fully mapped point subset with a complete prime pool, externally pinned instance identity and exact arithmetic. For a claim of cover instead, verify every point of the full grid (possibly via rigorously justified compression), not merely all sampled points.
4. **M4 review:** independently re-establish the semantic implication from full grid to restricted CNF and record precise scope. Only a new verified result on an actually unexcluded period may change the corresponding finite frontier ledger, and only when that period belongs to its authenticated cohort. The result does not settle the global problem or recover historical provenance. Keep Issue #3/#4 and PR #2 HOLD absent their own resolution.

**Priority/ROI:** mathematical binding and M1 first, simple capacity certificates second, restricted RUP generation third, general proof format extensions last. No reason to spend effort on larger solve budgets before mapping equivalence is certified. Existing L=12 result is a useful method control, not a novel frontier result. This design authorizes no computing or publication by itself.
