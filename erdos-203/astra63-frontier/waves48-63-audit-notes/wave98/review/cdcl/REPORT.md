# W98 CDCL producer independent bounded mathematical audit

**PASS within bounded valid-CNF scope.** Replayed 7,066 distinct test instances including exhaustive subsets of all non-tautological clauses for 0–2 variables (522), all 24 permutations of contradictory root units, 120 root-empty placements, 6,000 seeded varied-density formulas (3–7 variables; repeated literals, tautologies and occasional empties), and 400 dense full-cube / one-clause-removed instances. All 3,219 SAT models explicitly satisfy every original clause; all 3,847 UNSAT classifications match an independent exhaustive Boolean oracle. All 9,429 emitted proof additions, maximum 64 in one proof, pass an independent set-based ordered unit-propagation checker, proof hash/count checks, and the stock Python verifier.

The solver registers all original clause IDs before emitting a proof, so the prior initialization collision is gone. Empty root clause and opposing units return the correct derivation immediately. No claim of convergence on large periods or all SAT instances; malformed programmatic input not in scope. This checker is deliberately independent and accepts only emitted positive-hint additions deriving the empty clause. It is not a general LRAT or RAT checker.

Reproduce: `python3 -B audit.py /path/to/w98/incoming` (standard library and supplied module). No source edits.
