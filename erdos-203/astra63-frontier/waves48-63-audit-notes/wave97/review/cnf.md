# W97 canonical restricted-point CNF — scoped PASS

Independent arithmetic oracle `cnf_oracle.py` factors the full integer GCD by trial division, obtains each unique required residue by a linear search over all nonzero residues (not either subject inverse routine), builds every expected literal directly, and exhaustively propagates reachable set-union bitmasks over the per-prime residue choices. The run under `python -BO cnf_oracle.py PATH_TO_W97_SOURCE_DIR` passed:

- 130 point sets, 5,579 clauses compared against **each** of methods A and B and exact DIMACS match; five small periods `6,12,24,36,48`.
- 50 point-set cases and 11,550 comparisons over all multiplier classes for periods 6/12; zero discrepancies between exact original modular coverage and the CNF evaluated on the induced assignment.
- All five advertised cores are UNSAT, and all 27 one-point deletions are SAT with independently reconstructed CRT witnesses (see `cnf_oracle.log`). This independently establishes **inclusion-minimality**, not minimum cardinality.
- Stock CNF selftest 10/10 passed under `-BO`. The portable selftest itself verifies A/B mapping and L6/L12 exhaustive examples, not every advertised inclusion-minimal core; the independent deletion enumeration supplies that extra evidence.

## L=36 coupled obstruction is correct

The exact complete prime set is 5,7,13,19,37,73, with `G=23350145`. The nine-point core has respective maximum individual cover sizes 3,2,1,1,1,1, giving total capacity 9. In canonical point order the residue rows for 5 and 7 are

- 5: [1,4,4,1,2,3,2,3,2].
- 7: [6,1,2,5,4,4,1,3,2].

The only maximum class at p=5 is r=2 (points 5,7,9 in one-based order). Every maximum class at p=7 (r in {1,2,4}) contains one of those points. Thus if all nine were covered, every prime would have to attain its own maximum and have disjoint coverage; that is impossible. Exhaustive union-mask DP obtains 511 of 512 possible masks, maximum eight covered. Every one-point deletion admits a CRT witness. This is a real coupled finite combinatorial certificate, but L=36 already has joint density 11/18 < 1 (ordinary density alone excludes full period); no novel frontier result.

## Proof equivalence and contract caveat

For a genuine complete prime pool P and any S, a multiplier induces variables v[p,r] true iff m mod p=r (one per p), each covered point gives a positive clause, and pairwise AMO holds. Conversely a satisfying assignment specifies at most one residue per p; choose zero for unselected primes and use CRT over distinct primes. Every satisfied point clause then gives actual arithmetic divisibility. Hence restricted CNF UNSAT implies no full-grid cover *in this fixed-period finite model*. Satisfiable merely covers S, not the full grid.

The public helper `build_canonical_cnf(...,prime_records=...)` does not independently bind caller-supplied records to the complete GCD or verify orders; it hashes whatever list is supplied after a sorted-unique prime check. Therefore A/B equality is not a proof of completeness of that input. A mathematical illustration: L12 and S={(0,0),(0,1)} is covered by m=9 (5 covers the first, 7 the second), whereas using the incomplete pool {5} gives a contradictory pair of unit clauses with a shared AMO, and A/B still agree. Production-style use must regenerate or authenticate the complete prime record list first. The stock selftests use fresh records, so this does not invalidate their demonstrated examples. The fresh comparison helper in the separate test suite regenerates full records and checks the maps and clauses; its tests are not a general proof-export gate.

Hold PR #2 and original Issue #4; no new 55440/65520 result demonstrated here.
