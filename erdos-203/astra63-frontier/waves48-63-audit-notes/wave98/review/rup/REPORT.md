# Independent exact mathematical RUP checker audit

Scope: Wave 98 Python/C++ proof checkers; no assumptions about the end-to-end finite-period certificate binding.

Reproduction from this directory:
```sh
python3 -B check_resolution.py /path/to/unchanged/wave98 > results.json
```
The script independently enumerates all 512 sets of the nine possible non-tautological two-variable clauses, and 200 deterministic sampled three-variable CNFs. Truth-table satisfiability is the oracle. Independently generated pure resolution proofs use the two resolution parents as implied unit hints. No W98 CDCL solver is used to produce the test proofs. C++ is freshly compiled with `-O2 -std=c++17 -Wall -Wextra`. All 548 UNSAT proofs, comprising 1,112 resolution additions, pass both verifiers with exact receipt equality. All 652 sampled empty-clause hint sequences on 164 satisfiable formulas were rejected by both checkers. Zero JSON parity mismatches occurred in this scope.

The soundness argument for accepted chains: each addition assumes the negation of its clause, then consumes only active parent clauses, each either a genuine unit under the accumulated assignment or a contradiction in the final position. Thus ordinary unit propagation certifies the added clause entailed by the current database. Deletion can only remove available premises, not invalidate entailment from the original formula. Induction yields sound empty-clause derivation. Tautological additions and RAT are deliberately outside this strict subset. This proves soundness of the described chain rule rather than completeness for general LRAT or correctness of the external finite-period model.

The mathematical checker is ready for scoped use in those tests. It cannot by itself establish that a CNF corresponds to a complete arithmetic prime pool, a required obligation of the binder. Strict syntax/JSON equivalence for every possible malformed text and resource cap was not tested exhaustively; do not overclaim universal parity.
