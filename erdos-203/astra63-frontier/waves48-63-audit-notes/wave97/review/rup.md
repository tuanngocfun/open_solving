# W97 RUP mathematical proof kernel and producer audit

**Scoped PASS for the actual five small finite instances; HOLD generic proof-producing solver and general proof promotion.** The verifier implements a restricted LRAT-inspired positive-hint RUP subset, not full RAT or general LRAT. For an addition clause C, contradiction by unit propagation from the active CNF plus negation of C establishes logical entailment of C. Repeated sound additions preserve all original models; deletion cannot invalidate entailment. Derivation of the empty clause therefore certifies UNSAT of the input CNF. This is distinct from demonstrating that the input CNF faithfully describes a particular mathematical covering problem.

## Independent reproduction (not just stock selftest)

Compiled the original C++ checker with `g++ -O2 -std=c++17 -Wall -Wextra`. Stock Python optimized checker selftest passed all seven controls. Independently re-executed solver, compared every JSON field of Python and C++ verifier outputs, and checked each learned clause by full-database unit closure (not the supplied hint chain). Moreover, enumerated every AMO-compatible selection of represented variable groups, including no selected variable, then counted assignments satisfying all or all but one point clauses. The exhaustive enumeration verifies UNSAT and inclusion-minimality for these selected point sets.

| L | Original clauses | Vars | Independent RUP additions | Consumed inferences | Original cone | Exhaustive AMO choices |
|---:|---:|---:|---:|---:|---:|---:|
| 6 | 3 | 2 | 1 | 3 | 3 | 3 |
| 12 | 22 | 12 | 8 | 64 | 22 | 125 |
| 24 | 22 | 12 | 8 | 64 | 22 | 125 |
| 36 | 174 | 46 | 581 | 5821 | 174 | 350000 |
| 48 | 113 | 34 | 124 | 1287 | 113 | 25515 |

Total 722 additions, 375,768 exhaustive AMO choices, no satisfying choice on any complete point set, and at least one exact witness when each point constraint was removed. The nine deletion counts at L36 are 192,192,192,192,96,168,96,216,96 (AMO-choice assignments, not distinct physical multipliers). Python and C++ agreed on all 11 receipt fields in every positive case. No general high-period certificate is claimed.

## Confirmed producer completeness defect on ordinary small CNFs

Ran exact truth-table reference on 1,027 formulae: all 256 clause-subset families over two variables (nonempty, nontautological unique clauses), 768 seeded three-variable families, plus three ordinary empty/initial-contradictory unit cases. The producer returned 294 SAT models, all independently verified, and 733 actual UNSAT statuses (no false classifications). **Only 221/733 UNSAT proof receipts were accepted; 512 were rejected.** This is a proof-emission bug, not unsound acceptance by the checker.

- Directly contradictory units in `[[1],[-1],[2]]`: the constructor emits an empty-clause proof ID before all originals have been allocated. It collides with the original clause-ID namespace and is rejected. Fix by allocating every original ID before proof emission, then derive a single empty clause from the conflicting units.
- Initial empty clause: producer returns UNSAT with no proof addition, so the independent checker correctly rejects the empty proof. Emit one canonical empty-clause RUP inference referencing the original empty clause.
- Need ordinary generic CNF proof regression beyond the five structured instances, particularly original clauses after a direct conflict and multiple initial unit conflicts. For every generated UNSAT receipt, use independently accepted proof, not solver status as release gate. This is important before introducing sequential-counter AMO auxiliaries, which may generate units when restricted points/variables are fixed.

Strict grammar claim should also be qualified: both verifier loops stop reading hint references once contradiction is established, so a positive unused reference after the consumed contradiction is not fully validated. Tautological additions likewise do not consume their hints. These are receipt/grammar issues only: the observed contradiction still soundly entails the added clause. The exact cone is the set of *consumed* dependencies, not a minimal UNSAT core. Document the accepted RUP subset, either reject all unused/unresolvable hints for strict mode or explicitly define them as ignored; compare positive proof outputs separately from arbitrary parser errors.

## Replay

```sh
g++ -O2 -std=c++17 -Wall -Wextra "$S/w97_rup_lrat_checker.cpp" -o /tmp/w97-rup-checker
python -BO "$S/w97_rup_lrat_checker.py" --selftest
python -BO rup_oracle.py "$S" /tmp/w97-rup-checker
```

See `rup_oracle.log`. Scoped small-instance evidence remains valid. No new frontier exclusion; 160/557 unchanged, no Batch 1B, keep PR #2 and Issues #3/#4 HOLD/OPEN.
