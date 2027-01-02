# Bounded CEGAR mathematical audit

## Scope
Stock Wave 99 source remains unchanged. This review concerns the finite mathematical evidence, not a full-period exclusion. The two periods are L=55,440 and L=65,520.

## Observed evidence-contract gaps (source review)
- The producer checks a complete CRT witness against current finite points at runtime. The record serializes only the witness digest, not the actual residue map or reconstructed integer; independent verification is therefore impossible from the stock serialized output alone.
- `verify_cegar_receipt_chain` verifies sequential round numbers, linked hashes and the last link. It does not recompute the genesis from its inputs, validate the witness preimages, replay the point additions, or recompute the terminal summary digest, count, status and clause/variable counts. Its name is reasonably narrow, but it cannot establish mathematical receipt validity. The self-test omits round receipts from its returned summaries.
- The scan advances a cursor as each old witness is considered. It is not a fixed-grid enumeration under the final witness: points covered by earlier witnesses may be skipped thereafter. Each appended point is legitimately uncovered under its contemporaneous witness; after the last successful round, the newly appended set has not yet been solved.
- The producer maps all non-feasible/non-OPTIMAL solver results other than UNKNOWN to `unsat_subset`, which should be distinguished from an actual UNSAT proof; only INFEASIBLE supports a solver-level UNSAT result. No independently checked UNSAT proof is emitted by this harness.
- This is a soft elapsed target (setup is before the loop, solver timing is a per-call time limit, terminal CNF compilation follows the recorded elapsed measurement). Do not claim a strict process-wide wall-clock deadline from it.

## Independent replay
`cegar_independent.py` captures actual mathematical witnesses through the stock verifier call, then checks the direct integer gcd, complete prime-power product and deterministic primality, closed-form CRT, exact modular cover of every finite point, deterministic next omitted point, all chain digests, final digest and independent Commander4 size counts. The replay does not use OR-Tools or the stock binder; only generation imports them.

Run in the extracted Wave 99 environment:
```sh
PYTHONPATH=<incoming>:<ortools-site-packages> python -B cegar_independent.py run cegar_trace.json
python -B cegar_independent.py replay cegar_trace.json
python -BO cegar_independent.py replay cegar_trace.json
```

## Decision
Retain captured finite-prefix evidence within its explicit scope; keep Issue #3 and PR #2 open. Neither large period is excluded. Recommend independent checker with explicit typed raw round witnesses and exact genesis/terminal checks, plus bounded solver status separate from proof certification.

## Observed results (15 seconds requested, OR-Tools 9.15.6755)
| Period | SAT rounds | Accumulated point checks | Terminal points | Commander4 vars/clauses | Outer wall |
|---|---:|---:|---:|---:|---:|
| 55,440 | 88 | 4,884 | 100 | 5,361 / 13,170 | 15.195s |
| 65,520 | 98 | 5,929 | 110 | 5,892 / 14,460 | 14.954s |

All 186 raw witnesses and 10,813 current-point checks passed. Both outcomes were budget_reached; the final appended set is unsolved. Both finite sequences passed the independent replay under -B and -BO with byte-identical output. Runtime/round count differs from original package's reported run (machine/time-dependent). The first observed outer wall exceeds 15s, consistent with a soft budget. No new full-period exclusion.
