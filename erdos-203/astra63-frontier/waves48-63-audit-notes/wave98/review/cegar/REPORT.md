# Independent Wave 98 decoupled CEGAR audit

Scope: finite point-set exploration for fixed periods, not a global proof. Incoming files unchanged. OR-Tools 9.15.6755; gmpy2 2.3.2 installed in isolated dependency target.

## Actual stock replay

`PYTHONPATH=... python -B w98_decoupled_cegar_harness.py --period L --budget 20`, sequential periods, exit 0 both. Runtime is host-dependent and runs were performed alongside other auditors.

| L | Verified SAT / uncovered | Final points | Internal seconds | Commander4 vars/clauses |
| --- | ---: | ---: | ---: | ---: |
| 55440 | 139 / 139 | 151 | 19.5331 | 7158 / 17690 |
| 65520 | 136 / 136 | 148 | 19.4931 | 7131 / 17613 |

Both outcomes budget_reached; reported 201 rounds not reproduced on this host. No strict exclusion. Native AddAtMostOne genuinely avoids building pairwise DIMACS in the loop.

## Independent captured trace replay

A separate 20s run per period recorded each actual SAT witness via the original function call, then each original uncovered point. Wrapper does not change solver choices, points or arithmetic. Replay stdlib-only checks exact full GCD, every supplied prime by deterministic trial division, complete prime pool by stripping multiplicities, each CRT residue, every accumulated point via direct modular exponentiation, each uncovered point, point-set digest and pairwise/primary sizing. 138/146 SAT witnesses and corresponding uncovered points (284/284), 11,109 + 12,337 = 23,446 direct point-coverage checks, zero mismatches. Terminal point counts 150/158 respectively; no final appended set is shown solved.

```sh
PYTHONPATH=/path/to/deps python -B capture_trace.py /path/to/unchanged/w98 55440 trace_55440.json
PYTHONPATH=/path/to/deps python -B capture_trace.py /path/to/unchanged/w98 65520 trace_65520.json
python -B replay_trace.py trace_55440.json trace_65520.json
```

Stored compact trace retains initial points, ordered prime list, per-round CRT integer and residues, and actual added point. Numerical replay is deterministic on stored witness data; solver exploration rounds vary by runtime.

## Scope and remaining obligations

- Stock summary includes counts and digest but no raw point/witness sequence, so the earlier reported iteration count cannot be independently audited from the supplied ZIP alone. This independent trace addresses our replay, not the original.
- The budget is a soft deadline, not a guaranteed hard wall bound: initialization before deadline checks, solver overhead, candidate sampling and terminal encoding sizing are not individually deadline-checked. Both stock 20s runs and capture runs completed normally here.
- CP-SAT INFEASIBLE is a discovery signal; it must be followed by complete-pool canonical CNF and verified proof before accepting a finite exclusion. No such signal arose.
- Sampling no uncovered point would not imply full-grid coverage; stock correctly labels it bounded only.
- No claimed change to 160/557 frontier, Batch 1B, or historical provenance.
