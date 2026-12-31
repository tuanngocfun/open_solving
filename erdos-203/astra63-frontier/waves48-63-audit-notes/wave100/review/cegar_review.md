# Wave 100 bounded CEGAR: independent mathematical replay

## Scope

This is a fresh bounded finite-subset experiment, not a full-period exclusion proof. The separately independently verified junction-tree fan bounds do exclude the complete fixed-period pools for (L=55,440) and (L=65,520); a SAT witness for a smaller restricted point set is fully compatible with that result. No canonical GE100 result follows from this CEGAR replay.

## Method

The W99 clean independent mathematical replay strategy was adapted to W100. The stock source is unchanged. A wrapper records the actual residue map, CRT integer and point sequence passed to the stock runtime witness checker. Offline replay does not import the stock implementation or OR-Tools: it computes the exact integer GCD, verifies the full prime factorization and deterministic trial primality, reconstructs the CRT integer via a closed-form sum, checks coverage of every indexed point and the next uncovered point, recomputes genesis and round/terminal digest chains, and independently derives the Commander4 final CNF variable/clause counts.

From the extracted input directory or an environment with the input available on PYTHONPATH, run:

```sh
PYTHONPATH=<input>:<ortools-site-packages> python3 -B cegar_independent.py run cegar_trace.json
python3 -B cegar_independent.py replay cegar_trace.json
python3 -BO cegar_independent.py replay cegar_trace.json
```

The generation requested five seconds per period, with a 12-point seed. Actual observed outputs are the raw capture `cegar_trace.json`, the generation log, and independent replay receipts. The two replay modes were byte-identical, and the generated trace should be retained rather than expecting identical time-dependent solver round counts on another machine.

## Measured results

| L | SAT rounds | Accumulated point checks | Terminal points | Commander4 vars/clauses | Outer wall (s) |
|---:|---:|---:|---:|---:|---:|
| 55,440 | 68 | 3,094 | 80 | 4,425 / 10,871 | 4.957 |
| 65,520 | 64 | 2,784 | 76 | 4,305 / 10,517 | 4.938 |

All 132 raw CRT witnesses, 5,878 accumulated point checks and 132 next-uncovered point checks matched. Complete 55/56-prime factor pools and terminal sizing verified. Both outcomes were budget_reached. Both last appended point sets were unsolved at termination; neither prefix is an entire torus witness.

## Remaining contract limitations

* Stock `run_decoupled_cegar` does verify arithmetic of its SAT witness at runtime, but the receipt serializes only witness digests, not the raw residue map/integer. Mathematical replay requires the recorded preimages.
* `verify_cegar_receipt_chain` checks linked hashes and sequential round numbers only. It does not reconstruct the genesis from the arithmetic and seed, recompute the terminal summary digest and dimensions, validate witness arithmetic or point transitions, or prove a status. It is a hash-chain integrity helper, not an independent mathematical verifier. Stock selftest strips the round records.
* The advancing cursor is not a complete-grid enumeration under a final witness; points previously examined under different witnesses may no longer be covered. The newly appended point is not included in the latest SAT solve.
* The stock non-SAT status branch maps any result except UNKNOWN to unsat_subset; distinguish INFEASIBLE from model error and other statuses. The harness emits no independently verified UNSAT proof.
* The wall-clock budget is soft: compilation of the terminal CNF happens after the reported elapsed time, and solver time limits are not an entire-process deadline.

## Disposition

RELEASE the independent finite-prefix receipt and methods, not a new CEGAR-based global or period exclusion. The independently obtained strict fan certificates are separate. Retain Issue #3 OPEN and PR #2 HOLD for historical raw provenance and general semantic integration. Recommend a future typed CEGAR contract with full arithmetic witness preimages, genesis and terminal semantic checks, explicit terminal solve status, and an externally enforced hard deadline if it is claimed.
