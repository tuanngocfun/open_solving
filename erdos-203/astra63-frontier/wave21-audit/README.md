# Wave 21 independent audit

**Erdős #203 remains open.** This directory contains audited partial results in the existing B0b finite-cover/index-bounded model, plus a separate cube-order census audit. It does not establish a global budget below one; the proposed numerical improvements are subject to their stated inherited assumptions.

## Read first
- [Independent report and exact synthesis](w21audit/WAVE21_INDEPENDENT_AUDIT.md): what was rerun, rejected, and remains conditional.
- [Reproduction guide](START_HERE.md).
- [SHA-256 manifest](SHA256SUMS.txt) and [ZIP consumer replay log](quick_replay.log), [Git-layout fresh replay log](git_quick_replay.log).

## Logical layout
| Directory | Contents |
| --- | --- |
| [LP](w21audit/work/lp) | New survivor–complement LP proof, exact constraints, dual vectors and consumers |
| [Rho](w21audit/work/rho) | Replayed base-orbit geometry, independent first-moment checks, directional finite-row cap |
| [Model B](w21audit/work/model_b) | Exact positive-wheel suffix transfer |
| [Cube](w21audit/work/cube) | 40,000 low-order and 83,268 exceptional-order cofactor audit, independent partition and logs |
| [Collision](w21audit/work/collision), [occupancy](w21audit/work/occupancy), [weighted factorial](w21audit/work/weighted_collision) | q=29 local counterexample, five-row all-offset pilot, new lemma and tests |
| [Schedule](w21audit/work/schedule) | Causal coupling audit, exact conservative DP, moment thresholds |
| [Release gate](w21audit/work/release) | Fail-closed verifier and negative tests |
| w14audit, w17audit, w21audit/w18 through w21 | Pinned historical inputs, retained under their source-wave names for replay |

The prior Wave 12 inputs are reused from the adjacent [wave12-audit](../wave12-audit) directory rather than copied. The staging tree of the Wave 20 release gate is recreated in a temporary directory from exact SHA-matching files; it is never committed, and the previous duplicate staging/pkgs copies have been omitted. No ZIP, build binaries, caches or temporary result trees are checked in.

Run from this directory:

```sh
bash replay_quick.sh
```

This is a standard-library certificate consumer, not a full independent DFT or phase-score producer. The report distinguishes fresh runs from inherited ledgers. The proposed Model A synthesis has exact conditional upper numerator 2703575968196257434658833 at scale 10^24; the Model B synthesis is separate. Both are above unity.
