# Independent review of the submitted Wave 92 toolkit

Archive SHA-256 `02fd99c347a1ce69507b20f364d2bb4f73af5e9922fddd46f5bfd0cf505d57b0`; 52,286 bytes. CRC, names, lengths and all 13 supplied hashes matched. The incoming source is not redistributed. Findings below describe the original toolkit, not the independent public proof scripts.

## Confirmed repairs

All ten Python entry points passed their self-tests; the master inspects 13 deliverables and runs nine children. The negative suite passed 24/24. The fresh self-test ran 11/11 with native GMP, 12/12 in fallback mode with the missing-GMP control. The production CLI rejected the old subset modulus. Missing gate tracks, stale hashes, symlinks and duplicate provenance identifiers now fail. The orbit calculator matched 1,150 comparisons, including the old odd-coset counterexample. Float proof weights and invalid index cases now fail.

## Reproducible blockers

1. **Master and gate.** In a disposable copy the Exp1 child emitted FAIL with exit 0; the master reported PASS. Exit 1 correctly failed. More importantly, assigning **nine distinct** JSON artifacts with each track's own ID, math_replay_status FAIL and an empty periods list, then updating their digests and the root, still returned ALL_5_GAPS_PASS. One shared failing artifact, negative cohort IDs and a relabeled revision were also accepted. Rehashing is necessary, not sufficient. Require parsed outcomes, canonical period sets, exact full input revision and a separate recomputation of each track.
2. **Issue #3.** The ledger CLI checks metadata but skips the artifact root. It accepted absent and changed files. With explicit disk verification the same invented join digest passed for both zero and 10,163 intersection rows. Neither value is established. Authenticate original inputs, derive the intersection from IDs and recover the historical chunks and raw records. See [gate review](council_gate.md).
3. **GCD versus proof.** The CLI accepted the self-test fallback flag in verification mode without GMP. Correct GCD rows with extra impossible mass claims also passed: these fields are ignored. A matching digest of a single arbitrary byte was enough for the factorization label in a zero-tail helper. Bind and recompute the actual factor and mass witnesses.
4. **Issue #4.** The strict neg1 event and the index event are disjoint. In the archived 533 W records there are 11 strict neg1 examples, not zero, and zero Kummer hits. The proposed affine 65-line lower bound needs two nontriviality conditions. [Algebra and correction](council_h3.md) · [Finite examples and references](h3.md). No derivation of the original 48 rows, mixed terms, all-k argument including r=1 or simultaneous assignment follows.
5. **Experiments.** The W92 fixture at 65,520 is different from W91's. Using the 19 supplied primes plus 79, 97 and 113, the joint-order sum is 65423/65520, still below one. The code uses a historical constant for its greater-than-one demonstration. This does not reverse the earlier result on a different input or prove coverage. A truthy string also bypasses the tail distortion guard. See [experiment review](council_exp.md).

**Retest first:** pin the eight positive controls and reject altered membership, residual, endpoint and contradictory status after all producer hashes have been recomputed. Leave other batches uncredited.
