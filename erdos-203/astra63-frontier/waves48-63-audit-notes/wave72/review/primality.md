# Wave 72 independent primality and scope review

**Verdict:** scoped PASS for authentic artifacts; HOLD on Issue #4 closure and on calling the Wave 72 unified gate a mathematical replay.

## Executed tests

- Independent reconstructed public-input hierarchy from the prior uploaded W65, W66, W67, W70, and W71 artifacts: Wave 72's exact seven SHA-256 pins matched all files under Python `-B -O`. Re-ran the same check directly against the authenticated repository at full HEAD `346920af68101f709d384a24066d3c3ba33f2cb9`: 7/7 matched.
- Ran the actual W71 wrapper (not the W72 hash-only script) on these exact inputs after checking the W70 runner hash separately: exit 0 in 9.84 s elapsed, with 431 covector classes; 1,225 primal and 1,225 dual witnesses; 64 lift cases, 26,756,368 points and 33,224 escapes; 137/137 MR64, 17/17 recursive Pocklington targets (97 nodes), 1 23-link ECPP chain with terminal 2270707041304381, and 3 separate absent maxima.
- Strict ECPP's 9/9 mutation/regression cases passed, as did duplicate-Pocklington-factor rejection, six known composite controls, one outside-MR64-domain refusal, and two pin/schema negative checks.
- See adjacent `primality_pins.log` and `primality_live.log`. These are new execution logs; no new target was proved in Wave 72 itself.

## P1: hash gate is not a proof runner

`run_w72_primality_7pin_check.py` reads bytes, checks SHA-256 and CRLF, and exits. It neither invokes the W70 runner nor imports/checks its mathematics. In `run_w72_unified_gate.py` the STEP4 label is a pin check and is honestly named as such, but the synthesis describes it in a self-executing mathematical gate. Passing STEP4 does not demonstrate that current proof dependencies can execute, that the proof runner passes, or that the model is valid. Keep the successful seven pins and invoke the W70 runner with explicit paths to its six correctly pinned inputs after verifying all seven. The W71 wrapper is optional if its own bytes are pinned as an eighth dependency; directly invoking the seven-pin-checked W70 runner is simpler. For reproducibility, run `sys.executable -B -O` and propagate nonzero return codes. Distinguish a separate artifact-only mode from full mathematical execution.

## Support accounting

Directly recomputing counts from the genuine 48-row TSV and JSON (not trusting the Wave 72 prose) gives:

- 523 distinct candidate-prime incidences counted over factor rows (not necessarily globally distinct prime values);
- 511 distinct root triples `(row,q,m)`, 269 distinct `(row,q)` pairs, 155 distinct root-bearing q values;
- 218 historical live root triples in 179 distinct `(row,q)` pairs;
- 254 candidate-minus-root-bearing incidences across all 48 rows, minimum 3 and maximum 10 per row; gap histogram: 3:6, 4:9, 5:17, 6:6, 7:4, 8:4, 9:1, 10:1;
- Three omitted maxima are (43,147939959), (44,1751621012430827), (46,584349321811). They are pairwise distinct and disjoint from the 155 root-bearing values. The strict runner verifies their MR64 primality; Wave 71 independently checked no admissible roots. Thus 158 proved distinct moduli and 251 still unenumerated candidate incidences, not 251 necessarily distinct primes.

The public W65 generator builds `all_bad_primes` internally in `analyze_h3_factor_z` but returns only the count/max/tested root entries. In particular it iterates the entire set then discards rootless q values from the exported `tested` rows. This explains why the gap is plausible, but count subtraction is not a constructive support proof. A small generator instrumentation retaining `sorted(all_bad_primes)` can expose the list without redoing the mathematical derivation, then each per-row resultant/content source should provide its signed integer, product of exact prime powers (with valuation equality), and an explicit admissible-root list including empty ones with independently checkable finite-field factor or gcd certificate. Deterministically certify all distinct missing primes (MR64 only in its valid domain, larger values Pocklington or ECPP). In the W65 underlying generator, `sympy.isprime` alone is not a deterministic proof beyond 64 bits, so an enumerated list is not yet a completed ledger.

Issue #4 remains open until this support partition and the separate remaining global cofactor-fiber compatibility proof are verified. No default-branch merge or external mathematical claim recommended from the scoped primality result.
