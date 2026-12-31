# W97 mathematical proof-input binding — independent peer

**PASS** for the independently generated small-period instances, **HOLD** for promoting arbitrary proof bundles to a complete-prime finite exclusion. The current RUP kernel proves UNSAT for the exact formula it receives. This is not by itself a proof that the formula contains all eligible primes or that its clauses encode the claimed ordered point set.

## Independent two-point check

Run on the unmodified W97 source, under `python -BO`, with exact arithmetic and exhaustive Boolean enumeration. At period L=12 the integer GCD is 455=5·7·13. Take the canonical ordered points S=[(0,0),(0,1)]. The full pool gives 6 variables, 5 clauses and 12 satisfying Boolean assignments (all 64 assignments enumerated). As direct modular witnesses, m=4 covers (0,0) via 5 and (0,1) via 13; m=9 covers (0,0) via 5 and (0,1) via 7.

The *restricted* mathematical subproblem using just p=5 instead gives 2 variables and 3 clauses: two distinct required residues must both be selected, which contradicts AMO. All four assignments fail. Both W97 builders A/B agree on the restricted formula; an independent single-step RUP check validates its contradictory clauses. This is a **valid proof of the restricted subproblem**, not a valid proof of the complete-pool two-point instance. It is not a new frontier exclusion, and it does not refute the W97 small-period proofs built using complete pools.

## Where the scopes differ

- `w97_canonical_cnf_builder.py:87–197`: default path freshly builds arithmetic records; optional explicit `prime_records` computes their digest without requiring complete factorization or freshly checked exact orders. A/B agreement checks the mapping conditional on records; neither route proves their completeness. Canonical point normalization and sortedness establish order, not arithmetic proof binding by themselves.
- `w97_m1_arithmetic_freeze.py:160–218`: full-record reconstruction is valuable and independently supported by M1 audit, but is a separate step from the proof kernel and does not authenticate an arbitrary DIMACS instance.
- `w97_sat_redteam_mutations.py:27–53`: fresh comparison helper regenerates full records and checks variable mapping and clause arrays; use its principle in production, not just in test fixtures.
- `w97_rup_lrat_checker.py:82–287`: successful RUP is sound for its CNF, not automatically its advertised arithmetic source. The Python/C++ agreement is useful but both can receive the same wrong mathematical input.
- `test_w97_master_regression.py:248–290`: crosscheck builds the two stock instances from fresh records; no generic certificate-bundle verifier binds every mathematical input into the proof acceptance result.

## Recommended one-entry finite proof contract

1. Specify a versioned finite model, positive integer L, proof scope, and canonical ordered unique nonempty S of pairs of strict integers in [0,L). Reject unsupported encodings and model versions; resource overrun or missing required data returns HOLD, not mathematical failure/success.
2. Independently compute G=gcd(2^L−1,3^L−1), verify the full prime-power factorization by exact multiplication, primality and minimal joint-order checks; pin known arithmetic when applicable without confusing an unpinned period with a pinned result. Do not accept caller-selected incomplete prime pools as certified instances.
3. Independently reconstruct required residues, the exact canonical variable map (sorted by p then residue), per-point positive clauses and versioned AMO clauses. For auxiliary encodings (future sequential AMO), all auxiliary IDs and their projection-equivalence theorem must be included. Verify exact equality of canonical point lists, record digest, variable map, clause arrays, DIMACS bytes and certificate manifest. A digest is a reproducibility receipt, not a substitute for the exact computation.
4. Bind the proof to those exact reconstructed DIMACS bytes, require a terminal accepted empty-clause derivation, preserve actual verifier receipts and caps. Generic proof producer output classified UNSAT without certified proof is only an intermediate result. A missing verifier or partial invocation must remain HOLD.
5. If SAT, reconstruct CRT and verify each chosen point directly; label only S-covered. If UNSAT with all preceding checks, label only the fixed-model period L excluded, and add to the frontier once eligibility and novelty are independently authenticated. Never infer issue #4 closure or global Erdős #203 closure.

The W97 12-file package therefore contains useful scoped components but not yet a unified general exclusion gate. Keep PR #2 draft/HOLD and Issues #3/#4 OPEN, and retain the 160/557 accounting. No new full-period result for 55440 or 65520 was established by this peer.
