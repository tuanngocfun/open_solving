# W94 gate and independent real-certificate red-team

**HOLD general promotion.** Audit ran the supplied W94 scripts against the actual W92 public files at review HEAD `fe59da3d0836d8d05afc8f00c5b501afa9192b65`. The pinned direction manifest still yielded all eight legitimate rows, worst bound `209171/234600`. No fresh certificate or new period exclusion is asserted here.

## Reproduce

From a scratch directory, with the W94 source ZIP extracted as SOURCE_DIR and W92 review directory at the exact pinned commit as W92_REVIEW_DIR:

```bash
python3 -B gate94.py SOURCE_DIR W92_REVIEW_DIR
```

The companion script prints actual exit status and returned fields. It needs no GMP package because the tested gate/real-verifier paths do not invoke one. It builds disposable copies, not writes to original evidence. The log is reproduced using the command above. A successful adversarial probe means a bad input was accepted by the supplied W94 program.

## Reproduced defects

1. **Per-track self-attestation still passes** (`w94_gate_peer_validator.py:144-194, 286-315`). Nine distinct JSON files from the gate's own generator carry self-declared PASS fields; set each case_count to 1, with no arithmetic output or actual per-track replay. Recompute each digest and binding, then root. Gate returns rc0, REPLAYED_MATHEMATICAL_GATE. Mandatory actual replay checks only eight known directional canaries, not T01–T09 semantics. The improvements over W93 reject explicit false/zero values, but a dishonest assertion remains sufficient.

2. **T08 does not bind rows to cohorts** (lines 229–266). Replace the rows by one live L=1 and a second fixture L=1, both pooled=false; give the live row fixture_only="true". Neither belongs to the 557-period model. Rehash root: rc0 PASS. Cross-origin duplication accepted because key is (pid,origin); fixture flag only rejects literal True. Require exact live row IDs derived from real replay and documented fixtures disjoint from live IDs, closed schema and strict bool.

3. **Incomplete join binding** (lines 196–225). Keep three pinned subsets unchanged, replace the join canonical set with [1], canary/inherited/remaining with [], batches with {}, counts with canonical=1, finite_union=557, remaining=0, and put contradictory total/certified/remaining in t09. Rehash root: rc0 PASS. This does not show that the three anchored subset hashes can be forged; it shows that the claims of full join and T09 consistency exceed checked facts. Require the existing PINNED_W92_JOIN_SHA256 and validate exact typed disjoint set joins, counts, batches and headers from pinned census.

4. **Real-certificate residual order membership is missing** (`w94_real_cert_verifier.py:201-243`): true residual prime `258367201` at L=10701600 has joint order 254800. Change that bin's order d to 10701600 (which divides L), recompute its step, first and tail using the verifier's formulas, preserving h/c. The prime is not even congruent to 1 mod this alleged order (remainder 1528801). Tail drops from 1/254800 to 1/7134400. Updated hash API replay returns PASS. Standalone `--verify-batch1a` returns rc0 PASS, all eight existing updated-hash mutations rejected, unchanged worst bound (which belongs to a different row). Merely checking AP capacity/product does not show the residual factors lie in the assigned order bin, nor that all omitted small primes were stripped. W92 peer independently factors actual six bins and checks minimal order, modular valuations and the complete pinned census; reuse those semantics. The gate's pinned original direction rejects this exact mutation, as does the second pinned selftest in the master harness: do not imply this altered direction clears that stronger entrypoint.

5. **Standalone CLI doesn't pin or derive GCD** (`w94_real_cert_verifier.py:311-350,470-485`). For L=10920000 retain only selected prime 7^2 from original known list; replace both fold and batch entries with 49, update direction header and row arithmetic to zero directional mass and tail. Standalone `--verify-batch1a` returns rc0 PASS, reports 670 known incidences (not 768), and all original eight mutation tests reject as before. The supplied CLI does not pass expected_dir_sha or verify PINNED_W92_GCD_SHA256; consistency of self-issued GCD cannot establish equality. The top-level master pins direction during its second phase, so this attack is scoped to standalone/general API path. Require exact GCD recomputation and canonical census or, for this bounded fixed release, all literal preapproved digests.

6. **Master live CLI accepts semantically false join** (`test_w94_real_cert_regression.py:313-404`). Use genuine direction/fold/batch and replace join.json with {"status":"FAIL","canonical":[1],"count":0}. Master `--verify-live-bundle` returns rc0 PASS: it only checks existence of join and invokes the real-certificate script, which never opens join. It does not call gate peer or verify joins. This is directly relevant to W94 playbook Batch1B entry criteria. Require full joined cohort arithmetic, not presence.

7. **Missing fixtures selftest returns success** (`w94_gate_peer_validator.py:337-344`). Explicit empty --real-dir yields rc0 PASS with "SELFTEST_NO_REAL_DIR_NEGATIVE_ONLY", without executing any negative test. Distinguish fixture-only/nonexecution with SKIP/FAIL if required and make master require exact execution receipts for live gate. The bounded canary arithmetic itself can still be independently verified.

## Acceptance and next work

Preserve 160/557 verified finite exclusions and 397 unresolved: no new period claimed. Retain actual 8/8 result from pinned source with independent fresh GMP where available. Do not clear Batch1B until a generalized verifier binds complete authenticated inputs, recomputes native GCD, proves complete stripping/bin membership and exact directional mass, authenticates canonical joins and runs real per-track checks rather than signoff booleans. Retain PR #2 draft/HOLD, Issues #3/#4 open for remaining provenance and original mathematics. Do not describe arbitrary self-issued digest as trust anchor.
