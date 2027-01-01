# Council vote — original H3 / all48

**RELEASE only scoped proxy replay; HOLD Issue #4 and standalone gate.**

Independent comparison against the repository's Wave103 input ledger (SHA-256 715ca453cb5cd25ffdd8112931835e285fe3918f470a078cf2ae5fd1bebcbcd6): equality of every one of 48 row records and the entire summary, 523 prime incidences / 170 distinct, 511 tested / 218 live / 48 open. Re-executed the four prior artifact-pinned primality checks under -BO: 152 MR64, 17 Pocklington (97 proof nodes) and one ECPP, PASS. W104 alone uses SymPy's BPSW above 64 bits and is not that deterministic standalone proof.

New direct combinations-with-replacement evaluation of complete homogeneous A moments at q13 gave A6=7 and A8=3, even though |A|=4. Enumeration confirms 44/44 points covered by the q13 witness. The source's active A/B coordinates cut off above set cardinality (lines 1217,1282,1323), hence labels cannot be promoted to geometric elimination.

Exact CLI reruns: reversed range causes a successful empty result (PASS, rows_evaluated=0, exit0), whereas Row32 without pinned support and with 0.01s factor budget now rejects (exit1, W104_H3_ERR_UNFACTORED_COFACTOR). Fix selectors and separate selected-row vs all48 receipts. Existing pinned arithmetic remains valid; no Issue #4 closure.
