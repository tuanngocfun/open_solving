# Independent council — production gate verdict: HOLD

Reviewed specialist evidence and source independently. The actual archived source gate reports RC14 for the included `census.log`. The 18 fixture mutations are useful hygiene tests but not the claimed end-to-end production acceptance: no checked mandatory command table binds mathematical receipts to a specific certificate, exact theorem domain, or independently computed result. Missing Lean content, unknown receipt schema, and missing GMP linkage are particularly material.

## Independent adversarial test: post-validation certificate rewrite

Executed `python3 -B council_gate_tamper.py` using disposable fixture trees only. The fixture's checked Python child preserves its ordinary receipt but rewrites its own pinned certificate after the gate has verified manifests, ZIP equivalence, and JSON schema. The replacement has a boolean witness count and omitted required fields. Both outer -B and -BO runs return RC0 / PASS (dual children enabled); the certificate hash changes from `3aa196e262092bb70a48a2b595ab30e3145a1e08db4f90d60c09da6118906a24` to `90ca40441ec0e8099053fe4893e6f5544950a2782506294f8194475806d422c4`. See council_gate_tamper.json. This is a deliberately re-pinned synthetic fixture, not a bypass of the original externally authenticated archive.

The integrity and semantic phases are disconnected: the child executes with the package as writable working directory, and the gate never checks that the same certificate persists through completion. Require immutable, independently pinned inputs; isolate verifier execution and outputs; verify all hashes after each child as a defense in depth. An independent semantic verifier must still check exact expected claim content and the complete set of mandated children. Do not treat source-code hygiene or stable receipts as a mathematical proof.

Vote: HOLD PR #2 / Issues #3 and #4 OPEN. Individual mathematical results may receive separate scoped release when independently established.
