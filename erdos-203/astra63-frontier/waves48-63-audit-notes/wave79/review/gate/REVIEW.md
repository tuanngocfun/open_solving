# Wave 79 release-gate audit

Original ZIP 106,829 bytes, SHA-256 `40ad94655ba9b13f84db2734d80bf0593cb8fd2a2f30ed9e2e0450fe449fa866`; 16 entries; 15/15 payload hashes. External preflight at clean `70c6167b38ffe2e745abfa824d304f129e0824e9`: 301/301 pins, 17/17 archive mutations. Direct T08 run: all 54/54 negative mocks and 9/9 positive controls, exact shared module. The source improvements indeed reject zero measured S19 count, missing required check names, duplicate executed IDs, and incorrect required flag token sequence.

## Remaining report-consistency gaps

The local synthetic-summary tests in `contract_regressions.py` invoke the actual production validation adapter. One of six fixtures is correctly rejected (zero T06 period count); five demonstrate incomplete consistency checking: T02 accepts a summary that contradicts the zero-lift conclusion, T04 accepts zero strict drops and zero remaining proofs, T07 accepts contradictory partial residual and BPSW-only counts, T08 accepts mismatched negative and positive totals, and the outer preflight accepts a mocked exit-zero inner summary with status FAIL. These are *mocked contradictory summaries*, not observed incorrect outputs from the actual mathematical producers. The current production runner uses fixed commands and each source producer may enforce stronger invariants internally. The results therefore establish a schema/report-contract issue, not a false mathematical conclusion or a compromised repository.

A next revision should validate the published quantitative conclusions and cross-field identities (including nested counts), and validate the outer summary's status, expected label, exact track set, empty errors/skipped, AST status, and individual results before preflight PASS. Bind source archive hash externally as part of release provenance. Preserve reproducible actual track outputs rather than inferring a gate success from mocks.

Individual genuine track outputs are separately reviewed; see completed full dispatch below.

## Full end-to-end dispatch (subsequently completed)

Executed the supplied external verifier with original ZIP, pinned checkout, and `--dispatch-gate`. Actual exit 0; empty stderr, 301/301 pins, 16 archive entries. The actual unified run completed in 98,571 ms, all nine tracks PASS, 12 Python AST files, semantic contracts enforced, empty skipped/errors. Root additionally checked the returned label, exact nine-track identity, all per-track statuses and AST flags. See `full_dispatch.json`. This provides genuine positive end-to-end evidence despite the synthetic consistency limitations above. It does not establish complete mathematical proof or historic provenance.
