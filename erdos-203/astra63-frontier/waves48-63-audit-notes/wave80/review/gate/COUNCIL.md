# Independent gate council — Wave 80

**Engineering replay PASS; release governance HOLD.** At the pinned review HEAD `44bd926ac607c66503de672eedaa36e86324b3a2`, independently reading the actual dispatcher JSON confirms 375/375 transitive pins, 17/17 archive negative controls, 9/9 tracks, no errors/skips, all 71 per-track checks true, and 19,010 ms unified elapsed. The original ZIP digest is 909df71480132a74aba2b03a0f349a7a5815d5dbd2829dcb2ea8c8689a333810. The `--dispatch-gate` invocation alone is expected to return FAIL (0/0 archive negative controls); both flags were then used in the successful actual replay. Neither the live mathematical computations nor actual verdict are invalidated solely by the report-contract limitations.

## Remaining report-consistency limitations
- Root's 8 independent local fixture checks show that T02 finite-rank count and missing-count fields, T03 survivor count, T05 strict-drop count, T06 new width-64 bound, T07 exponent sum, T08 total count, and T09 schema-rejection count can disagree with the PASS label without rejection. These are in-memory test summaries, not failures of the live numerical results.
- The outer validator checks each nested status but does not independently validate each nested check dictionary, metric, nested track identity, or aggregate track counts. The existing outer self-test positive fixture has only status/script/check-count/time, not a full track record; its expected pin count is 301 (old scope), whereas production correctly uses 375.
- The standalone unified runner records a constant pinned HEAD; the outer preflight is responsible for checking the actual checkout and all pins. Do not treat a standalone runner PASS as the equivalent of the full external preflight. The default-branch hash in the report is also a constant, not a fetch of the remote default branch; separate Git ref verification is necessary.
- AST 0/0/0 checks are a useful syntax convention, not mathematical exactness or proof of arbitrary runtime behavior.

## Recommended bounded repair
1. Treat the released dossier as an exact versioned report: require the claimed integral fields and cross-field sums for each track, not simply a PASS label and a small subset of checks. Distinguish reproducible fixed census counts from genuinely extensible bounds. Require the T08 total field and category counts.
2. Revalidate nested records in the outer gate with the same semantic contract, and reconcile total/passed/failed counts, elapsed fields if reported, and exact track IDs. Update the positive mock to contain genuine full-shaped records and use the current pin count. Keep baseline fixtures and explicit separate live execution evidence.
3. Document the exact full invocation (both flags), or make dispatch imply the archive controls. Authenticate externally supplied release digest against a trusted recorded digest; an archive's own manifest establishes internal integrity, not provenance in isolation.
4. Keep mathematical proof gaps and historical provenance separate from engineering acceptance. A gate replay checks only its implemented model and finite obligations. Hold PR #2 in draft and issues #3/#4 open until proof/provenance obligations are discharged; no claim of resolution of Erdős #203.

Evidence: full_dispatch_both_flags.json, full_dispatch.json, preflight_negative.json, report_consistency.json.
