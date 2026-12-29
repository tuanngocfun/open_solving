# Wave 82 report-consistency review

Baseline: pinned Wave 81 head `914d2112fdab9a8c60398037a4931aeabf639b46`.

## Replays

- `python3 -B -O source/w82_t08_gate_selftest.py --repo REPO --out t08_live.json`: PASS, 134/134 negative mock controls rejected, 9/9 positive controls, 5/5 specifically labelled earlier Wave 81 council gaps rejected.
- `python3 -B -O reconcile_details.py T01_JSON T03_JSON T02_JSON`: PASS. This standalone review checker reconciled actual reports produced by specialist tracks; it is not a general proof verifier. It checked partition record counts, key uniqueness, elimination-weight histograms, six direct local cover witnesses, and overlap identity; exact rational representations, disjoint matching and mass accounting on each of three GE100 pilot records (known and full tail); integer cover 88-pair counts and D-slot arithmetic. The concrete output is `detail_reconciliation.json`.

## Remaining limitations of the report interface (not failures of these live computations)

The earlier five reported aggregate field inconsistencies are now explicitly covered by exact equality and partition checks. However, aggregate counts and a nonempty Boolean check map do not establish completeness of detailed records:

- T01 checks aggregate partition sizes but does not reconcile the supplied lists, key uniqueness, histogram or cover witnesses. The review script checked the actual lists and six witnesses.
- T02 checks selected integer-cover and lift aggregate declarations, not the reported underlying sets/pair-count identity or all multiplicity details. The actual report arithmetic agrees.
- T03 checks exactly the three named pilot keys but does not require their subsidiary records to be populated or reconcile the exact rational known-only and full-tail bounds. Indeed, the source T08 synthetic positive control intentionally supplies empty dictionaries for all three pilot records. The live report has all three populated, and the detailed arithmetic agrees; all full-tail estimates remain above one, so no non-coverability conclusion follows.
- The outer validator reconciles head and track IDs/counts, but does not itself require a matching `total_checks_passed`, a present empty `errors` field, or complete per-track check-name inventories. The genuine runner computes these itself; the scope here is interface-level reporting, not a claim that the actual runner has produced an incorrect result.

Prioritize checking the report's exact mathematical details against source artifacts rather than expanding a count of synthetic fixtures for its own sake. No issue closure or theorem release is supported by this review alone.
