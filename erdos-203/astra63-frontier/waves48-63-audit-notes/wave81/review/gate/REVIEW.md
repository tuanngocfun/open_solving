# W81 gate peer review

**Actual execution PASS; report-contract scope HOLD.** Independently parsed the retained full-dispatch JSON at pinned input d8b90c1ecadac036fc0fdc9e2e0626ac85fd5b8e. Verified 450/450 transitive pins, 17/17 archive negatives, 9/9 live tracks, 68/68 individual checks true, no skipped/errors and successful outer validation. Unified elapsed 44,958 ms. The actual T08 standalone output reports 104/104 negatives rejected and all nine positive track controls accepted.

Re-executed the root's local report fixture script (python -B report_consistency.py <source-dir> full_dispatch.json): output byte-identical to the retained report_consistency.json. All eight prior track-field contradiction fixtures and the prior nested-outer contradiction now reject (9/9). This is a real improvement over Wave 80. Also checked the unmodified report directly for the T01 split 42+76=118, T02 233+176=409, T05 orbit partition 8+9+3=20 and T07 6045+36=6081, all exact.

## Remaining local report-contract limitations

The new fixture results identify five still-accepted contradictory or incomplete report records. T01 permits zero completely factored strata although reported computations require 56; zero Bezout identities, zero total exception roots despite 42+76, and zero candidate prime incidences despite the nonempty census. T05 accepts zero ties despite the 8+9+3 partition. These are report integrity deficiencies in a mathematical checker, not discrepancies in the actual computed output. No remote systems were tested.

Other important distinctions on code review: T02 only requires aggregate elimination-plus-remnant totals to reconcile, but does not independently compare outcome rows or per-shape partitions; T08 enforces a much weaker floor than the reported 104 controls; T06 width64 floors are not equalities; outer report validation checks the supplied top-level head but does not reconcile nested repo_head with it. For reproducible versioned evidence, require each declared census field and its natural partition equalities; require the complete mathematical check-name set and bind nested input identity and manifest totals. Retain a separate live execution record. A checker label cannot itself establish all-prime arithmetic realizability.

## Recommendation

Archive the actual PASS and the independent tests. Fix schema consistency on changed W81 fields without interpreting these synthetic inconsistencies as failures of the live calculations. Keep PR #2 draft/HOLD and Issues #3/#4 open on their separate arithmetic/provenance obligations; this gate result is not proof of global Erdős #203 closure.
