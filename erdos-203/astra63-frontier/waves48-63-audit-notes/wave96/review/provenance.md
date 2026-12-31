# W96 Issue #3 provenance review

**PASS for the 14 public roles in a complete external manifest; HOLD for historical completeness and Issue #3.**

Reconstructed public inputs directly from the three checked-in W67 shards (183/182/192, disjoint total 557), W89 certified85, W90 final numeric join45, W91 cohort prior22 and W92 directional rows8. The four certified sets are pairwise disjoint, yielding 160; the W89 claims total 213, leaving 53 unresolved claims and 344 other open periods, 397 total open. The W92 batch split is exactly 8/12/4/37. W92 fold and batch TSV are byte-identical. Independently recompiled the previous W95 C++ census generator and regenerated 49,240 unique (L,p) rows, all 557 periods represented. Exactly 14 public raw byte streams reconstructed with the pinned SHA-256 and row counts.

Using those actual bytes in a temporary directory, executed the incoming **unmodified** `w96_issue3_provenance_verifier.py --verify-manifest` under `-BO`. Results:

| Manifest | Exit | Status | Authenticated public | Unavailable historical |
|---|---:|---|---:|---:|
| All 14 public and one explicit unavailable historical | 0 | PASS | 14 | 1 |
| Legitimate single-role manifest | 0 | PASS | 1 | 0 |
| Complete public-only manifest | 0 | PASS | 14 | 0 |

Both `-B` and `-BO` stock selftests passed 5/5. The raw-byte verifier compares actual SHA-256 and line counts; this genuinely repairs the W95 external manifest omission. Strict metadata schemas close previous legacy-flag and absent-null issues. The `VERIFY_MANIFEST` path counts only successful actual file checks as authenticated public records, and labels historical unavailable separately.

## Remaining scope limits
- `verify_manifest_file` sets PASS when errors are empty and at least one public record was authenticated (not complete-role equality). PASS therefore means all **supplied** roles matched, not all expected roles were present. Require exact role coverage of 14 public and the explicit unknown historical entry for a release-level completeness check, or add clearly differentiated partial/full scope labels and counts.
- The stock SELFTEST uses canonical constants to construct metadata records; its `authenticated_public_count=14` is actually a count of successful metadata comparisons. The selftest also validates rejection of a mismatched byte stream, but does not authenticate all 14 production streams. Rename this field in SELFTEST to metadata count; do not infer actual manifest replay from its PASS.
- The byte verifier binds exact public streams and line counts; it does not independently parse/validate each role-specific record grammar, semantics or proof obligations. Exact digest equality against the already independently audited bytes is sufficient for byte identity, not a substitute for arithmetic meaning.
- The historical 748 is explicitly null/unknown, original W87/W88 artifact absent and UNSUBTRACTED. The modern 49,240-row census is not that historical stream; neither raw historical CNT_E nor all original S17/S18/S19 chunks, nor the full 65,145/10,163 provenance intersection has been recovered. The exact public 160/557 count is unchanged and no additional exclusion follows.

The governance recommendation remains **PR #2 HOLD / Issue #3 OPEN**. The positive full-manifest result is scoped to public evidence and does not resolve missing historical artifacts.

Replay: `python -BO provenance96.py PATH_TO_WAVES PATH_TO_W96_SOURCE`. See `provenance96.log`.
