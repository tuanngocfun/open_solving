# W64 archive provenance (Wave 67 independent audit)

The authorized original `erdos203_waves_48_to_64_archive.zip` was rechecked byte-for-byte.
- SHA-256: `8b97000002e34b8475c56a4f8cead1dfb3d6ae3211fdcb2614325e24b017c5a0`
- Entries: 393; manifest: 392/392 exact SHA-256 matches; full member-name equality.
- Selected original inputs, S17 in95 shard output files and S19 W62 input/output shard, plus selected S18 inputs/outputs: 33 original files, preserved at their original archive-relative paths under `selected/`.
- The full original manifest is `ARCHIVE_SHA256SUMS.txt` (relative to the original archive root); `SELECTED_SHA256SUMS.txt` checks only files staged here. Run `sha256sum -c SELECTED_SHA256SUMS.txt` from this directory.

**Scope:** This is a provenance checkpoint, not a full mirror or a full replay. Large CNT_E, CAP_AP, cumulative tables and other original members are not vendored here. The 11 original S18 shards were not present in the archive; recovered cumulative rows are not authentic original shards. Historical source/logs are preserved as evidence, not automatically endorsed. Issue #3 stays OPEN until the full certificate inputs and exact replay are available and all semantic checks pass.
