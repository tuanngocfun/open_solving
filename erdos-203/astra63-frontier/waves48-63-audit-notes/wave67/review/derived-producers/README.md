# Wave 67 hardened producer audit

**Verdict: parser repairs are real improvements but the shipped three producers
are not fully fail-closed. Issue #3 remains OPEN, irrespective of parser tests.**
No mathematical formula in the producer arithmetic was changed by this audit.

## Verified against the source archive

- Original S18, S20 and GL all compile with g++ C++17, -Wall -Wextra, no warnings.
  The original S18 unit suite passes 590/590. Independent replay of the 16
  advertised malformed/missing-input cases returns rc=2, no output file.
  See `legacy_negative_replay.log` and `s18_unit.log`.
- The strict derived copies compile with the same flags; the additional harness
  reproduces original fail-open behavior and rejects 46/46 malformed test cases
  in the derived copies.
- The original GL accepts thread count zero and emits L=0, FREE_EQ_1, empty
  G_L_free for requested L=4, reporting one closed period despite no worker
  running. This is invalid producer output, not a genuine mathematical result.
  It also quietly discards an incomplete last row and an overflowing last
  integer token, and accepts a completely wrong header (all rc=0).
- Both original Stage-B producers accept an invalid start argument (`atoi("junk")`
  is zero) with duplicate L=4 inputs and emit two duplicate records successfully.
  The source also silently clips an excessive requested count, allows negative
  counts other than -1, does not detect an EOF parse failure after a valid
  prefix, and has no overflow guard for start+count. Reference-census parser
  silently overwrites duplicates and ignores out-of-range indices or malformed
  suffixes; the computed census itself is still checked numerically, so this
  alone does not imply an incorrect genuine mathematical result.
- In the derived copies, strict full-token conversion, positive bounded row IDs,
  unique target periods, complete explicit slices, strict census rows, GL
  header/row shape, positive worker count, SPF domain checks and output stream
  state replace fail-open behavior. GL validates all chunk input content before
  computing; arithmetic remains unchanged. The GL cap/domain restriction
  matches its existing sieve logic (SPF indexed by L, therefore P >= maxL).
- Actual W66 regression rows are reprocessed under the derived copies with full
  original cutoff values: three S18 in95 rows, three S20 rows and three GL D1
  raw rows with P_cutoff=5M. All 75 non-timing fields match. This is a targeted
  replay, not a full replay of the 875 missing S18 original shard records.

## Reproduction

Use a fresh temporary build directory and the authenticated Wave64 archive,
Wave66 extracted archive and Wave67 original extracted source files. The
Wave64 archive SHA-256 is
`8b97000002e34b8475c56a4f8cead1dfb3d6ae3211fdcb2614325e24b017c5a0`;
the two reference census members observed are S18
`e3c4728f680416e5a9ec5d8d2f86466c1454c7d14204075ea24778c4e789e893`
and S20
`0ca0c87348fec2e40a92438f2413520f2d7eb8567b063f492e7bfad0e0823343`.
Wave66 original archive SHA-256:
`0e8a89d2e75f87b51d03e29577ea6b769358b7d23d2186ebe5c7fef6410867f8`.

```bash
python3 -B test_producers.py \
  --build-dir "$(mktemp -d)" --w64 "$W64_ZIP" \
  --w66 "$W66_EXTRACTED" --w67-source "$W67_EXTRACTED"
```

The harness compiles all six binaries, runs the negative cases, reproduces six
original failure cases, checks nine genuine records and runs 590 S18 unit tests.
The binaries and all generated data are temporary, not committed.
Its stored replay log is from the same code before adding the explicit W64 archive
hash check and portable --w67-source parameter. The archive hash was separately
checked against the exact pin above.

## Scope limits

The derived producer does not certify the known-sum/saving inputs passed to GL,
bind the original W64 provenance to the repository, recover eleven source shards,
or establish global correctness. The output stream check detects write errors
but is not an atomic-output transaction; callers should use fresh distinct output
paths (no filesystem aliases) and a separate semantic verifier. No claim of all
malformed inputs being impossible is made. Keep Issue #3 open pending full replay
and provenance, regardless of these parser fixes.
