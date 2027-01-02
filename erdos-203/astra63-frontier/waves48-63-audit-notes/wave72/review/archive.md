# Wave 72 archive integrity — independent audit

**Verdict: authentic package PASS; generic manifest/metadata contract incomplete.** SHA-256 of submitted ZIP is `65dfb747d7df035e3192f46c5aee63934a20799a5ae467aa4d0958e1d42a86f1`. Independent examination found 11 regular members, 10 manifest rows, and zero CRC errors. The supplied checker under Python `-B -O` returned 11/11 byte matches and rejected all seven supplied negative fixtures. This certifies the actual archive's internal consistency, not its mathematical assertions.

## Harmless local contract checks

A synthetic two-member archive containing only `note.txt` and its manifest was verified under Python `-B -O`. The original verifier returned 2 (accepted) for all four of the following:

| Fixture | Observed | Desired |
| --- | --- | --- |
| Ordinary manifest with one row | Accepted | Accept |
| Identical duplicate manifest row | Accepted | Reject duplicate row |
| Two contradictory digest rows for same member, last one correct | Accepted | Reject contradictory manifest |
| Non-regular ZIP member metadata, matching plain-file bytes | Accepted | Reject non-regular member |

These are **format-level gaps in the generic checker**. No such anomaly is present in the authentic W72 source archive. The manifest parser overwrites existing entries via dictionary assignment, so it checks equality of key *sets*, not a bijection of manifest records. ZIP/disk byte equality alone doesn't validate member types. The CRLF negative fixture also leaves its old manifest digest in place, so that test rejects before establishing CRLF validation independently (the implementation has a separate CRLF check).

Recommendation: use a strict manifest parser requiring exactly one canonical digest row per non-manifest member, lowercase 64-hex digests, and canonical unique relative POSIX paths; require regular files and no symlink traversal in the package directory or ZIP metadata; test each property with coherent, benign fixtures so one earlier failure cannot mask the intended reason. If a release needs provenance, pin the ZIP digest externally and keep the mathematical replay separate. Internal consistency checks alone cannot establish that a report is scientifically true.
