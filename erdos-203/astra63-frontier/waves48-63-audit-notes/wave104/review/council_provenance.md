# Council provenance and governance vote

**RELEASE exact pinned archive integrity / HOLD general provenance, PR #2 and Issues #3/#4.**

An independent replay read W92/W101/W102 ledger files directly from immutable Git objects at `9e7f61aebfb04cf51a8e518e4de1b9ccf01c3bf8`, not working-tree files. It also read the W104 fixture and manifest from the ZIP. The replay confirms 29/29 hashes, exact 160+397=557 canonical disjoint union and W92 canonical join equality; 32 additional distinct Beyond-GE100 IDs remain disjoint. W104 Top-K's three period IDs (10004400, 10208880, 10462320) are already canonical: zero new IDs. Historical 748 remains UNKNOWN_UNSUBTRACTED; original Batch 1B remains NOT_EXECUTED.

Live `git ls-remote origin HEAD refs/pull/2/head` confirmed default HEAD b4437020f3761252f5f7538008176fa3496f2009 and PR #2 head 9e7f61aebfb04cf51a8e518e4de1b9ccf01c3bf8 before W104 packaging. It does not establish PR readiness, nor should a release decision infer it.

The independent root+specialist ancestry receipts agree (eight edges). Stock provenance's self-generated manifest and hard-coded lineage are useful consistency checks but do not independently authenticate complete evidence membership or recover missing historical data. Exact incoming ZIP is externally anchored and valid; no basis for promotion of a replacement arbitrary package. Preserve default branch and unresolved issues. See council_provenance.json.
