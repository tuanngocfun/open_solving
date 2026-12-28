# W72 unified gate semantics — independent local review

**HOLD for mathematical-release claims; PASS for the named checks actually performed.** The genuine release invocation completed 7/7 stages at pinned HEAD, but its terminal text must not be interpreted as seven independent mathematical replays.

| Stage | Actual operation |
|---|---|
| 1–2 | AST syntax pattern and selected source-token scans |
| 3 | Summary JSON arithmetic consistency for K=1 and Farkas floor; compares reported all-hit ceiling against 1, not an independent census |
| 4 | SHA-256 and CRLF checks on 7 prior files; no primality/geometric runner execution |
| 5 | SHA-256 and CRLF checks on 5 prior files, TSV row count 250, cutoff string presence; no GMP run |
| 6 | 5 file pins including historical ref and equality of 1,683 non-timing fields; no fresh GCD or producer computation |
| 7 | Byte equality archive, manifest map, and seven negative archive-control tests |

Stage 3 accepts contradictory all-hit/odd metadata because those values are not independently reconstructed or consistently range-checked. A disposable local data fixture (not the genuine release) set q=5 all-hit ceiling to 0, floor to 1, odd floor to -1; the non-release run still returned 0 and printed all 7/7 verified even while steps 4–7 were explicitly skipped. See `gate_semantics_cases.log`. The release CLI correctly rejects omission of mandatory repo and ZIP arguments. Genuine original archive unchanged.

The manifest implementation converts rows to a dictionary without explicitly rejecting duplicate manifest paths (set equality is not row-wise bijectivity); the seven negative tests also do not directly cover this invariant. The archive gate is useful as an integrity checker but does not establish mathematical correctness of metadata. The delta ledger JSON is not semantically compared to actual proof results.

## Recommendations

1. Name separate modes explicitly: archive/pin consistency versus live mathematical replay. A partial run must never print full-stage success. Distinguish prior certified results from newly executed checks.
2. For genuine release replay, run a pinned exact census and aggregation (including all-hit and odd-order outward rounding); actually execute the QR/primality/geometric runner and locked full D1 GMP checker after checking all seven/five pins. Retain a separate S18 supplied-certificate equality check; only claim a producer rerun when it was actually executed.
3. Validate schema, arithmetic ranges, consistency of derived summary/ledger, and manifest uniqueness; preserve historical source unchanged and label corrected review separately.
4. Even a hardened gate is scoped to the artifact family and finite census. Keep #3/#4 OPEN for incomplete provenance/coverage and unenumerated incidence/global lifting respectively.
