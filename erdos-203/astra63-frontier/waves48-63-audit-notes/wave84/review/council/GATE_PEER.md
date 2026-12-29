# Wave 84 independent gate council review — scoped evidence, HOLD

## Actual execution status

- **First outer preflight using both negative controls and dispatch: FAIL (exit 1).** `first_preflight_failure.log` contains `PreflightError: unified_gate_failed:rc=1:`. Child stderr was empty and the wrapper discarded its temporary unified JSON, so the failing track was not retained. Contention/timeouts are plausible, **not established by this log**. Do not describe the first run as green.
- **Fresh static outer preflight: PASS, 1,711 ms** (`preflight_static.json`): SHA-256 766/766 pinned files, 14/14 payload hashes, 15 ZIP entries, 17/17 static/archive controls. It has no `unified_gate` field. Its `semantic_contracts_enforced` flag does not mean live mathematical dispatch occurred.
- **Standalone unified replay:** launched separately by coordinator, with timeout 600 seconds and workers 3. No final record existed when this note first ran. See `unified_replay.json` when present and rerun the reconciliation below. This fallback is not the original combined outer command.
- Independently executed specialist T07/T08/T09 pass 7/8/7 checks; T08 162/162 negative mocks rejected and 9 positive controls; T07 24/24 certificate schema controls. T02/T03/T06 standalone executions separately recorded. The expected full source test counts are 12+9+11+10+9+8+7+8+7=81. These are expected counts, not by themselves execution evidence.

## Independent lightweight reconciliation

`gate_peer_w84.py` checks the actual static output against the independent Git-object and worktree pin audit; recalculates exact full prime-power products and bit counts, support/disjointness of the matched pairs, exact mass/charge/residual/AP arithmetic for 23 original source exclusions and 2 additional independently certified full-GCD promotions. It separately joins the 13+10 source IDs to the independent provenance report, without merging the two new independent promotions into the source count. It also checks all 32 cutoff/direction results and exact offsets against T02 and the four pair-census counts and exact charges against T03 (233 prime/pair occurrences). The actual initial lightweight output is `gate_peer_w84.json`. The separately completed mathematical peers certify GCD equality, exact order/CRT surjectivity, lift geometry and the independent new statements; this reconciliation is not a replacement for those proofs.

The script inspects a standalone unified record if available; `--require-unified` requires its successful completion, exact 9 track IDs and 81 individually true checks, matching pinned head and non-release audit label. It checks the 23 source period IDs, GCD SHA/digest and all exact source bounds against the independent ledger, and the exact source cross-track counts. The 25-ID independent extension remains separate from the W84 source's 23-ID union.

```sh
python3 -B -O gate_peer_w84.py REVIEW_DIR
python3 -B -O gate_peer_w84.py REVIEW_DIR --require-unified
```

## Report-level scope and improvement

The new audit label correctly avoids release language and the current residual product accounting fail-closed policy is supported by the mathematical peer. However, static/semantic validators enforce a **report schema**, not all underlying arithmetic:

1. T01 binds new ten IDs to a tuple and checks strict fractions/status/counts. It does not bind the thirteen prior IDs to their canonical set, verify actual factors, independent GCD digests, matching support/weights, or recompute exact bounds. The matching promotion list is checked for its length, not exact IDs/margins. The separate independent verification covers the current concrete records.
2. T02 checks K500/K1000 totals and K1000 direction sums, not all individual offsets; T03 checks pair counts, not all exact slope histograms or charges. T04 and T05 report guards check counts rather than proof identities. Independent peers check the actual data.
3. Outer gate check sums count arbitrary nonempty dictionaries of true fields rather than enforcing the exact set of intended check names. Cross-track consistency checks numerical counts 557/23/534, not the underlying ID sets. T09's “766” is a parameter rather than an independent SHA verification; actual pins are checked by outer static preflight and the independent byte audit.
4. The first wrapper failure's useful child result is lost; retain child failure JSON and log the failing track. Expose timeout and worker arguments in external dispatch, with no silent disabling of timeout or mathematical checks.
5. PASS in this report is scoped to tested evidence. Do not confuse it with solving the general problem, proving all historical census/provenance claims, or verifying general CRT/prime assignment. Keep issues #3/#4 OPEN and PR #2 DRAFT/HOLD.

No external writes or additional costly gate dispatch performed by this council reviewer.

### Coordinator follow-up after the peer handoff
Standalone retry completed exit 0: 9/9 tracks, 81/81 checks, no errors, elapsed 285108 ms. T01 alone 284964 ms, longer than original 240s default. Re-executed peer reconciler with --require-unified: PASS, including all 23 live source rows and separate 25 independently proved exclusions. Initial outer dispatch remains recorded FAIL; static and standalone retry are separate evidence. This is not a release approval.
