# Wave 85 independent provenance and Issue #3 council

**Verdict: PASS for pinned public identities and archive membership; HOLD for historical completeness. Keep Issue #3 open.**

Independent `provenance_peer.py` ran under Python `-B -O` and checked the exact pinned checkout `3c8d5de9b4fe4302ebfb6fded8e3049ca567d705`. No private queue inspected or reconstructed.

- Wave84 source 14/14 and review 89/89 manifest entries verified against both checkout bytes and pinned Git blobs; every inventory path appears exactly once after normalization and no unlisted files. The manifest files themselves are additional, giving 105 tracked files.
- Six public W64 replay-input lists matched their pinned manifest SHA-256, sorted/unique and mutually disjoint: S17=183 GE100 +191 IN95; S18=182 +187; S19=192 +191; total distinct 1,126, including 557 GE100. All 10 W85 newly independently verified GE100 IDs and all 102 independently computed block-screen IDs lie in that 557 set, with zero overlap between the ten new and 102 screens. The ten and 102 are NOT 112 new exclusions: the screens are p<=22M only.
- The **public proxy** for the W63 reported 748 residuals is the disjoint union of all 557 public GE100 IDs plus the 191 S17 IN95 IDs. The exact S17 W64 closure TSV also matches those 191 IDs, so this is consistent with W64's reported 999,443 after closing the 191 S17 targets. This establishes a crosswalk to the *pinned public lists*, not to an independently authenticated full historical per-ID million-period partition. The exact historical original corpus and complete semantic replay are not established. Preserve historical 999,252/1,000,000 and 748 figures as reported historical counts, without decrementing them based on new W85 certificates. The numerical public GE100 result 35/557 (plus any separately verified promotions) is a distinct ledger.
- S19 public W62 106 IDs hash and set membership verified; W64 public 191 minus W62 public 106 gives exactly 85 distinct IDs, exactly the 85 W79 replacement certificate rows. This confirms numerical replacement identity, NOT recovered original historical records. T06 live results retain 85 missing originals and 678 historical S18 delta gap.
- T06 calls a temporary copy of W83 T07 with the expected HEAD changed; fresh T06 live report passed and labels S19 GCD equality evidence as pinned W80 bit-length log + modular divisibility, not a new full GMP replay. Its simple manifest verifier counts verified entries, so duplicated entries and omitted unrelated files are not expressly rejected by that function; independent peer verifies exact normalized inventory and pinned blobs. The current preflight's pins also protect the actual inputs. Filename scan of tracked files is not a proof of absence of arbitrary private content.

## Closure conditions

1. Complete historical 65,145 residual-pool records by ID (historical 45,000 audited cumulative subset contained 20,145 outstanding at that checkpoint; later W64 progress is distinct), and all 10,163 Stage B claims using actual exact GCD equality, exact stripping, and strict rational bound.
2. Recover and pin original chunk/raw producer/shard inputs, notably s17_cnt_e.txt/s18_cnt_e.txt and original shard outputs; distinguish original records from explicit numerical replacements. Resolve the remaining S18 historical delta (678) and original S19 record gap (85).
3. Supply a complete duplicate-resistant per-period census covering the original million-period interval, and an independently checkable exact one-command replay of every retained exclusion—not just cardinality agreement with pinned public lists.

## Reproduction

```sh
python3 -B -O provenance_peer.py --repo CHECKOUT_AT_3c8d5de --review W85_REVIEW --out provenance_peer.json
```

Artifacts: `provenance_peer.py`, `provenance_peer.json`. No new heavy full-GCD calculation by this reviewer; sibling independent T01 proof is consumed only for its public ID associations.
