# Independent provenance council W94 — HOLD

## Actual cross-check

I reran `provenance94.py` against the unchanged incoming W94 source, pinned review checkout and freshly generated census. The JSON output was **byte-identical** to the original provenance94 receipt: all three false acceptance probes returned stock CLI exit 0/PASS (misassigned real digests, ignored contradictory metadata, ancestor symlink). No monkeypatch or altered verifier was involved.

I also implemented a second contrast probe, `provcouncil94.py`, extracting the registry from the source AST and deriving the misassigned inputs independently from W92 join. It compares these against truthfully labeled W90 and W91 cohorts extracted from their underlying receipt/direction rows. The stock verifier accepted all five records of the mislabeled input (exit 0), but rejected the truthful W90/W91 control (exit 1, both claimed pin mismatch and on-disk pin mismatch). In both cases it reported verified_record_count=5. Thus the error is not just missing schema checks: the pinned identity itself is wrong. This is a concrete regression fixture and not a proof certificate.

Reproduce both commands after the public W92 native replay:

```sh
python -B provenance94.py WAVES_DIR W94_SOURCE_DIR REGENERATED_CENSUS
python -B provcouncil94.py WAVES_DIR W94_SOURCE_DIR REGENERATED_CENSUS
```

The accurate public typed IDs, canonical serialization and corresponding hashes are in census94.json; independently reproduced W90 45-ID SHA d82d4a02d4eb962a5dd76f766542d5ef021761a5aee468b42babc0a9f26be928, W91 22-ID SHA 12fd7e00de6c6c0f99d1f03174cd127ce2242f66ddcb4f135f30008761a6d58a. The 344 IDs mislabelled as W91 certified are OPEN, so treating an accepted identity as new certification would be especially damaging. The apparent legacy digest is the 49,240-incidence modern census, not a historical record.

## Ordered repair and evidence priorities

1. **P0 (small repair, immediate, highest risk reduction):** correct role-specific pins, distinguish period list from arithmetic receipt and modern census, and represent absent historical originals as explicitly absent (no fake digest, count or verified flag). Require canonical LF integer lines and typed columns, actual counts, exact sets, positive IDs, duplicate rejection, strict schema, parent symlink / real-path checks. Audit per-record successful status only after all validations. Keep corrected ID hashes separate from arithmetic proof checks. Add both stock-registry countermodels and positive correct-schema input; use code-controlled trusted pins, not self-authorized hashes. This repairs the modern bookkeeping gate but cannot close historical Issue #3.
2. **P0 (parallel, dependent on outside data):** recover authenticated raw W87/W88 records, complete 65,145 residual pool and 10,163 Stage B IDs/rows, missing 678 S18 and 85 S19 originals, raw CNT_E and required chunk inputs (or explicitly narrow the claimed proof scope with issue-owner agreement). A current 22M prime census cannot stand in for these old artifacts. Before arithmetic promotion, derive exact disjoint sets/intersections from original typed rows, validate cardinalities, and reproduce the ledger bounded to the actual audited claim. Never infer that modern pending IDs match legacy 748. If originals cannot be recovered, keep historical evidence missing and intersection unknown.
3. **P0 high-cost, downstream of 2:** run independent complete exact GCD and factor stripping/valuation/order/upper-bound replay for every archived certified row; duplicate-resistant set reconciliation and a one-command replay from pinned original artifacts. Strict bound <1 and correct coverage law are required on every claimed proof; count conservation is necessary but not sufficient. A new synthetic countermodel does not establish its counterpart in historical data.
4. **P1:** preserve verified modern 160/557 separately, with 397 unresolved (53 and 344). The modern gate may be tested on the already-certified eight without promoting another ID. Batch1B remains gated separately until the native certificate proof contract is independently enforced.

**Council decision:** verified modern counts unchanged, no historical 748 subtraction, no new certified period, Issue #3 OPEN. A scoped PASS in a modern typed ledger cannot substitute for closure of the original archive/evidence obligations. Technical code repair is highest immediate leverage, missing originals are the essential closure bottleneck; they can proceed in parallel. No merge or issue closure.
