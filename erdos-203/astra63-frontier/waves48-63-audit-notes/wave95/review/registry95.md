# W95 independent public registry and cohort council

**Public finite membership PASS; production provenance gate HOLD.** This independent reconstruction derives all public role sets from checked-in W67 selected S17/S18/S19 shards and W89/W90/W91/W92 receipts, not from W94's expected registry. For W91 it reads the 22 successful *direction rows*, checking agreement with the cohort plan; W90 actual arithmetic receipt agrees with its peer ID list. No prior proof is re-certified by membership reconciliation alone.

- Exact disjoint public universe: 183+182+192=557. Certified union 85+45+22+8=160; 397 open = 53 previous unverified claims + 344 others. Inherited 152 and 8 Batch1A are disjoint. Batch 1A/1B/1C/tail counts 8/12/4/37, exact partition of canary plus 53 unverified, not permission to execute 1B.
- Canonical W92 fold/batch TSV bytes identical; eight unique canonical hexadecimal GCD rows match all eight direction rows.
- Fresh second implementation of the 22M census: a **linear least-prime-factor sieve, simultaneous joint-order reduction, and preindexed period divisors** (rather than W90 C++ Eratosthenes sieve, separate orders and per-prime period scan). Produced exactly 49,240 rows (49,240 distinct L,p), exact complete public period support, sorted-LF digest fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d, identical to the W95 pin. All rows satisfy the recorded modular powers and period divisor constraints.
- AST-extracted W95 registry has exactly 15 typed roles; **14 available public objects match actual reconstructed counts, digests and formats**, and the fifteenth is historical 748 with null digest, **unavailable**. Independent comparison against W94 registry succeeds. This explicitly distinguishes 15 matching metadata records from 14 available public objects; missing historical artifacts were not authenticated.
- Corrected W90 and W91 typed SHA anchors correspond to actual additions, rather than W94's old wrongly labeled certified160/open344 hashes.

W95's runtime provenance verifier does not consume the actual artifact bytes. Its metadata comparisons and selftest should not be regarded as a production cohort acceptance gate. Require trusted source-derived expected sets, actual parsed records and hashes, exact unique ID joins, full cohort partitions and explicit historical unavailable status. Batch 1B remains gated; no change in 160/557 or 748, no historical subtraction. The original historical shards and complete historical intersection remain unavailable.

## Reproduce
```sh
python -BO registry95.py PATH_TO_WAVES PATH_TO_W95_SOURCE > registry95.json
```
The companion C++ source compiles in a scratch directory. The JSON was produced by the command above, exit 0. This is a second independent enumeration of the modern public census and current bookkeeping; no new exclusion or global theorem.
