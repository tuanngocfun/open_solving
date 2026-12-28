# Gate review: improved, but release semantics still HOLD

Original archive: SHA-256 `b0e1ffed9ed1f9698161e505a5be8b1688f0f9f31a9e1c125125201fe4bdf84a`, 85,549 bytes, 16 entries, 15/15 payload hashes verified. Base `4a97a66621d605f61afe2227a24a47e0d104b03d`.

## Confirmed live

- `python3 -B -O w78_t09_gate_selftest.py`: 31/31 negative and 9/9 positive controls.
- `python3 -B -O external_preflight_w78.py --zip <original> --repo <pinned checkout> --run-neg-tests`: 222 pins, 16 archive entries, 17/17 negatives. No full unified dispatch in this command.
- Production adapter calls the same validator as T09; original W77 missing-key and false-boolean acceptance repaired.

## Remaining semantic verification gaps

Local contract mock in `test_production_contract.py` exercises the actual production adapter without modifying source or running a mathematical workload. It rejects explicit false and missing required keys. It accepts an unrelated-only check dictionary, omits required measured counts, and accepts an explicit T07 zero completed count despite --count 25. The release contract accepts nonadjacent flag/value tokens and duplicates in executed track list. The latter two are contract API defects rather than proof that the current fixed literal command dispatch runs fewer tracks.

The self-test's default required flags refer to W77-era T06 and T08 commands, whereas production overrides this to T07 --count 25. Unify the actual command specification and self-test contract; check the named required checks and track-level quantitative postconditions, e.g. T07 count = 25, 85 gap keys and exactly 25 unique period records; check exact flags as pairs, and no duplicate IDs. Do not promote a run with a skipped/failed dependency.

The archive preflight's dispatch wrapper only parses a single JSON-object-looking line after exit 0; it does not independently validate the outer summary's expected gate label, status, completed IDs or no skipped/errors. Also, the archive manifest gives integrity of its own payload, not authenticity unless the expected outer hash is pinned externally. The original supplied ZIP hash is recorded here separately.

This is a scoped research validation gate, not a substitute for mathematical proof or GitHub merge review.
