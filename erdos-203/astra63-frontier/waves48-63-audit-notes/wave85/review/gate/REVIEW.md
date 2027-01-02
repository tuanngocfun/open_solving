# Independent W85 gate review

**Verdict:** pin verification PASS; the submitted gate is a useful *audit* contract, not a self-contained release certificate. Preserve HOLD.

## Verified independently

- Parsed the embedded 871-file hash map from the AST rather than calling the submitted preflight. Compared it exactly against the separate cache map, then fetched every named blob from the pinned Git commit and hashed both object bytes and working-tree bytes. All 871 paths were tracked and matched both digests; map equality PASS (`pins.json`).
- Independent record checker `check_semantics.py` uses exact rationals, validates period identity/count, disjoint witness groups, integer residual reconstruction, and bound sums for T01/T02; also checks T03 fiber categories, masses, background dimensions and conditional bounds. Executed against the available T03 live JSON: all 15 fiber and three mixed-background rows PASS (`semantics_t03.json`). T01/T02 live outputs were not yet present at this review's completion; their row checks are provided for subsequent council replay. This checker is an arithmetic consistency layer, not an independent proof of subgroup surjectivity or primality.
- Parent static preflight log records archive 15/15, embedded pins 871/871, 17/17 archive controls rejected.

## Remaining limitations

1. `validate_t01` binds counts and Boolean claims, not the exact 35 row IDs, each certified residual-product equality, overlap disjointness, strict bound arithmetic, or each certificate's support. `validate_t02` only checks length 101 of flipped-row collection, not uniqueness or mathematical contents. `validate_t03` matches advertised pilot result and node count without independently checking its proof transcript. T09 compares aggregate totals, not the exact period-ID join or T02 screen overlap with the T01 batch. Thus T08 acceptance is expected for its summary contract only. Fresh producer replay and independent complete mathematical row checks remain necessary.
2. Per-track timeout increased to 600 s and failure entries now include stderr/stdout tails; outer dispatch still uses a 720 s total default rather than accounting for up to three 600-s batches and two dependent tracks. An outer timeout can therefore expire despite each individual run staying under its own deadline. Outer cleanup removes the complete temporary transcripts; prefer persistent standalone outputs, and retain child logs before deleting temporary files. This is a scheduling/resource limitation, not proof of a mathematical error.
3. T09 independently hashes the cache entries, but this is distinct from verifying their exact membership against the embedded preflight map. The current actual maps **do** agree; pin comparison is supplied explicitly by `check_pins.py`. The 15-file ZIP does not supply its own SHA256SUMS manifest; archive structural validation is not a cryptographic pin of new payload files. Record the received ZIP digest and individual source hashes separately.
4. T02 101 known-only flips must not be counted as additional proven exclusions; missing historical #3/#4 closure obligations cannot be resolved by a green audit gate.

## Reproduction

```sh
python3 -B -O check_pins.py --source SOURCE --repo PINNED_REPO --out pins.json
python3 -B -O check_semantics.py --live-dir LIVE --out semantics_t03.json --only T03
# After all live producer files exist:
python3 -B -O check_semantics.py --live-dir LIVE --out semantics_all.json
```
