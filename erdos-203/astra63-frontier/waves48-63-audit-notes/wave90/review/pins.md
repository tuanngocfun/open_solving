# Independent archive and pin audit (W90)

**Scoped PASS — integrity and identity only.** This is not a verdict on any mathematical certificate, producer result, issue closure, or merge.

- Input `erdos203_wave90_super_swarm_complete.zip`: 215,444 bytes, SHA-256 `fa1ff98b973aa1901a04376663661fe9bf6dbbd3aa06a46ad65bff1ce97b4f7b`.
- ZIP CRC: PASS (`testzip() is None`). 19 unique entries; exact required-entry inventory; 881,680 bytes uncompressed. Every extracted entry matched its archive bytes. All Python entries parsed, with no literal float, bare assert, or true-division AST nodes under the supplied preflight convention; LF-only checks passed. No malicious/archive mutation tests performed in this specialist pass.
- Pinned HEAD: `366e539b86d83561a62ef86555ddc678398558d2`. Independently parsed the preflight manifest using Python AST and the cache using duplicate-key-rejecting JSON; maps are exactly equal, with no duplicate literal pin keys.
- All 1,090 pins verified against *both* the Git object contents at that exact commit (streamed via `git cat-file --batch`) and the checked-out bytes; zero mismatches. 970 previous W86 baseline pins preserved without missing or changed entries. All 64 Git-tracked W86 paths and all 56 Git-tracked W89 paths present in the new map (no extras or missing within those waves). Exact union 970 + 64 + 56 = 1,090.
- Historical manifests independently checked: W86 review 48/48 and original source 15/15 hash matches; W89 review 54/54 matches. W89 private original source manifest 15/15 paths absent from the public branch, consistent with deliberate non-publication of that original archive. Therefore no claim of live verification of W89 original source.
- Original supplied preflight executed directly (without negative tests or dispatch): `python3 -B -O external_preflight_w90.py --zip <archive> --repo <pinned-checkout>` returned 0 with `ARCHIVE OK: 19/19 entries, AST 0/0/0, LF-only` and `PINS OK: 1090/1090 verified`.

## Limits

The submitted W90 archive has no standalone SHA256SUMS manifest for its own 19 members. Its overall SHA-256 and member-byte identity are independently measured here, not independently signed by a third party. The submitted preflight itself hashes checkout files, not Git object bytes, and the pin map/cache form a mutually consistent but self-reported package; the independent object checks establish the specified historical bytes. AST checks are narrow hygiene checks, not a proof of semantics. Archive integrity cannot authenticate numerical claims, newly generated certificates, missing historical artifacts or the completeness of the mathematical argument. Separate mathematical replay, proof review and governance checks remain required. No source or review branch change was made by this specialist.
