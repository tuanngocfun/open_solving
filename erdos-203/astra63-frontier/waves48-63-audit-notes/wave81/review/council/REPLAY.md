# Wave 81 replay and portability

Input checkout **d8b90c1ecadac036fc0fdc9e2e0626ac85fd5b8e**, not the newer publication HEAD. Observed environment: Python 3.12.16, SymPy 1.14.0, GCC 14.2.0, GMP 6.3.0. These versions are evidence, not a minimum-runtime or dependency-lock claim. A clean separate checkout is required: the outer preflight rejects dirty or wrongly pinned inputs.

```sh
export ERDOS_REPO_DIR=/path/to/clean/pinned/open_solving
export W81_SOURCE=/path/to/wave81/source
R=/path/to/wave81/review
ZIP=/path/to/original-wave81.zip
(cd "$W81_SOURCE" && sha256sum -c SHA256SUMS.txt)
python3 -B -O "$W81_SOURCE/external_preflight_w81.py" --zip "$ZIP" --repo "$ERDOS_REPO_DIR" --run-neg-tests --dispatch-gate
```

Original ZIP SHA-256: `c508b88b4aebe40305f99bdc07fcc03c956b1c3eadebcc77e4408e7fe78d2f65`; 15 entries (14 payload hashes). A ZIP rebuilt from the archived source files has the same checked payload bytes but may have a different container digest. Always supply both flags: dispatch alone omits required archive negative controls. Do not use the old default `/tmp/repo_w80` in W81 scripts; explicit checkout environment/arguments avoid that stale fallback. All nine live tracks and outer validation passed; local path strings in selected review JSON are normalized for publication (not claimed byte-identical to raw stdout). Standalone track execution is not an equivalent replacement for the 450-pin preflight.

## Independent review replay

Use `python3 -B` (without optimization where a peer script uses assertions). Run from a scratch copy if generating artifacts; preserve original review files and use new output paths. Examples:

```sh
S="$W81_SOURCE"
T01="$S/w81_t01_w4_56strata_exact_resultant_closure.py"
T02="$S/w81_t02_w4_7strata_and_w5w6_attack.py"
T05="$S/w81_t05_ap_2040_and_q17_audit.py"
python3 -B "$R/w4/check_specialization.py" "$T01"
python3 -B "$R/w4/export_t01_ledger.py" > /tmp/w81-fresh-ledger.json
python3 -B "$R/council/w4_peer.py" "$R/w4/t01_ledger.json"
python3 -B "$R/w56/independent.py"
python3 -B "$R/w56/char0_extend.py" "$T02"
python3 -B "$R/w56/exception_attack.py" "$R/w4/t01_ledger.json"
python3 -B "$R/council/w56_finite_peer.py" "$R/w4/t01_ledger.json"
python3 -B "$R/m3m2/independent_t03.py"
python3 -B "$R/m3m2/independent_t04.py"
python3 -B "$R/m3m2/direct_rank.py"
python3 -B "$R/m3m2/w17_extension.py" "$T02"
python3 -B "$R/m3m2/verify_char0_cover.py"
python3 -B "$R/council/cover_integer.py"
python3 -B "$R/council/cover_peer.py" "$R/m3m2/w17_extension.json"
python3 -B "$R/ap/q17_independent.py" "$ERDOS_REPO_DIR"
python3 -B "$R/ap/two_residue_extension.py" "$T05" 13 17 19
python3 -B "$R/ap/bridge_construct.py"
python3 -B "$R/council/ap_peer.py"
python3 -B "$R/m6/independent_ceiling.py"
python3 -B "$R/finite/m6_peer.py"
python3 -B "$R/council/m6_width128_peer.py"
python3 -B "$R/finite/independent_s19.py"
python3 -B "$R/gate/report_consistency.py" "$S" "$R/gate/full_dispatch.json"
```

GE100 public-list replay needs the previously published standalone census:
```sh
B="$ERDOS_REPO_DIR/erdos-203/astra63-frontier/waves48-63-audit-notes"
g++ -std=c++17 -O3 "$B/wave79/review/finite/census_known_orders.cpp" -o /tmp/ge100_census
python3 -B "$R/council/ge100_triage.py" "$ERDOS_REPO_DIR" /tmp/ge100_census
```
For the 3-period sample GMP replay see finite/REVIEW.md. Relative helper imports and JSON siblings require preserving directory layout. Submanifests m6/SHA256SUMS.txt and finite/SHA256SUMS.txt checked in their own directories. Prior 85/85 full GMP equality is pinned evidence; W81 fresh 3/3 is a sample, not a fresh full 85-period equality run. Scope remains HOLD, not global proof.
