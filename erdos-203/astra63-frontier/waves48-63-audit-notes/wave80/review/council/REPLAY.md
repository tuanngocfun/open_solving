# Replay and portability notes

The audit used Python 3.12.16, SymPy 1.14.0, GCC 14.2.0, GMP 6.3.0 and a clean checkout at `44bd926ac607c66503de672eedaa36e86324b3a2`. These are observed versions, not a proven minimum or a portable lockfile. No network is needed once the source package, checkout and dependencies are present.

## Pinned checkout and archive replay

Keep the audit publication checkout separate from the pinned input checkout: the preflight demands the exact base HEAD and a clean tracked/untracked worktree. The source package must be the original ZIP (15 entries, 14 manifest items), or a freshly constructed ZIP of exactly those source files, noting its container digest will differ. The original ZIP SHA-256 is `909df71480132a74aba2b03a0f349a7a5815d5dbd2829dcb2ea8c8689a333810`. A rebuilt ZIP may verify contents but does not reproduce original bytes. Keep original source files unchanged.

```sh
export ERDOS_REPO_DIR=/path/to/clean/pinned/checkout
# Set these to the source and review directories of the published Wave80 bundle.
S=/path/to/wave80/source
R=/path/to/wave80/review
ZIP=/path/to/original-wave80.zip
(cd "$S" && sha256sum -c SHA256SUMS.txt)
python3 -B -O "$S/external_preflight_w80.py" --zip "$ZIP" --repo "$ERDOS_REPO_DIR" --run-neg-tests --dispatch-gate
```

Both flags are important; dispatch alone returns failure because the outer contract requires archive negatives. The full gate validates the actual base and 375 pins. A standalone inner-gate run is not an equivalent integrity check.

## Independent checks

All paths below are relative to the published review structure. Run independent review scripts without `-O` if they contain assertions (notably council/m6_peer.py); the supplied W80 source gate itself is specifically tested under `-B -O`.

```sh
python3 -B "$R/h3/independent_symbolic.py"
python3 -B "$R/h3/peer_reciprocal.py"
python3 -B "$R/ap/independent.py"
python3 -B "$R/q17/check_independent.py" "$ERDOS_REPO_DIR" "$S"
python3 -B "$R/q17/explore_cuts.py" "$ERDOS_REPO_DIR" "$S"
python3 -B "$R/m6/independent_m6.py"
python3 -B "$R/finite/independent_prime_check.py"
python3 -B "$R/finite/council_m6.py"
python3 -B "$R/council/m6_peer.py"
python3 -B "$R/council/check_m3_certs.py"
python3 -B "$R/gate/report_consistency.py" "$S" "$R/gate/full_dispatch_both_flags.json"
```

`h3/independent_cubic.py` currently has a hardcoded base path `/tmp/repo_w80` and requires either that checkout location or substituting the desired pinned path in a scratch copy. Q17 defaults are also hardcoded, but the two explicit arguments override them. The M3 corrected checker honors ERDOS_REPO_DIR; its factor_audit.py uses its sibling checker and writes factor_products.json in place, and certify_factor_products.py generates factor_certificates.json in place. Use a copied M3 directory for regeneration; do not alter the published evidence or its manifest.

The fresh GMP equality verifier accepts whitespace-delimited L/product pairs; generate from the public pinned W79 certificate rather than private inputs:
```sh
g++ -O2 -std=c++17 "$R/finite/compare_gmp_products.cpp" -lgmpxx -lgmp -o /tmp/w80_compare_gmp
python3 -B - "$ERDOS_REPO_DIR" <<'PY' | /tmp/w80_compare_gmp
import json,sys,pathlib
p=pathlib.Path(sys.argv[1])/'erdos-203/astra63-frontier/waves48-63-audit-notes/wave79/review/finite/exact_support_certificate.json'
for row in json.loads(p.read_text())['rows']:
    print(row['L'],row['product'])
PY
```

This is a recipe for fresh full numerical equality, not a claim about historical archival provenance. Check exit status and exact row count, not just emitted lines. The M6 local submanifest currently verifies 4/4 entries in both the original review and staged publication. Runtime path and timing fields may vary legitimately between live JSONs; exact source bytes and emitted mathematical invariants should be compared separately. An overarching final review manifest should be regenerated after all review files are frozen. No implication of global theorem closure follows from replay success.
