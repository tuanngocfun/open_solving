# Wave 67 ECPP and historical cache review

## ECPP: PASS for the exact target certificate

The unmodified Wave67 checker replayed the pinned 173-digit target from Wave66 at certificate SHA-256 `d91701512bcea764d73354a96bf83516817b93f6be6a50cfa0650c1736b7b65e`. All 23 links and 9 regression/mutation checks passed under `python3 -B -O`. Terminal prime 2270707041304381; minimum conservative Hasse gap 2268992688399492. The 17 other reported distinct maxima >= 2^64 were independently rechecked with the Wave65 Pocklington proof checker (97 recursive nodes), yielding 18/18 **maxima**, not all candidate bad primes. No PARI/GP rerun claimed.

A separate reduction oracle (`check_ecpp_crt.py`) checked addition and scalar multiplication over seven candidate curves for each of 35, 55, 77, skipping singular curves, comparing every accepted result to direct prime-field operations in both factors. 55,941 accepted affine operations and 11,059 accepted scalar operations matched exactly; 31,166 and 15,916 nonuniform operations respectively were conservatively rejected. This is corroboration, not the proof: unit denominators and consistent equal-x branches guarantee reduction commutes, a finite [s]P reduces to a nonidentity point in every prime residue field, prime q kills it and divides every residue curve order; the conservative Hasse bound rules out any prime divisor <= sqrt(N).

Minor text-canonicality issue: `INT_RE.match` permits a trailing newline before the end anchor `$`. Change to `INT_RE.fullmatch` if the exact canonical-string requirement is intended. This does not affect arithmetic or the verified certificate.

## H3 cache: original Wave67 guard incompatible; HOLD

The corresponding prior Wave66 consumer `w66_issue4_live_audit_and_solver.py` (line 253) expects `[idx, [a,b,c,d], q, m, status, dets]` in both tested/live. Wave67's standalone loader instead interprets fields 0,1,2 as row,q,m, rejects the tuple-valued second field, and validates neither the LIVE entries nor their relation to tested. Its five negative tests do pass, but its sole positive fixture uses the wrong schema; no consumer actually calls it. The claim of a complete fix is therefore not supported.

I regenerated all 511 historical statuses and details from the pinned Wave65 checker plus Wave66's pinned census TSV (48 shapes; 218 LIVE). The actual-format JSON is `historical_cache_w66.json`, SHA-256 `b336a3e54c91337dcce98030817fc76f7dd3decb2ac91f72fae2bf1c98d938bd`. The submitted loader rejects this input even with correct pin and LIVE count. A locally mocked wrong-format cache with the same cardinalities and 218 null LIVE entries is accepted when its own digest is supplied. This does not bypass an independently trusted fixed digest; it demonstrates that count and hash syntax alone do not establish semantics.

The independent `load_w66_cache_guarded.py` fits the actual old schema, has a default fixed pin for the regenerated historical input, requires row identity/shape, canonical field types, distinct keys, exact LIVE projection and subgroup counts. All 14 malformed/falsified-cache fixtures are rejected. The corrected guard is provided as a standalone bounded diagnostic, **not** wired into the historical invalid-moment solver; do not revive the solver's old status tags as verified geometric conclusions. Future consumers should import this guard or recompute a correctly scoped census from authoritative inputs. The raw census candidate-prime completeness gap is separate and remains open.

Replay (paths passed expressly to avoid relying on local workspace locations):

- `python3 -B -O <Wave67 source>/02_ecpp_strict_and_cache/verify_ecpp_strict_w67.py <Wave66 source>/01_issue4_live_and_primality/p173_ecpp_cert.json`
- `python3 -B -O check_ecpp_crt.py <Wave67 source>/02_ecpp_strict_and_cache/verify_ecpp_strict_w67.py`
- `python3 -B -O rebuild_historical_cache.py <Wave66 review>/derived-h3/h3_census_geometry.tsv <Wave65 review>/derived-h3/certify_beta11_h3_all_minors.py historical_cache_w66.json`
- `python3 -B -O load_w66_cache_guarded.py historical_cache_w66.json`
- `python3 -B -O test_cache_schema.py <Wave67 source>/01_h3_reciprocal_9_candidates/fail_closed_cache_loader_w67.py historical_cache_w66.json`

Issue #4 remains open: cache integration, complete primality support, and proof scope remain unresolved. The 18 maxima proof does not establish Erdős #203.
