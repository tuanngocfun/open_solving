# T07 public provenance audit — scoped PASS, Issue #3 HOLD

Pinned checkout: `914d2112fdab9a8c60398037a4931aeabf639b46`. I read only published target lists, published finite certificates, and public GE100 aggregate reports. No private queue was read, reconstructed, or published.

## Actually executed checks

- Submitted T07 executed under `python -B -O`, exit 0, 43,235 ms, PASS, with no skips or errors, including regenerated C++ prime-order sieve at p <= 22M. See `t07_live.json`.
- Independent implementation `reconcile_public.py` executed exit 0, using a different exact joint-order method (SymPy (n_order) separately for 2 and 3, then LCM), exact rational charge, and modular power valuation checks. It checked 85/85 complete period records against the W79 published exact products and W80's pinned 85/85 fresh full GMP numeric equality log. It independently checks all 15 list intersections and reconciles both W81 triage and W81 peer GE100 reports. See `reconcile_public.json`.

Reproduction (from a pinned checkout and this review directory):

```sh
python3 -B -O reconcile_public.py "$REPO"
python3 -B -O ../../source/w82_t07_s19_ge100_provenance.py --repo "$REPO" --out /tmp/t07.json
```

The historical W80 check, not today's fast replay, established complete numeric GCD equality for all 85 S19 records. This distinction matters: the current checker reconciles actual reconstructed integer products with a pinned certificate and numeric-GCD equality evidence, rather than computing all 85 full huge-integer GCDs again. Since its modular tests establish that each exact prime-power product divides the full GCD, and the full GCD has no factor 2 or 3, matching independently computed GCD bit length also certifies exact equality: a proper positive quotient would be at least 5 and strictly increase bit length.

## Results

| Shard | in95_100 IDs | GE100 IDs | GE100 known occurrences | Min known mass |
|---|---:|---:|---:|---:|
| S17 | 191 | 183 | 16,047 | 47893/47892 |
| S18 | 187 | 182 | 16,039 | 5258677/5257800 |
| S19 | 191 | 192 | 17,154 | 2733779/2733120 |
| Total | 569 | 557 | 49,240 | — |

All 1,126 public IDs distinct across six lists. The 85 S19 numerical closure records are the public set difference 191-106 (not all S19 targets). All 85 have strict charge < 1. Their 6,081 total prime occurrences comprise 6,045 known and 36 residual, 2,633 distinct primes, a sum of valuations 6,328, maximum valuation 6. Worst charge 194447/194796 at L=10,713,780, margin 349/194796. Current fresh GE100 census digest is `fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d`, matching both W81 implementations.

### Scope wording needing correction

- T07 labels 10,157 as `distinct_joint_orders`; code actually measures `len(verified_pe)`, the distinct (prime, joint-order) pairs, equivalently number of distinct primes, **not number of distinct order values**.
- If the checkout lacks a local/remote-tracking default ref, T07 checks pinned docs only. This is not a live remote default-head verification. Likewise, checking tracked filenames with a queue regex cannot prove that no private content has ever been accessed or encoded elsewhere. The report's no-private-access statement should describe the actual procedure, not assert omniscience.
- Every one of the 557 GE100 known-only additive masses is >=1, so more missing-prime factorization cannot make the unchanged additive sufficient bound <1. This does not imply coverability. Wave82 T03 overlap screening is a different sufficient bound and must include the complete omitted tail.

## Closure decision

Numerical 85/85 S19 closure does not recover 85 missing historical originals; 678 historical S18 delta rows remain unresolved. The original Issue #3 calls for complete duplicate-resistant census, true residual equality (not divisibility alone), exact portable replay and scoped provenance. The current T07 does not discharge them in full. Keep Issue #3 OPEN and PR #2 HOLD until those obligations are proven, or explicitly split/narrow the historical-provenance issue with maintainer approval. No new global Erdős theorem follows.
