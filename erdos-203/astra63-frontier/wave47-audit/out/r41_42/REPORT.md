# Wave 41–42 independent re-audit

**Verdict:** source archives intact and many exact arithmetic/census checks independently PASS. Full finite all-prime interval closure remains **HOLD for independent release**, not a disproved theorem; large-period arithmetic is conditional on the underlying complete GCD and joint-core proof. Erdős #203 remains OPEN.

## Replayed evidence

- SHA-256: all 21 Wave41 and 58 Wave42 listed entries verified.
- Published `run_all_verifiers.py` for both, with `python3 -B -O` under 60 seconds: exits zero; logs included.
- Independent exact p<=4M order census (`census.cpp`), no floating point: use integer lower/upper density bounds scaled by 2^48 for all terms. For the 1,000,000 periods in (1M,2M], zero ambiguous classifications and exact target list matches bundled 1163 L. Prime census = 283144 primes >=5, 189590 with joint order <=2M.
  | Slice | S>=1 | .95<=S<1 | S<.95 |
  |---|---:|---:|---:|
  | (1M,1333333] |189|200|332944|
  | (1333333,1666666] |188|199|332946|
  | (1666666,2M] |184|203|332947|
- Direct GMP `gcd(2^L-1,3^L-1)` independent spot checks at L={1001520,1001880,1275120,1441440,1965600,1999200}: 6/6 exact match with shipped G values, including W42 tightest.
- `verify_rows.py` independently checks all 1786 W41/42 JSONL row totals, residual weight arithmetic and exactly regenerated known joint-order prime pools up to 1000. All PASS.
- For all 1163 W42 rows, recomputed every divisor G_e **from supplied G_L** by modular powers, stripped all lower-order supports and known prime powers, checked every primitive residue, completeness of residual order list with positive AP capacity and exact AP capacity count. PASS; this does not prove every supplied G_L is the full gcd, nor the underlying Hunter/core conditional-density weight reductions.
- W41/W42 algebra examples run successfully with published script; W41 q479 pairs report both augmented ranks 5 and final ranks (4,2). W42's q331 and q945431 scripts invoked, not independent proof of universal scope.

## Gaps (important)

1. W42 master validates 1163 JSONL records and a literal partition sum, not the identities of periods in that list nor all 998837 low-S periods. W41 master checks literal sum and substring summaries; it does not replay every Stage-A/A2/B. Neither is a full proof certificate.
2. Demonstrated mutation in disposable copy: replace first real period L=1001520 with non-target L=1000001, upper=0, deficit=1, empty known_rows/known_edges/residual. W42 published master still exits zero under -B -O. Manifest would reject accidental modifications, but hashes cannot certify semantics of data that were already accepted. Log included.
3. W42 `w42_scan_and_phi_ap.cpp` capacity function `cap_ap_ub` uses ordinary double log/lgamma and heuristic +1e-7 cushion, no directed interval implementation or formal error bound. Exact spot checks near selected Stage-A total thresholds cannot on their own certify every individual omitted capacity. Stage-B `certify_chunk_2m.cpp` also sums ordinary doubles; its reported exit status and aggregate count are not exact independent proof of every record unless a proven error envelope or exact check is supplied.
4. Missing input datasets for auxiliary full-stage replay: `count_e_2m_4m.txt`, `candidates_1m_2m_ge0949.txt` are regenerable by enum; `rem_ap_1m_1333k.txt`, `rem_hyb_1m_1333k.txt`, `rem_hyb2_1m_1333k.txt`, `w42_rem_ap.txt`, `w42_rem_ap2.txt`, multiple further survivor lists and borderlines called by council script absent. Council paths point to external /working_dir locations. Archive contains summary files instead. Full source replay can regenerate many inputs but was not executed here.
5. Large-period master checks G divides both powers and selected LTE valuations (W41 p<=5000); W42 master checks supplied G bit lengths/divisibility only, together with hard-coded fractions. This does not prove exact G or joint-core bounds. Separately check full factorization/coprime split and run exact engine.
6. W41 `src/w41_c3_closure479.py`, W42 `w42_s8_close_331.py` and `w42_s9_close_945431.py` can print diagnostic ranks but lack explicit failure exits for every failed claimed rank; master only uses subprocess exit status. Add rank assertions expressed as explicit check/raise, not bare assert. Universal algebra claims still require mathematical proof of completeness of root/exception census and rank-to-cover implication.
7. Scope: even if fully repaired, closure of specified finite periods or balanced affine line-cover families does not solve Erdős #203.

## Reproduction

From this report directory:

```sh
g++ -std=c++17 -O3 census.cpp -o /tmp/w42-census
/tmp/w42-census > census_ge95.txt 2> census.log
diff -u census_ge95.txt ../../src/w42/direction1_1M_to_2M/targets_1m_2m_ge95.txt
g++ -std=c++17 -O3 gcd_spot.cpp -lgmpxx -lgmp -o /tmp/w42-gcd
/tmp/w42-gcd ../../src/w42/direction1_1M_to_2M/gcds_1m_2m_ge95.txt
python3 -B -O verify_rows.py
```

Priority: rigorous directed AP capacities and portable complete per-stage L ledgers before expanding interval claims; complete factor witnesses plus exact joint-core engine checks for giant periods; enforce algebra rank certificates, then explore larger balanced grid cases. All source and logs kept separate; input archives unchanged.
