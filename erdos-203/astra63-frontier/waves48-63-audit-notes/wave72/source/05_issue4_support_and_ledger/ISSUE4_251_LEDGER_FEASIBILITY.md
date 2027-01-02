# Issue #4 Support Decomposition & 251-Incidence Ledger Feasibility (Wave 72)

- Repo HEAD: `346920af68101f709d3c3ba33f2cb9` (PR #2, `125` commits, **HOLD**; Issues #3 & #4 **OPEN**; Erdős #203 **OPEN**).
- Exact pinned inputs verified (CRLF=0):
  - `wave65/review/derived-h3/h3_full_pinned.tsv` (`48` data rows + header, `4,493` B, SHA-256 `62cac62ccee61cf23342d1f0a6ad64cf7ffa816eddcb8f292d2dee8e19285b50`).
  - `wave65/review/derived-primality/max_primes.json` (`15,189` B, SHA-256 `28d5a54e1b21d05242cdca5a40e5ff754d52c7ca8ff15447ea90caec591ac0fd`).
  - `wave67/review/derived-ecpp/historical_cache_w66.json` (`42,771` B, SHA-256 `b336a3e54c91337dcce98030817fc76f7dd3decb2ac91f72fae2bf1c98d938bd`).
- Exact reconciliation:
  - `523` candidate row-prime incidences vs `269` distinct root-bearing row-prime incidences (`511` tested root entries, `155` unique prime moduli).
  - Difference: `254` non-root-bearing incidences across all `48` rows (range `3-10` per row).
  - `3` known absent maxima verified MR64 prime and disjoint from the `155`: `(43, 147939959)`, `(44, 1751621012430827)`, `(46, 584349321811)` -> `158` distinct prime moduli total.
  - Remaining `251` omitted incidences are unenumerated in the public repo because historical provenance retained only admissible returned roots (slopes `0, 1, -1` discarded).
- Remaining global lemmas required to close Issue #4:
  1. Explicit factor-product/valuation equality per row (complete factorization ledger).
  2. Per-factor primality certification (beyond the `158` already confirmed).
  3. Bijective join to root enumeration including explicit zero-root classifications.
  4. Proof that the listed factors exhaust the relevant support.
  5. Global cofactor-fiber compatibility (separate from finite census).
