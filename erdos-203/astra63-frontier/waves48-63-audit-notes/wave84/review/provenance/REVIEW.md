# W84 T06 public provenance — scoped audit

Pinned checkout: `9bc26314f58b79f950fc30ef8277b8be8708ad64`. The submitted T06 reruns the W83 T07 exact-support/order proof via temporary script after substituting the new pinned HEAD. It independently verifies the W83 manifests (14 source entries and 86 review entries). It scans names of tracked files for private queue markers; such a filename scan is not a proof of absence of arbitrary private content, nor an independently authenticated reconstruction of historical records. No private queue accessed.

The exact public-ID join gives 3 W82 pilot IDs, 10 distinct W83 IDs and 10 distinct W84 IDs. Every ID belongs to its stated public shard and none overlaps another excluded ID. Thus 23 of 557 are supported by respective finite-period proofs, and 534 are outside this pilot. Mathematical recomputation of the new full-GCD/overlap bounds is T01's responsibility; the ID join alone does not prove exclusions or authorize subtracting 23 from historical cumulative unresolved counts.

The independent provenance script regenerates the pinned public census at 22M, verifies each actual prime and its joint order by computing SymPy orders of 2 and 3 separately, recomputes the S19 prime-power support and valuations, reconciles exact product support with the pinned W80 full-GMP equality ledger, and verifies rational masses. It reads only public targets and the existing proof artifacts. It also checks W83 manifest paths for duplicate-free complete membership, exact hashes and expected counts; reports reject missing or mismatched entries. Reproduce:

```sh
python3 -B -O SOURCE/w84_t06_provenance_issue3_and_w83_manifests.py --repo CHECKOUT --out t06_live.json
python3 -B -O independent_provenance.py --repo CHECKOUT --ledger SOURCE/WAVES_48_TO_84_DELTA_LEDGER.json --out independent_provenance.json
```

## Governance and closure limits

Issue #3 remains OPEN. The 85 S19 numerical replacement certificates are valid separately from historic provenance; the original 85 S19 records and 678 S18 historical delta rows remain absent. Full duplicate-resistant census across 65,145 historical residual rows (45,000 previously processed), retained Stage B 10,163 rows, all exact residual GCD stripping, authenticated provenance, raw chunk inputs and portable independent replay remain the broader obligations. Do not silently narrow the issue or infer global coverage/noncoverage from a fixed-period pilot. T06 itself only checks inherited historical gap counts and the old pilot through the W83 T07 script; it does not join the new 10 IDs. The independent script adds this join. The outer preflight must bind the actual pinned sources/manifests; T06 is not a substitute for that gate.

**Recommendation:** HOLD PR #2 and leave Issue #3 OPEN.

## Live replay result

T06 completed with exit 0, 8/8 checks PASS, 82,189 ms (inherited W83 T07 72,961 ms). S19: 85/85 numerical replacement closures, 2,633 distinct primes/prime-order pairs, 2,353 distinct order values, 6,045 known plus 36 residual occurrences (6,081 total), 6,328 valuation sum, maximum valuation 6; worst charge 194447/194796 at period 10713780 (<1). The full-GCD equality component is pinned W80 exact GMP output, not a fresh full 85-row GMP computation in T06. GE100: 557 IDs, 49,240 prime occurrences, 10,157 distinct prime-order pairs, 9,169 order values. Manifest checks 14/14 source and 86/86 review with exact totals 15 and 87. Tracked filename scan 3,749, no private-queue filename hits.

The separate independent script also completed exit 0. Fresh census digest `fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d`. All support orders, valuations, rational charges, W83 file memberships/hashes and the 23/534 join agree. The 557 GE100 additive known-prime masses remain ≥1; finite exclusions rely on overlap, not additive mass alone.
