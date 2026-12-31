# W93 forward decision: Batch 1B remains locked

Input review HEAD `23e4de8e6870552d85dcfc4d2f2739ecf53850f5`. This is a planning and bookkeeping audit, not fresh arithmetic for Batch 1B. I did not execute Batch 1B, calculate its joint GCDs or release its gate. PR #2 remains DRAFT/HOLD; Issues #3/#4 and Erdős #203 remain OPEN.

## Independent cohort reconstruction

From the public S17/S18/S19 shards (183+182+192), the 213 W89 claimed IDs, the separately recorded W89 certified85, W90 passed45 records, W91 passed22 records and W92 passed8 records, the four certified sets are pairwise disjoint and all belong to the claimed213. Their union is 160 and its complement within the 557 is 397. The claimed213 minus the union is exactly 53; 344 are outside the original claims. These agree with, but were reconstructed without using as inputs, W92's aggregate join. W89's old newly claimed94 minus W90/91/92 also equals the 53. This inherits the earlier finite proof decisions, does not re-prove them, and does not assume the W89 claim records themselves are valid mathematical proofs.

Reproduce against a checked-out public waves48-63-audit-notes directory:

```python
# python3 rank93.py PATH_TO_waves48-63-audit-notes
from pathlib import Path
import json,sys,hashlib
A=Path(sys.argv[1])
def get(path): return json.loads((A/path).read_text())
def need(ok):
    if not ok: raise ValueError("cohort mismatch")
d=A/'wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs'
ss=[list(map(int,(d/f's{i}_ge100.txt').read_text().split())) for i in (17,18,19)]
U=set().union(*map(set,ss))
need([len(s) for s in ss]==[183,182,192] and len(U)==557)
a=get('wave89/review/cohort_reconciliation.json')
claimed=set(a['claimed213'])
W=[set(a['certified85']),
   {r['L'] for r in get('wave90/review/final_numeric_join.json')['rows'] if r['status']=='PASS'},
   {r['L'] for r in get('wave91/review/direction.json')['rows'] if r['passed'] is True},
   {r['L'] for r in get('wave92/review/direction.json')['rows'] if r['passed'] is True}]
need([len(s) for s in W]==[85,45,22,8])
C=set().union(*W)
need(len(C)==160 and len(claimed)==213 and C<=claimed<=U)
pending=claimed-C
need(len(pending)==53 and len(U-claimed)==344 and len(U-C)==397)
need(pending==set(a['unverified_new94'])-W[1]-W[2]-W[3])
def lpf(n):
    p=2; last=1
    while p*p<=n:
        while n%p==0: n//=p; last=p
        p+=1
    return max(n,last)
rank=sorted(pending,key=lambda n:(lpf(n),n))
for k,s in [('certified',C),('unverified53',pending),('Batch1B',rank[:12]),('other344',U-claimed)]:
    print(k,hashlib.sha256(''.join(f'{v}\n' for v in sorted(s)).encode()).hexdigest())
print([(v,lpf(v)) for v in rank])
need(pending==set(get('wave92/review/join.json')['ids']['unverified_claims']))
```

Canonical sorted LF decimal ID list SHA-256:
- Certified160: `d761cdf7a932038b03062e3ee2a53e30d16b08cc5048006d4993ed42ed611c97`
- Pending53: `c06b17ac448eb7b46715886413495b6308afad17eecd33cf69613cf2aacb008e`
- Batch1B12: `13b44ec754882cb90dd83b89c47015785948b7f6598a129003b48399603ff66a`
- Other344: `9dbe8ca89bf908a98c307dc05cf0ad1f60ab7fb4dee0f97b97397a45fc00157b`

Full pending53 ordered by (largest prime factor, period); exact proposed Batch1B first 12.

| Batch 1B | Largest prime factor | Existing census rows (work-size proxy only) |
|---:|---:|---:|
|10434600|31|102|
|10639200|31|94|
|10043280|37|86|
|10666656|37|95|
|10989000|37|94|
|10848600|41|105|
|10464480|43|71|
|10966032|43|86|
|10778040|47|108|
|10017000|53|94|
|10703880|53|97|
|10513800|59|86|

Next 1C (4): 10101600 (61), 10870200 (61), 10496640 (71), 10153080 (79).

Tail (37), each ID followed by LPF:
```
10219440 79
10159200 83
10682100 83
10895040 97
10127040 137
10274880 139
10052640 179
10141560 197
10244520 199
10862280 211
10436400 223
10904400 233
10020780 241
10436580 251
10016160 271
10237920 277
10385760 281
10459680 283
10829280 293
10153440 641
10185120 643
10248480 647
10343520 653
10438560 659
10470240 661
10129680 1279
10208880 1289
10351440 1307
10462320 1321
10509840 1327
10779120 1361
10770480 2137
10790640 2141
10800720 2143
10851120 2153
10891440 2161
10982160 2179
```

Note the LPF=79 tie at the 1C/tail boundary: ascending ID fixes the split. LPF is merely a heuristic for smooth divisors, not a runtime guarantee or a margin theorem. Census counts are not new proofs.

## Ranked work and stop rules

| Rank | Work | Prerequisite and value | Cost / stop |
|---:|---|---|---|
|1|Fix and re-audit the evidence contract against unchanged W92 Batch1A|Mandatory before fresh promotions; stops counterfeit PASS and scope confusion|Low–medium. Fail closed on any semantic counterexample; do not substitute passing selftests for production.|
|2|Reconcile old claims Batch1B, only after Rank1 clears|12 exact finite candidates; completes another bounded portion of claimed213 without new claim inflation|Medium. Two-ID shards, per-ID checkpoint logs and bounded time; stop on wrong/missing evidence, >2x canary median per method, or three consecutive real endpoint failures; reassess residual strategy.|
|3|Historical Issue #3 recovery and raw replay|Independent parallel lane, high provenance value, not required to prove a brand-new scoped finite exclusion|External archive-dependent. Stop when only proxy lists exist; do not access private688 or subtract modern proofs from legacy748. Resume only with authenticated originals or explicitly labelled reproducible regeneration.|
|4|Original H3, all-k Step2 and simultaneous actual-prime realizability|Independent parallel theorem-critical lane. Recover original identities and rank/denominator exceptions, including r=1 and q13,b=1,c=2,RHS5; prove NT-1/NT-2 if invoking nontrivial blocking and prove slope-specific constraints.|High/uncertain. Require symbolic derivations, all 48 original rows and adversarial boundary tests; do not expand scans absent a concrete compatibility obstruction. Local witnesses do not give simultaneous assignments.|
|5|Batch1C then tail53 reconciliation; packing/BBMST/LP pilots by measured marginal benefit|After new proofs are reconciled; method selection based on full residual-aware margins, not LPF alone, screen scores or probabilistic hardness.|Medium–high. Require 12–24 distinct candidate proof pilots; stop if three genuine endpoint failures or no incremental certified IDs under full residual bound. Never report prototype claims as proofs.|
|6|Remaining 344 outside claimed213|Only expand after robust direct and independent replay pipeline; prioritize verified potential margins from the historical screen with actual positive tail accounting.|High. Explicit quotas and runtime limits per shard. Distinct IDs only. Re-rank against current passed-set complement every wave.|

If full Batch1B is later independently accepted, the union would be 172/557, remaining 385 = 41 pending old claims + 344 outside. This is a hypothetical accounting result only. For any partial later batch, union and complements must be derived from separately passed distinct certificates, never from nominal target size. Any missing/conflicting artifact blocks gate clearance.

## Concrete acceptance contract for producer and independent validator

**Inputs and manifest.** Freeze actual checkout commit, package hash, all referenced code/data hashes and census provenance. Regenerate public census from canonical shard set using checked-in enumeration; require hash `fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d`. Record exact command lines, versions, native GMP backend, fresh output paths and process exit statuses. A signature/hash binds bytes, not truth. Validator must reject duplicate JSON keys, unknown fields, bool-as-int, noncanonical/duplicate IDs, symlink/path escapes, shared artifacts, wrong HEAD, stale output, missing files and hash mismatches. Rehash actual bytes and independently compare every manifest's exact expected key/path set. Derived summaries must come from parsed records, not caller assertions. No selftest flag accepted in production.

**Producer proof record for each L.** One uniquely keyed row for each in-scope period with full integer GCD, two computed modular checks, canonical census digest, prime/valuation/order records, stripped residual, each residual bin with least joint order, multiplicity-aware bin product, explicit capacity arithmetic, and directional certificate (q is prime, q divides L, 0<k<q, normal nonzero mod q, k distinct selected known primes, proof of projection relation and weight changes under removed stripes). Compute known mass as sum 1/e per distinct prime, not weighted by multiplicity or p−1. Derive retained known contribution and conservative residual tail, compare strict exact rational bound <1, and serialize margin=1−bound. Zero tail requires residual exactly 1, or an explicit independently checked stronger proof of no remaining contribution. On failure or timeout, preserve raw diagnostics, label HOLD/FAIL, and do not create synthetic substitute rows.

**Independent validator.** No use of producer's candidate-choice or arithmetic-output values as trusted evidence. Recompute exact gcd(2^L−1,3^L−1) with a native full-power route and independently implemented modular route; verify both actual computations agree and reproduce canonical recorded GCD. (Common GMP dependency is acknowledged; independence is of computation, not library.) Verify complete census strip against regenerated data, primality/order/minimal valuation, residual product, pairwise disjoint bin supports and exact least order. For each bin prove every supported prime exceeds census limit, lies in progression 1 mod lcm(d,2), and maximum distinct occurrence count via exact inequality product of first c terms <= bin < product of first c+1 terms. Reconstruct directional projection by checking kernel tangent directly rather than importing producer's normal constructor. Confirm selected primes are parallel; transverse contributions unchanged and retained parallel contributions inflate by at most q/(q−k); conservative tail >= true allowed residual contribution. If bins cannot be fully factored, require audited exact partition/remainder extraction for support and order/capacity; otherwise mark HOLD. Recompute all fractions from primary records, require strict B<1, and verify row digest. Check both arbitrary translates and at-most-one coset per prime are exactly the stated fixed-period torus model premises. No assertion on unrestricted global coverage.

**Gate verification.** Nine required unique track keys, distinct real paths and independently generated evidence with exact producer/validator roles, exit code=0, PASS only for declared replay scope, no errors or missing prerequisites; semantically validate each track's artifacts rather than status strings. Explicitly separate synthetic fixtures, live arithmetic, copied/inherited results; no fixture can satisfy a live track. Gate must consume the independent validator's recomputed proof records and compare the cohort sets/hashes to separately reconstructed public source sets. A joint-GCD-only result never authorizes full certification. Re-run unchanged W92 8 IDs and require exact 768 known pairs, six residual primes in six bins, weakest 209171/234600, positive margin 25429/234600 and batch GCD file digest `631291e7bee16b1e83bbb9297ab4260a3e113746772d7c0976737b32c0ed96f9`. Require actual T08 live-vs-fixture rows and expected semantic records rather than arbitrary successful files with same metadata.

**Negative controls.** In isolated temporary root, mutate one field at a time and regenerate artifact hashes; validator must still reject all. Include selftest flag or missing GMP, exit-0/FAIL child, duplicate/missing/outside period or known prime, false order/valuation/primality, GCD off-by-one (even if two submitted ledgers agree), residual false zero, wrong bin product/order/capacity/first/step, opaque or self-asserted zero witness, undercharged residual, composite q, zero normal, wrong selected prime or duplicate, nondividing q, invalid k, bound=1, forged PASS artifact with wrong contents/executable, duplicated or linked paths, incomplete cohort, stale HEAD and provenance intersection without raw ID rows. A test that only checks changed hash or schema is not a semantic negative control. Require positive tiny fixtures and actual eight live endpoints; report separately.

**Release.** Independent replay report must explicitly say which scope passed, by whom and on which inputs and command(s). Only immutable, reviewable scoped evidence may be submitted for review; no default merge or issue closure. #3 needs original provenance/unique-ID intersection recovery; #4 needs full original theorem proof, not the new blueprint's numerical controls. Gate FAIL leaves 160/557 and Batch1B locked.
