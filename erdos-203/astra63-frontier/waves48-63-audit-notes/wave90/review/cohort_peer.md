# W90 independent cohort reconciliation (membership only)

Recomputed from the three canonical S17/S18/S19 shards (183/182/192 unique, disjoint), the pinned W86/W89 public ledgers, original W90 certificates and delta ledger, and independently produced W90 live T01/T02. `cohort_peer.py` rejects duplicate keys and IDs, performs direct set equality, and checks every source/live/delta claimed field. Result: `PASS_MEMBERSHIP_ONLY_CONDITIONAL_ON_FRESH_MATH` under `python3 -B -O`.

- Canonical universe: 557. Baseline = 57 W86 + 28 W89 disjoint = 85; unresolved 472.
- The proposed 45 W90 IDs are distinct, within the 557 and outside the 85; disjoint 33 outside-two-screens (exact match to W89 remainder) plus 12 from prior unverified34. All 45 are among W89's previously **reported but unverified** 128, not new IDs beyond that earlier claim. The outside33 are part of unverified_new94, and prior12 are part of unverified_prior34.
- Conditional union, only after fresh proof replay: 130/557 certificable, 427 unresolved; all 427 belong to the original directional-screen455, including all 119 packing-screen and 86 Cartesian-screen IDs. Outside-two-screens45 would be fully cleared. Those screen memberships are not certificates.
- The earlier claimed213 would still include 83 unverified, consisting of 22 prior + 61 new; all 130 conditional verified IDs are within that old claim. Historical 748 proxy is not reduced; no provenance retrieval implied.
- Original W90 direct and modular TSVs each map bijectively to the 45 certificate IDs and match all GCD literals, but are byte-identical records. This proves stored consistency only, not two independent fresh computations. Actual replay results must be intersected with IDs before promotion.

No numerical exclusion was newly certified by this identity audit alone. Issues #3/#4 and PR2 remain OPEN/HOLD.
