# Public W90 carry-over: membership PASS only

Run `python3 -BO cohort.py PATH_TO_waves48-63-audit-notes > recovered.json`, then `cmp recovered.json cohort.json`. The JSON lists every period L in each queue.

The W67 archived S17/S18/S19 replay shards give 183+182+192 disjoint periods. W89's 213 claimed periods partition into certified85, unverified_prior34 and unverified_new94. Subtract the 45 distinct PASS rows from W90 final_numeric_join.json: 12 leave the first unresolved queue and 33 leave the second. The **22 + 61** survivors match W90 cohort_peer.json ID-for-ID. These 83 are part of the 427 still open, not additional to them. The other 344 have no claim in that 213.

The supplied W91 ZIP has no census, per-period certificate ledger or fresh numerical outputs. Public inputs suffice for identity recovery, not historical raw-shard provenance or a new mathematical exclusion. No arithmetic was promoted here.
