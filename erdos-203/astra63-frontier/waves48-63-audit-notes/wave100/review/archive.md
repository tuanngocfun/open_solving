# Wave 100 inherited W92 archive replay

The parent checkout was independently resolved to `98634971af2f17aea98ada06fa72a9f8959e0e5e`. All four named W92/W94 pins in both incoming Wave 100 manifest modules agree and match the actual archived bytes. The new input archive itself includes none of those raw fixtures; this review uses the authenticated bytes in the parent checkout, rather than inferring their availability from manifest labels.

## Canonical finite frontier

The archived identifier arrays are exact integers and duplicate-free:

| Set | Count |
| --- | ---: |
| Canonical GE100 cohort | 557 |
| Inherited exclusions | 152 |
| W92 canaries | 8 |
| Verified finite union | 160 |
| Remaining old claims | 53 |
| Remaining outside old claims | 344 |
| Total remaining | 397 |

The three required disjoint partitions reproduce exactly. The cohort spans 10,002,960 to 10,999,800. Neither 55,440 nor 65,520 belongs to it. The Wave 100 candidate fan theorems therefore cannot increment the GE100 ledger, irrespective of their separate validity. Batch 1B was not executed. Historical 748 membership and original W87/W88 provenance remain unknown and unsubtracted.

## Executed arithmetic and directional replay

- Fresh C++17 regeneration of the entire 49,240-row modern census, SHA-256 `fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d`.
- The archived W92 peer verifier accepted 8/8 canary proofs: 768 known incidences, six residual primes in six bins, and the worst exact bound `209171/234600 < 1` at L=10,322,400. All eleven directional consistency controls were rejected.
- The deterministic exact join script reproduced its archived bytes and all partitions. These replays inherit the older 152 exclusions rather than recomputing every one.
- Native arithmetic uses gmpy2 2.3.2, GMP 6.3.0.

## Reproduction

With repository root R and extracted input I:

```bash
python3 -BO archive_replay.py "$R" "$I"
A="$R/erdos-203/astra63-frontier/waves48-63-audit-notes"
S="$A/wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs"
T=$(mktemp -d)
cat "$S"/s{17,18,19}_ge100.txt | sort -n > "$T/periods.txt"
g++ -std=c++17 -O3 "$A/wave90/review/provenance_census.cpp" -o "$T/regen"
"$T/regen" < "$T/periods.txt" > "$T/census.tsv"
sha256sum "$T/census.tsv"
python3 -BO "$A/wave92/review/peer.py" "$T/census.tsv"
python3 -BO "$A/wave98/review/native_peer/native_replay.py" "$A"
cp "$A/wave92/review/"{join.py,join.json,direction.json,batch.tsv,fold.tsv} "$T/"
(cd "$T" && python3 -BO join.py "$A")
```

The modern replay is evidence for eight fixed periods, not a general release gate or historical inclusion/exclusion certificate.

Fresh independent native replay completed with exit status zero: all 8/8 archived GCDs were recomputed by both full-integer GMP powering/GCD and modular-power GMP GCD, with identical results; see `archive_native.json`. The inventory results in Python `-B` and `-BO` were byte-identical. The canonical frontier remains **160/557**.
