# W99 independent archived W92 evidence replay

The incoming W99 ZIP contains none of the four pinned raw W92 fixtures. Their bytes are available in the repository at the pinned parent audit commit 38021833ceb0e06531bf9191089b47d2d1738814. This is an independent replay of already certified fixed-period evidence, not validation of the incoming general gate.

Run with repository root R, W99 extracted input I, and Python with gmpy2 2.3.2 / GMP 6.3.0. The full census is freshly regenerated, not read from the W98 output.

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

Census replay matched 49,240 rows and SHA256 fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d. The raw W92 peer replayer verified 8/8 directional proofs, 768 known incidences, six residual primes and six bins, and maximum bound 209171/234600 at L=10322400. Its 11 supplied consistency mutations were rejected.

Duplicate-free partition of the archived 557 canonical periods: 160 = 152 inherited + 8 W92 canaries; 397 = 53 unverified old claims + 344 outside claims. This replay inherits the 152 prior exclusions rather than re-proving all of them. The historical 748 record is still UNKNOWN/UNSUBTRACTED, Batch 1B not executed, no new finite exclusions. HOLD PR #2, Issues #3/#4 remain open.

Fresh native replay completed (exit 0): all 8/8 full-power GMP GCDs and modular-power GMP GCDs equal the archived exact GCD values; see `archive_native.json`. The deterministic join replayer matched its archived output and all partitions (exit 0, `archive_join.log`).
