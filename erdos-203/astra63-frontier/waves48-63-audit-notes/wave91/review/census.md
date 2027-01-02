# W91 public census replay

Run from waves48-63-audit-notes:
```bash
cat wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs/s{17,18,19}_ge100.txt | sort -n > periods.txt
g++ -std=c++17 -O3 wave90/review/provenance_census.cpp -o regen
./regen < periods.txt > census.tsv
sha256sum census.tsv
```

Observed SHA-256: fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d. Rows are (L,p,joint order) for primes 5 through 22,000,000 with joint order dividing L. This reproduces W90's bounded input, not historical raw shards or a finite exclusion.

557 periods; 49240 unique (L,p) incidences; 1693 incidences for W90 conditional_prior22_ids.

L | incidences
---|---:
10404240 | 62
10446480 | 38
10515120 | 58
10549440 | 102
10552080 | 58
10567200 | 109
10570560 | 112
10604880 | 82
10656360 | 131
10662960 | 56
10672200 | 130
10686060 | 70
10718400 | 118
10764000 | 108
10826640 | 37
10847760 | 50
10874160 | 42
10935540 | 65
10937520 | 41
10958640 | 62
10963260 | 77
10982400 | 85
