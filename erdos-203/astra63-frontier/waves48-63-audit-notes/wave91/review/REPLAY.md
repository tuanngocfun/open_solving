# W91 prior22 public replay

Use Bash on Linux, Python 3.11+ with gmpy2, and g++ (C++17). Use LF files.
From the repo root, take W90 inputs at 8a19f49880a7a8d42e379533a60703913bf44d51
and place the public W91 review alongside wave90 as below (or set R to
its absolute path). The public replay does not require the original archive.
Use a scratch copy because two checks regenerate TSV outputs.

```bash
set -euo pipefail
A="$PWD/erdos-203/astra63-frontier/waves48-63-audit-notes"
R="$A/wave91/review"
T=$(mktemp -d)
cp -R "$R" "$T/review"
cd "$T/review"
python3 -BO cohort.py "$A" | cmp - cohort.json
cat "$A"/wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs/s{17,18,19}_ge100.txt | sort -n > ../periods.txt
g++ -std=c++17 -O3 "$A/wave90/review/provenance_census.cpp" -o ../regen
../regen < ../periods.txt > ../census.tsv
python3 -BO recompute.py
python3 -BO mods.py
cmp mods.tsv "$R/mods.tsv"
cmp mods.tsv realgcd.tsv
python3 -BO direction.py ../census.tsv --out ../fresh.json
cmp ../fresh.json direction.json
python3 -BO mods_check.py ../census.tsv
cmp mods_residual.tsv "$R/mods_residual.tsv"
python3 -BO direction_peer.py ../census.tsv
python3 -BO join.py "$A" ../census.tsv | cmp - join.json
```

Require zero exit throughout. In particular, run the full GCD check before
accepting bounds: neither table agreement nor the join proves completeness.
Both full and folded routes use GMP. The peer should report 22 periods,
1,693 known incidences, seven residual incidences in seven bins and worst
bound 2632393/2664090 at 10656360. Assuming W90's 130, this gives 152/557
finite exclusions, 405 remaining, 61 still unverified within the old claims.
This does not replay W90's earlier proofs, validate the incoming gateway,
recover historical shards or prove the unrestricted conjecture.
