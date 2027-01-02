# Wave 98 independent legacy finite-fixture replay
Exact pre-audit git head `ea435c8bc3c35a492f63a6b3de8ae385d71ad8a0`. No edits to original receipt/source, no Batch 1B computation. The historical 748 record remains UNKNOWN / UNSUBTRACTED. This checks modern fixed W92 canaries, not original W87/88 historical provenance. W98's manifest envelope reports fixed governance but does not itself read these raw files. Prior 152 exclusions remain inherited. Set A to the absolute waves48-63-audit-notes path in the pinned repository.
```sh
T=$(mktemp -d)
S="$A/wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs"
cat "$S"/s{17,18,19}_ge100.txt | sort -n > "$T/periods.txt"
g++ -std=c++17 -O3 "$A/wave90/review/provenance_census.cpp" -o "$T/census"
"$T/census" < "$T/periods.txt" > "$T/census.tsv"
sha256sum "$T/census.tsv"
python -BO "$A/wave92/review/peer.py" "$T/census.tsv"
python -BO native_replay.py "$A" # gmpy2/GMP required
```
Actual census replay produced 49,240 rows, SHA256 fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d. The stock W92 independent peer implementation (not W98 envelope) replay verified the eight exact directional residual bounds against that freshly regenerated census and pinned GCD ledger; 768 known incidences, 6 residual primes, 6 bins, worst 209171/234600 at L=10322400. All 11 specifically supplied mathematical consistency controls rejected; see residual-replay.log. The independent native replayer separately authenticates four fixed bytestring files, checks relevant cohort partition identities, uses exact GMP full-power gcd and modular powmod gcd, and compares both against each stored GCD. Scope fixed 8 only, no global proof, no new finite exclusions.
