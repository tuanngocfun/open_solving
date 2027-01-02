# W92 public finite replay

Run in Bash from the repository root (Linux, LF checkout, g++ with C++17,
Python 3.11+ with gmpy2 installed). This uses only checked-in inputs. Allow
several minutes for two independent implementations of the eight GCDs;
both use GMP. The batch table is a comparison target, not a third required
calculation. No source archive or private storage is required.

```bash
(
set -euo pipefail
export LC_ALL=C
A="$(pwd -P)/erdos-203/astra63-frontier/waves48-63-audit-notes"
R="$A/wave92/review"
S="$A/wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs"
T=$(mktemp -d /tmp/w92-replay.XXXXXXXX)
mkdir "$T/review"
cp "$R"/{direct,fold,peer,direction,join,h3,neg1}.py "$R/batch.tsv" "$T/review/"
cd "$T/review"
python3 -B -c 'import gmpy2'
cat "$S"/s{17,18,19}_ge100.txt | sort -n > "$T/periods.txt"
g++ -std=c++17 -O3 "$A/wave90/review/provenance_census.cpp" -o "$T/regen"
"$T/regen" < "$T/periods.txt" > "$T/census.tsv"
echo "fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d  $T/census.tsv" | sha256sum -c -
python3 -B fold.py
cmp fold.tsv "$R/fold.tsv"
cmp fold.tsv batch.tsv
python3 -B direct.py "$A/wave91/review/cohort.json"
python3 -B direction.py "$T/census.tsv"
cmp direction.json "$R/direction.json"
python3 -B peer.py "$T/census.tsv" "$T/review/direction.json"
python3 -B join.py "$A"
cmp join.json "$R/join.json"
python3 -B h3.py
python3 -B neg1.py "$A/wave90/review/realizability_w90_50m.tsv"
)
```

Require a zero exit throughout. The full-power check binds both tables;
peer verification consumes the regenerated ledger and bounds, not just
the census. Only then interpret the join: contingent on W91's 152 and
these eight finite exclusions, 160/557 are excluded, 397 remain, including
53 old claims. The join alone verifies no proof. The last two scripts
check finite geometry examples and recorded witness rows, not unrestricted
H3, scan completeness or simultaneous realizability. This replay does not
reaudit earlier proofs, recover missing historical inputs, or validate the
incoming gate.
