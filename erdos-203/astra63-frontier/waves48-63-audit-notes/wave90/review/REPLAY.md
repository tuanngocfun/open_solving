# Reproducing the Wave 90 numerical audit

This folder contains scoped, separately checked proof inputs and independent outputs. The original supplied gate (not reproduced here) is an observed regression result, not a complete proof engine. Its archived live outputs and submitted delta ledger are labelled by directory and used for identity audits only.

Prerequisites: Python 3, SymPy for factor discovery (prime factors are deterministically checked), C++17 compiler and GMP/GMPXX development libraries. Use a separate clean checkout at the pinned W89 SHA for historical inputs. Execute in a scratch copy; do not overwrite the committed evidence. The following Bash commands assume `W90` is the absolute path to this wave directory, and `REPO` the absolute path to the pinned W89 checkout.

```bash
set -e
work=$(mktemp -d)
cp -a "$W90/source" "$W90/review" "$work/"
cd "$work/review"
python3 ../source/assemble_certificates.py --out ../source/w90_new45_certificates.json
# Recompute fresh dual GCDs, not merely compare stored input copies.
g++ -std=c++17 -O3 replay_a_mersenne.cpp -lgmp -o replay_a_mersenne
./replay_a_mersenne < replay_a_ids.txt > replay_a_mersenne.tsv
python3 -B -O replay_a.py --source ../source --out-dir .
python3 -B -O replay_a_finish.py --source ../source --out-dir .
g++ -std=c++17 -O3 replay_b_mersenne.cpp -lgmpxx -lgmp -o replay_b_mersenne
python3 -c 'import json; print(*[r["L"] for r in sorted(json.load(open("../source/w90_new45_certificates.json"))["rows"],key=lambda r:r["L"])[15:30]],sep="\n")' > ids_b.txt
./replay_b_mersenne < ids_b.txt > replay_b_gcd.tsv
python3 -B -O replay_b.py ../source replay_b_gcd.tsv replay_b.json
g++ -std=c++17 -O3 replay_c_gmp.cpp -lgmpxx -lgmp -o replay_c_gmp
L_VALUES=$(python3 -c 'import json; print(*[r["L"] for r in sorted(json.load(open("../source/w90_new45_certificates.json"))["rows"],key=lambda r:r["L"])[30:]])')
./replay_c_gmp $L_VALUES > replay_c_gmp.tsv
python3 -B -O replay_c_verify.py --cert ../source/w90_new45_certificates.json --gmp replay_c_gmp.tsv --out replay_c.json
# Complete public known-prime census and independent proof reconciliation.
BASE="$REPO/erdos-203/astra63-frontier/waves48-63-audit-notes"
SHARDS="$BASE/wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs"
cat "$SHARDS"/s{17,18,19}_ge100.txt | sort -n > periods.txt
g++ -std=c++17 -O3 provenance_census.cpp -o provenance_census
./provenance_census < periods.txt > provenance_census.tsv
python3 -B -O census_join.py --cert ../source/w90_new45_certificates.json --census provenance_census.tsv --out census_join.json
python3 -B -O bin_council.py ../source/w90_new45_certificates.json --out bin_council.json
python3 -B -O cohort_peer.py --repo "$REPO" --source ../source --live live --out cohort_peer.json
python3 -B -O final_numeric_join.py --source ../source --review .
```

The original source SHA-256 list documents the complete received ZIP; it is not a list of all published source files. The published manifest covers this wave's actual files. Exact certificate reconstruction checks SHA-256 `a398203b77f374d35e3d3d5ca60dda1213728f5f5942898385c7777e052190bd`. For inherited scope and commands, see [AP/roots](ap_peer.md), [realizability](realizability.md), [certificates](certs_peer.md).
