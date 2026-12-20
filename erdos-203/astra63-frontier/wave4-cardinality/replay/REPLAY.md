# Exact replay for the Wave‑4 partial results

Start at the GitHub README. Run Python without -O. Requirements: Python 3.10+ with NumPy and SciPy, an unzip tool, and a C++17/GMP compiler (for census completeness rather than the score-only replays). Parallel occupancy wrapper uses a fork-default POSIX Python. Nothing below needs a network connection once dependencies are present.

```sh
sha256sum -c SHA256SUMS-AUDIT
unzip -q -n Erdos203_Mixed_Tail_Council.zip
(cd mod3_release && sha256sum -c SHA256SUMS)
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1

python -u w4check/cube6718.py
python -u w4check/occ2285.py
python -u w4check/power_families_replay.py
python -u w4check/fix2258.py --all

# The high-occupancy branch uses the already frozen Wave‑3 slice-only budget 2,250.
python -u w3audit/noncube_fast_replay.py
# Verify low-occupancy tail envelopes inherited from Wave‑3.
python -u w3audit/occ_check.py --finite-tail

# Exact exceptional-order census; the scan generates the tables to be checked.
python -u w3audit/check_shapes.py
python -u w3audit/check_mixed_subset.py
g++ -O2 -std=c++17 -Wall -Wextra w3audit/check_residual_direct.cpp -lgmpxx -lgmp -o check_residual
./check_residual w3audit/shape125.tsv
```

The exact direct residual log was computed in five disjoint round-robin shards; the one-shot command has the same coverage goal. For 100k inheritance, verify each order and its prime list in the generated 100k TSV agrees with its restriction in 125k. For diagnostics, `occ2299_pilot.py` uses five frozen phases and is NOT a theorem at 2,300. The bounded-order dossier uses an incomplete pool and is also NOT a theorem. No model here proves Erdős #203.
