# Smaller strict finite-point witnesses (Wave 100 follow-up)
Using the independent Python integer-bitmask fan computation in `fan_python.py`, we performed 178 finite trials: for each of the six original strict fan cases, test increasing sizes n=400,425,… to first strict bound, then scan integers in the last 25-point bracket until the first passing size. The point enumeration is the pinned `grid_1x1` definition (side floor(sqrt(n))+1). The exact threshold may be nonmonotonic when the grid side changes; **this is not a globally minimality result**, not even across all n below the first passing coarse bracket. These are explicit smaller witnesses.

| L | Center set | Original n | Smaller n | H | H−n | min_cost | Union upper U | Strict margin n−U |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 65520 | {5,7} | 1200 | 1039 | 1254 | 215 | 216 | 1038 | 1 |
| 65520 | {5,7,11} | 800 | 693 | 852 | 159 | 160 | 692 | 1 |
| 65520 | {5,7,11,13} | 600 | 551 | 676 | 125 | 126 | 550 | 1 |
| 55440 | {5,7} | 1600 | 1253 | 1536 | 283 | 284 | 1252 | 1 |
| 55440 | {5,7,11} | 1000 | 922 | 1156 | 234 | 235 | 921 | 1 |
| 55440 | {5,7,11,13} | 800 | 676 | 872 | 196 | 197 | 675 | 1 |

Native GMP/C++17 independent histogram enumeration from `fan_cpp.cpp` was recompiled with the new sizes and replayed all six smaller witnesses, verifying complete prime pools and 10,850 center assignments, matching all six Python bounds exactly. The saved JSON files preserve both results. Original Wave 100 larger witnesses remain useful for their larger strict margins; smaller sets may help any subsequent proof producer.

Reproduction (from this review directory):
```bash
python3 -B thresholds.py > thresholds_replay.json 2> /dev/null
cmp thresholds.json thresholds_replay.json
python3 -B thresholds_cpp.py > thresholds_cpp_replay.json
cmp thresholds_cpp.json thresholds_cpp_replay.json
```
The result excludes only pure fixed-period coverings in the complete eligible prime models for these two periods, NOT the general Erdős #203 problem. No additional distinct period is claimed from six smaller witnesses. No GE100 cohort counts are altered.
