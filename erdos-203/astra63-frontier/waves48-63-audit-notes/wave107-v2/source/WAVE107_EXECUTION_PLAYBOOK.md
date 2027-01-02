# Wave 107 v2 Clean-Room Execution Playbook

All commands assume unpacking the ZIP into a clean directory with zero pre-compiled binaries.

## 1. Track 6 — Pure-Order Mod-36 Cap `60,000`
```bash
cd track6_mod36_cap60000
python3 -B verify_mod36_cap60000.py --cert opt_cap60000_freshlp_mod36.json
python3 -BO verify_mod36_cap60000.py --cert opt_cap60000_freshlp_mod36.json
```

## 2. Track 7 — Unrestricted Cardinality `|P| >= 1,506`
```bash
cd track7_cardinality1506
python3 -B verify_mod36_cardinality1506.py
python3 -BO verify_mod36_cardinality1506.py
```

## 3. Track 8 — Deterministic Census `M = 100,000`
```bash
cd track8_census_100k
g++ -O3 -std=c++17 -Wall -Wextra -Werror track8_census.cpp -o /tmp/track8_census -lgmpxx -lgmp
/tmp/track8_census 100000 /tmp/track8_census_100k.tsv /tmp/track8_big_cofactors_100k.tsv
```

## 4. Track 5 — ASan-Safe Interior Sweep `211..353`
```bash
cd track5_h3_hall_interior
g++ -O3 -std=c++17 -Wall -Wextra -Werror w107_interior_sweep.cpp -o /tmp/w107_interior_sweep
/tmp/w107_interior_sweep 211 353
```

## 5. Track 1 — `all48` C++ Grid-Cover Controls
```bash
cd track1_h3_all48
g++ -O3 -std=c++17 -Wall -Wextra -Werror classifier.cpp -o /tmp/classifier
/tmp/classifier 13 2 4 11 7 6 norm
/tmp/classifier 13 3 11 11 10 10 norm
```

## 6. Track 4 — Unbalanced `2 <= c != d <= 41` Census
```bash
cd track4_h3_unbalanced
python3 -B track4_census.py
```

## 7. Track 9 — Lean 4.19.0 CI Compile
```bash
lake env lean --json track9_lean4/W107Extensions.lean
```

## 8. Track 10 — Fail-Closed Gate v2 Live 18-Mutant Suite
```bash
cd track10_gate_v2
python3 -B test_w107_gate_mutants.py
```
