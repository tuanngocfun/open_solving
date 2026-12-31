# Replay

Extract the original Wave 100 archive to I; the independent review scripts live here and were run with gmpy2 2.3.2 (GMP 6.3.0), OR-Tools 9.15.6755 where needed, and g++ C++17. Use the exact parent checkout R for archived proof/census replays. Run master in I: `python3 -B test_w100_master_regression.py` and `python3 -BO test_w100_master_regression.py`.

The two independent decisive fan implementations require only Python stdlib or native GMP C++17; they do not import the incoming DP.
```bash
python3 -B fan_python.py
g++ -O3 -std=c++17 -Wall -Wextra -Werror fan_cpp.cpp -lgmpxx -lgmp -o fan_cpp
./fan_cpp
python3 -B council_fan.py
python3 -B council_scope.py "$R"
```
For remaining scripts, see companion reports for command-line arguments, dependencies, and scope. Repeat with -BO where supported. Timing-limited CEGAR generate runs can differ in count; archived raw trace replay is deterministic. No historical 748 subtraction or Batch 1B execution.
