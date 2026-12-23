#!/bin/sh
set -eu
cd "$(dirname "$0")"
g++ -std=c++17 -O3 -Wall -Wextra -Werror -shared -fPIC accel.cpp -o accel.so
SIEVE_NATIVE=1 python3 -B -O interval_parity.py
SIEVE_NATIVE=1 python3 -B -O batch4.py --workers 3
python3 -B -O summarize.py
