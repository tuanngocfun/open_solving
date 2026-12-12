#!/bin/sh
# Run from the root of the checkout; retain replays and final CSV in OUT.
set -eu
out=${1:-/tmp/erdos203-three-replay}
p=erdos-203/combined-screen/tools
r=erdos-203/astra63-frontier
mkdir -p "$out"
g++ -std=c++17 -O3 -Wall -Wextra -Werror \
  "$p/verify_primitive_residue_wheel.cpp" -o "$out/wheel"
python3 "$p/verify_primitive_unit_shifts.py" "$out/wheel" > "$out/unit_shifts.log"
python3 "$p/verify_primitive_conditional71.py" "$out/wheel" > "$out/conditional71.log"
python3 "$p/verify_primitive_pair_pass.py" "$out/wheel" "$out/original.csv" > "$out/original.log"
python3 "$r/verify_three_nonfull.py" \
  "$out/original.csv" "$out/conditional71.log" "$out/three_nonfull.csv"
