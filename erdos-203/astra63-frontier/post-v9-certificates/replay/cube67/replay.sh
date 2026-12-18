#!/usr/bin/env bash
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd)
parent=$(cd "${1:-$src/..}" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cp "$src"/{schedule.tsv,cube67_analytic.js,cube67_subcensus.js} "$tmp/"
cd "$tmp"
for D in 128000000 4000000; do
  log=cube67_finite.log
  if (( D == 4000000 )); then log=cube67_finite4M.log; fi
  g++ -std=c++17 -O3 -DCENSUS_D="$D" "$src/cube67_finite.cpp" -o finite
  ./finite > "$log"
done
node cube67_analytic.js schedule.tsv > cube67_analytic.log
node cube67_subcensus.js > cube67_subcensus.log
python3 -B -S "$src/check_cube67.py" "$parent" > cube67_rank.log
for log in *.log; do diff -u "$src/$log" "$log"; done
cat cube67_rank.log
