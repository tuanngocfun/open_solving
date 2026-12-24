#!/usr/bin/env bash
# Reconstruct the bulk generated tables, preserving archived source and logs.
set -euo pipefail
cd "$(dirname "$0")"
root=$PWD
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
build_run() {
  local source=$1 dest=$2
  shift 2
  mkdir -p "$tmp/run"
  g++ -O3 -std=c++17 "$root/$source" -o "$tmp/runner"
  (cd "$tmp/run"; "$tmp/runner" "$@")
  mkdir -p "$(dirname "$dest")"
  cp "$tmp/run/unclosed.tsv" "$dest"
}
build_run out/exact_stageA/exact_stageA.cpp out/exact_stageA/unclosed.tsv 7000000
build_run out/exact_stageA/exact_stageA.cpp out/d_wheel/baseline/unclosed.tsv 1000000
build_run out/d_refinedap/refined.cpp out/d_refinedap/unclosed.tsv 7000000 8
build_run out/d_wheel/exact_stageA_wheel.cpp out/d_wheel/unclosed.tsv 7000000
build_run out/d_wheel/exact_stageA_wheel.cpp out/d_wheel/pilot_wheel_unclosed.tsv 1000000
build_run out/combined/combined.cpp out/combined/unclosed.tsv 7000000
build_run out/combined/combined.cpp out/c_combined/run/unclosed.tsv 1000000
g++ -O3 -std=c++17 "$root/out/r46d1/exact_census.cpp" -o "$tmp/runner"
(cd "$tmp/run"; "$tmp/runner")
cp "$tmp/run/count_e.tsv" out/r46d1/count_e.tsv
sha256sum -c REGENERATED_FILES.txt
