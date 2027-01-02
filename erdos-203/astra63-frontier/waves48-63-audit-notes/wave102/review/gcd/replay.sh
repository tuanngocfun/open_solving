#!/bin/bash
set -euo pipefail
source_dir="$(cd "$(dirname "$0")" && pwd)"
input="$(realpath "$1")"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
python3 -BO "$source_dir/verify_input.py" "$input"
g++ -std=c++17 -O3 -Wall -Wextra -Werror "$source_dir/gcd_exact.cpp" -lgmp -o "$tmp/exact"
ls row_*.txt | sort -V | xargs -P "${JOBS:-3}" -I '{}' sh -c './exact < "$1"' _ '{}'
