#!/bin/sh
# Use a fresh directory; no generated artifacts go in the checkout.
set -eu
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
front=${FRONTIER:-"$here/.."}
run=$(mktemp -d "${TMPDIR:-/tmp}/odd-index-two.XXXXXXXX")
printf 'Temporary census, binary and wheel log: %s\n' "$run"
cxx=${CXX:-g++}
"$cxx" -O3 -std=c++17 -Wall -Wextra -Werror "$here/census.cpp" -o "$run/census"
"$run/census" "$run/full.tsv" "$run/odd.tsv"
"$cxx" -O3 -std=c++17 -Wall -Wextra -Werror "$here/wheel_index2odd.cpp" -o "$run/wheel"
"$run/wheel" 16000000 997 4 29 20 5 "$here/schedule.tsv" 499 4000000 0 30 unit-shifts ban-three > "$run/ban-three.log"
python3 -B -S "$here/check_odd.py" "$front" "$run"
