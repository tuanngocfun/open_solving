#!/bin/bash
set -eu
cd "$(dirname "$0")"
bin=$(mktemp)
trap 'rm -f "$bin"' EXIT
g++ -O3 -Wall -Wextra -std=c++17 smallrect.cpp -o "$bin"
while read -r p; do
  echo "$p"; rc=0
  timeout 25 "$bin" $p || rc=$?
  echo "exit=$rc"
done < params.txt
echo "positive controls"
"$bin" 4 4 1 9
"$bin" 10 10 1 3
