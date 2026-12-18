#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for family in cube noncube; do
  python3 -B -S "check_${family}_profiles.py" > "$tmp/${family}_profiles.log"
  diff -u "${family}_profiles.log" "$tmp/${family}_profiles.log"
done
