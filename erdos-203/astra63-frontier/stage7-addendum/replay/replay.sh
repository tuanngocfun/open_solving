#!/bin/sh
set -eu
cd "$(dirname "$0")"
a=$(mktemp)
trap 'rm -f "$a"' EXIT
python3 -B -S q11-499-local-pilot/q7_close.py baseline baseline/ban-three.log > "$a"
diff -u q11-499-local-pilot/q7-close-replay.txt "$a"
python3 -B -S q11-499-local-pilot/check.py baseline > "$a"
diff -u q11-499-local-pilot/higher-replay.txt "$a"
echo 'Corrected stage-7 and finite higher-stage replays match.'
