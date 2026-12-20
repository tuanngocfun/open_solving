#!/usr/bin/env bash
set -euo pipefail
here="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
m="$here/certificates/noncube_occ_2401_manifest.json"
v="$here/verifiers/verify_noncube_hardened.py"
python_bin=${PYTHON:-python3}
case "${1:-}" in
  binding)
    "$python_bin" -I -B "$v" --manifest "$m" --expected-n-tot 2400 --start 299 --end 300 --brute-top-k 1
    ;;
  evidence)
    "$python_bin" -I -B "$here/verifiers/check_shards.py" "$m" "$here"/evidence/r7_*_replay_2401_*.json
    ;;
  bridge)
    "$python_bin" -I -B "$here/verifiers/check_slot49.py"
    ;;
  full)
    if [[ $# -ne 2 ]]; then printf '%s\n' "usage: $0 full OUTPUT_DIRECTORY" >&2; exit 2; fi
    mkdir -p "$2"
    "$python_bin" -I -B "$v" --manifest "$m" --expected-n-tot 2400 --end 576 --brute-top-k 5 --out-report "$2/replay.json"
    "$python_bin" -I -B "$here/verifiers/check_shards.py" "$m" "$2/replay.json"
    "$python_bin" -I -B "$here/verifiers/check_slot49.py"
    ;;
  *) printf '%s\n' "usage: $0 {binding|evidence|bridge|full OUTPUT_DIRECTORY}" >&2; exit 2 ;;
esac
