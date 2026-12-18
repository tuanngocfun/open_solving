#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for pattern in '*.py' '*.cpp' '*.js' 'schedule.tsv'; do
  for source in $pattern; do cp -- "$source" "$tmp/"; done
done
cd "$tmp"
cp "$src/cube_profile_weights.json" .
if [[ "${FRONTIER_ONLY:-0}" == 1 ]]; then
  cp "$src/old_suffix_savings.log" "$src/baseline_q5_29.log" "$src/check_q31_finite.log" "$src/q31_analytic_exact.log" "$src"/deep14_*.log .
  python3 -B -S check_deep_ledger.py > deep_ledger.log
  python3 -B -S check_combined_rank_adaptive.py > combined_rank_adaptive.log
else
python3 -B -S check_cube_anchors.py > cube_anchors.log
g++ -std=c++17 -O3 old_suffix_savings.cpp -o old
./old schedule.tsv > old_suffix_savings.log
python3 -B -S make_replays.py "$tmp"
for q in 5 7 11 13 17 19 23 29; do
    g++ -std=c++17 -O3 "baseline_q${q}_finite.cpp" -o finite
    ./finite
    node "baseline_q${q}_analytic.js" schedule.tsv
done > baseline_q5_29.log
g++ -std=c++17 -O3 check_q31_finite.cpp -o finite
./finite > check_q31_finite.log
node check_q31_analytic_exact.js schedule.tsv > q31_analytic_exact.log
for q in 37 41 43 47 53 59 61; do
    tag="deep14_q${q}"
    if (( q >= 47 )); then tag="${tag}_D128M"; fi
    g++ -std=c++17 -O3 "${tag}_finite.cpp" -o finite
    ./finite > "${tag}_finite.log"
    node "${tag}_an.js" schedule.tsv > "${tag}_an.log"
done
python3 -B -S check_deep_ledger.py > deep_ledger.log
python3 -B -S check_combined_rank_adaptive.py > combined_rank_adaptive.log
fi
node check_cube_joint_finite.js > joint_finite.log
node check_stage_gain.js > stage_gain.log
python3 -B -S check_rank_geometry.py > rank_geometry.log
python3 -B -S check_lp_transport.py > lp_transport.log
python3 -B -S check_lp_single_profiles.py > lp_single_profiles.log
python3 -B -S check_cube_profiles.py > cube_profiles.log
python3 -B -S check_puncture_control.py > puncture_control.log
python3 -B -S check_cardinality_thinning.py > cardinality_thinning.log
python3 -B -S check_primitive_tail_census.py > primitive_tail_census.log
node check_cube_tail_floor.js > cube_tail_floor.log
for log in *.log; do diff -u "$src/$log" "$log"; done
printf 'All %s regenerated logs match.\n' "$(find . -maxdepth 1 -name '*.log' | wc -l)"
cat combined_rank_adaptive.log
tail -9 rank_geometry.log
if [[ "${VERIFY_ALL:-0}" == 1 ]]; then
    bash "$src/verify_profiles_exact.sh"
    (cd "$src/mod36" && python3 -B mod36_cardinality_40000.py) > "$tmp/cardinality.verify"
    diff -u "$src/mod36/mod36_cardinality_40000.log" "$tmp/cardinality.verify"
    if [[ "${FRONTIER_ONLY:-0}" == 1 ]]; then
        python3 -B -S check_cube_anchors.py > "$tmp/cube-anchors.verify"
        diff -u "$src/cube_anchors.log" "$tmp/cube-anchors.verify"
    fi
    printf 'Supplementary profile, cardinality, and anchor replays match.\n'
fi
if [[ "${VERIFY_NEW:-0}" == 1 ]]; then
    for checker in cube_uniform noncube_lift sparse_rank check_noncube_floor; do
        python3 -B -S "$src/mod144/$checker.py" > "$tmp/$checker.verify"
        diff -u "$src/mod144/$checker.log" "$tmp/$checker.verify"
    done
    python3 -B "$src/sixth-anchor/check_sixth_anchor.py" > "$tmp/sixth-anchor.verify"
    diff -u "$src/sixth-anchor/sixth_anchor.log" "$tmp/sixth-anchor.verify"
    bash "$src/cube67/replay.sh" "$src"
    printf 'The five-anchor and stage-67 replays match.\n'
fi
