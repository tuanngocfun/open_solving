#!/usr/bin/env bash
# Build and audit the new proofs with a fresh import path. No Mathlib needed.
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
lean_bin=${LEAN_BIN:-lean}
if [[ $lean_bin == */* ]]; then lean_bin=$(realpath -- "$lean_bin"); fi
version=$("$lean_bin" --version)
printf '%s\n' "$version"
if [[ $version != 'Lean (version 4.19.0,'* ]]; then
  printf 'Expected Lean 4.19.0, as pinned by lean-toolchain.\n' >&2
  exit 1
fi

python3 replay/gen_peel_round1_survivors.py --check
python3 replay/gen_smooth43_fiber_caps.py --check
python3 replay/gen_smooth43_primary_caps.py --check

build_dir=$(mktemp -d)
trap 'rm -rf -- "$build_dir"' EXIT
export LEAN_PATH=$build_dir

for module in WeightedFiberBridge ReversePeeling SmoothFiberInterface PrimeSquarePeeling Peel43Layer Peel23Layer PeelRoundCRT PeelSquareBatch PrimePowerPeeling PeelHigherBatch SurvivorPeriods PeelRound2Blocks PeelRound1Rows PeelRound1Preservation Peel43Restore Smooth43FiberCaps Smooth43CoreBridge LocalOffsetCaps Smooth43PrimaryCaps Smooth43PrimaryData Smooth43CapApplication; do
  printf "Checking %s\n" "$module" >&2
  (cd lean && "$lean_bin" -DwarningAsError=true -o "$build_dir/$module.olean" "$module.lean") \
    | tee -a "$build_dir/axioms.txt"
done

# Fail closed on unexpected axioms, including sorryAx and compiler trust.
# Match each public theorem audit, so a removed audit cannot go unnoticed.
awk -F "\047" '
  BEGIN {
    expected["WeightedFiberBridge.capped_conditional_mass"] = 1
    expected["WeightedFiberBridge.weighted_incidence_identity"] = 1
    expected["WeightedFiberBridge.exists_light_escape"] = 1
    expected["WeightedFiberBridge.exists_uncovered"] = 1
    expected["Erdos203.ReversePeeling.exists_avoiding_graphs"] = 1
    expected["Erdos203.ReversePeeling.hits_unitGraphX"] = 1
    expected["Erdos203.ReversePeeling.hits_unitGraphY"] = 1
    expected["Erdos203.ReversePeeling.parallel_boundary"] = 1
    expected["Erdos203.ReversePeeling.appendDigit_mod"] = 1
    expected["Erdos203.ReversePeeling.restoreRound"] = 1
    expected["Erdos203.ReversePeeling.restoreStages"] = 1
    expected["Erdos203.Peel43Layer.digit_congruence"] = 1
    expected["Erdos203.Peel43Layer.hits_invertibleX"] = 1
    expected["Erdos203.Peel43Layer.hits_invertibleY"] = 1
    expected["Erdos203.Peel43Layer.row_count"] = 1
    expected["Erdos203.Peel43Layer.row_arithmetic"] = 1
    expected["Erdos203.Peel43Layer.six_row_digit_lift"] = 1
    expected["Erdos203.Peel43Layer.power_eq_iff_exponents"] = 1
    expected["Erdos203.Peel43Layer.six_projected_prime_targets_missed"] = 1
    expected["Erdos203.Peel43Layer.six_original_prime_targets_missed"] = 1
    expected["Erdos203.PrimeSquarePeeling.digit_congruence_at"] = 1
    expected["Erdos203.PrimeSquarePeeling.digit_congruence"] = 1
    expected["Erdos203.PrimeSquarePeeling.hits_invertibleX"] = 1
    expected["Erdos203.PrimeSquarePeeling.hits_invertibleY"] = 1
    expected["Erdos203.PrimeSquarePeeling.row_digit_lift"] = 1
    expected["Erdos203.PrimeSquarePeeling.square_divisor_cases"] = 1
    expected["Erdos203.PrimeSquarePeeling.pow_reduce"] = 1
    expected["Erdos203.PrimeSquarePeeling.periodic_power_eq_iff_exponents"] = 1
    expected["Erdos203.PrimeSquarePeeling.power_eq_iff_exponents"] = 1
    expected["Erdos203.PrimeSquarePeeling.projected_prime_targets_missed"] = 1
    expected["Erdos203.PrimeSquarePeeling.original_prime_targets_missed"] = 1
    expected["Erdos203.Peel23Layer.row_count"] = 1
    expected["Erdos203.Peel23Layer.row_arithmetic"] = 1
    expected["Erdos203.Peel23Layer.twenty_one_row_digit_lift"] = 1
    expected["Erdos203.Peel23Layer.power_eq_iff_exponents"] = 1
    expected["Erdos203.Peel23Layer.twenty_one_projected_prime_targets_missed"] = 1
    expected["Erdos203.Peel23Layer.twenty_one_original_prime_targets_missed"] = 1
    expected["Erdos203.PeelRoundCRT.crt_pair"] = 1
    expected["Erdos203.PeelRoundCRT.crt_many"] = 1
    expected["Erdos203.PeelRoundCRT.assemble23and43"] = 1
    expected["Erdos203.PeelRoundCRT.avoid23and43_with_remainder"] = 1
    expected["Erdos203.PeelRoundCRT.avoid23and43"] = 1
    expected["Erdos203.PeelRoundCRT.avoid23and43_with_other_cells"] = 1
    expected["Erdos203.PeelRoundCRT.other_round_one_coprime"] = 1
    expected["Erdos203.PeelRoundCRT.other_round_one_coprime_to_23_and_43"] = 1
    expected["Erdos203.PeelRoundCRT.actual_round_one_grid"] = 1
    expected["Erdos203.PeelSquareBatch.block_counts"] = 1
    expected["Erdos203.PeelSquareBatch.block_arithmetic"] = 1
    expected["Erdos203.PeelSquareBatch.assemble_local_blocks"] = 1
    expected["Erdos203.PeelSquareBatch.square_batch_grid_coprime"] = 1
    expected["Erdos203.PeelSquareBatch.square_batch_distinct_rows"] = 1
    expected["Erdos203.PeelSquareBatch.square_batch_row_count"] = 1
    expected["Erdos203.PeelSquareBatch.actual_round_one_square_batch"] = 1
    expected["Erdos203.PrimePowerPeeling.divisor_cases_of_small"] = 1
    expected["Erdos203.PrimePowerPeeling.digit_lift"] = 1
    expected["Erdos203.PrimePowerPeeling.original_targets_missed"] = 1
    expected["Erdos203.PeelHigherBatch.block29_count"] = 1
    expected["Erdos203.PeelHigherBatch.block29_arithmetic"] = 1
    expected["Erdos203.PeelHigherBatch.block29_divisors"] = 1
    expected["Erdos203.PeelHigherBatch.avoid_48779"] = 1
    expected["Erdos203.PeelHigherBatch.block2_count"] = 1
    expected["Erdos203.PeelHigherBatch.block2_arithmetic"] = 1
    expected["Erdos203.PeelHigherBatch.block2_divisors"] = 1
    expected["Erdos203.PeelHigherBatch.block3_count"] = 1
    expected["Erdos203.PeelHigherBatch.block3_arithmetic"] = 1
    expected["Erdos203.PeelHigherBatch.block3_divisors"] = 1
    expected["Erdos203.PeelHigherBatch.block5_count"] = 1
    expected["Erdos203.PeelHigherBatch.block5_arithmetic"] = 1
    expected["Erdos203.PeelHigherBatch.block5_divisors"] = 1
    expected["Erdos203.PeelHigherBatch.block7_count"] = 1
    expected["Erdos203.PeelHigherBatch.block7_arithmetic"] = 1
    expected["Erdos203.PeelHigherBatch.block7_divisors"] = 1
    expected["Erdos203.PeelHigherBatch.block11_count"] = 1
    expected["Erdos203.PeelHigherBatch.block11_arithmetic"] = 1
    expected["Erdos203.PeelHigherBatch.block11_divisors"] = 1
    expected["Erdos203.PeelHigherBatch.block13_count"] = 1
    expected["Erdos203.PeelHigherBatch.block13_arithmetic"] = 1
    expected["Erdos203.PeelHigherBatch.block13_divisors"] = 1
    expected["Erdos203.PeelHigherBatch.block17_count"] = 1
    expected["Erdos203.PeelHigherBatch.block17_arithmetic"] = 1
    expected["Erdos203.PeelHigherBatch.block17_divisors"] = 1
    expected["Erdos203.PeelHigherBatch.block19_count"] = 1
    expected["Erdos203.PeelHigherBatch.block19_arithmetic"] = 1
    expected["Erdos203.PeelHigherBatch.block19_divisors"] = 1
    expected["Erdos203.PeelHigherBatch.first_round_grid_coprime"] = 1
    expected["Erdos203.PeelHigherBatch.first_round_distinct_rows"] = 1
    expected["Erdos203.PeelHigherBatch.first_round_row_count"] = 1
    expected["Erdos203.PeelHigherBatch.actual_first_round_avoids"] = 1
    expected["Erdos203.SurvivorPeriods.powModBits_eq"] = 1
    expected["Erdos203.SurvivorPeriods.mod_listPeriod"] = 1
    expected["Erdos203.SurvivorPeriods.rowCheck_preserves"] = 1
    expected["Erdos203.PeelRound1Rows.first_round_survivor_count"] = 1
    expected["Erdos203.PeelRound1Rows.first_round_survivor_checks"] = 1
    expected["Erdos203.PeelRound1Preservation.first_round_lower_period"] = 1
    expected["Erdos203.PeelRound1Preservation.first_round_preserves"] = 1
    expected["Erdos203.PeelRound1Preservation.actual_first_round_preserves_and_avoids"] = 1
    expected["Erdos203.PeelRound1Preservation.rejects_dividing_nonperiod"] = 1
    expected["Erdos203.PeelRound2Blocks.round2_removed_from_blocks"] = 1
    expected["Erdos203.PeelRound2Blocks.round2_grid"] = 1
    expected["Erdos203.PeelRound2Blocks.round2_count"] = 1
    expected["Erdos203.PeelRound2Blocks.round2_period"] = 1
    expected["Erdos203.PeelRound2Blocks.omitting_43_rejects_core_row"] = 1
    expected["Erdos203.PeelRound1Rows.round2_core_count"] = 1
    expected["Erdos203.PeelRound1Rows.round2_core_checks"] = 1
    expected["Erdos203.Peel43Restore.actual_second_round_preserves_and_avoids"] = 1
    expected["Erdos203.Peel43Restore.listed_pool_count"] = 1
    expected["Erdos203.Peel43Restore.restore_second_round"] = 1
    expected["Erdos203.Peel43Restore.restore_full_pool"] = 1
    expected["Erdos203.Smooth43FiberCaps.fiber_count"] = 1
    expected["Erdos203.Smooth43FiberCaps.fiber_rows_match"] = 1
    expected["Erdos203.Smooth43FiberCaps.floor_pos"] = 1
    expected["Erdos203.Smooth43FiberCaps.exact_scaled_budget"] = 1
    expected["Erdos203.Smooth43FiberCaps.cap_count"] = 1
    expected["Erdos203.Smooth43CoreBridge.combine_coordinates"] = 1
    expected["Erdos203.Smooth43CoreBridge.old_hit_independent"] = 1
    expected["Erdos203.Smooth43CoreBridge.projected_value_independent"] = 1
    expected["Erdos203.Smooth43CoreBridge.new_hit_implies_active"] = 1
    expected["Erdos203.Smooth43CoreBridge.escape_listed43_of_bounds"] = 1
    expected["Erdos203.LocalOffsetCaps.offsetsOK_bounds"] = 1
    expected["Erdos203.LocalOffsetCaps.solve_spec"] = 1
    expected["Erdos203.LocalOffsetCaps.solve_unique"] = 1
    expected["Erdos203.LocalOffsetCaps.oddOffsetsOK_bounds"] = 1
    expected["Erdos203.LocalOffsetCaps.scaled_product_bound"] = 1
    expected["Erdos203.LocalOffsetCaps.normalized_point_spec"] = 1
    expected["Erdos203.LocalOffsetCaps.normalized_point_complete"] = 1
    expected["Erdos203.LocalOffsetCaps.digit_lift_unique"] = 1
    expected["Erdos203.LocalOffsetCaps.form_translate"] = 1
    expected["Erdos203.LocalOffsetCaps.cartesian_event_mass"] = 1
    expected["Erdos203.Smooth43PrimaryCaps.local_offset_bound"] = 1
    expected["Erdos203.Smooth43PrimaryCaps.product_of_offset_caps"] = 1
    expected["Erdos203.Smooth43PrimaryCaps.product_den_pos"] = 1
    expected["Erdos203.Smooth43PrimaryData.low_normalizers"] = 1
    expected["Erdos203.Smooth43PrimaryData.checks"] = 1
    expected["Erdos203.Smooth43PrimaryData.rows_match"] = 1
    expected["Erdos203.Smooth43PrimaryData.factor_count"] = 1
    expected["Erdos203.Smooth43PrimaryData.every_fiber_row_has_offset_caps"] = 1
    expected["Erdos203.Smooth43CapApplication.activation_bounds_of_factorization"] = 1
    expected["Erdos203.Smooth43CapApplication.escape_listed43_of_primary_factorization"] = 1
    expected["SmoothFiberInterface.escape_full_of_capped_certificate"] = 1
    expected["SmoothFiberInterface.strict_on_scaled_caps"] = 1
    expected["SmoothFiberInterface.escape_core_of_capped_certificate"] = 1
    expected["SmoothFiberInterface.smooth43_budget_comparison"] = 1
    expected["SmoothFiberInterface.smooth47_budget_comparison"] = 1
  }
  function inspect(report, list, n, i, ax) {
    list = report
    if (list !~ /^ depends on axioms: \[.*\]$/) {
      print "Unrecognized axiom output: " list > "/dev/stderr"
      bad = 1
      return
    }
    sub(/^ depends on axioms: \[/, "", list)
    sub(/\]$/, "", list)
    n = split(list, ax, /, */)
    for (i = 1; i <= n; i++) {
      if (ax[i] != "propext" && ax[i] != "Classical.choice" && ax[i] != "Quot.sound") {
        print "Unexpected axiom: " ax[i] > "/dev/stderr"
        bad = 1
      }
    }
  }
  NF == 3 && $1 == "" && $3 == " does not depend on any axioms" {
    if (report != "") bad = 1
    seen[$2]++
    next
  }
  NF == 3 && $1 == "" && $3 ~ /^ depends on axioms: / {
    if (report != "") bad = 1
    seen[$2]++
    report = $3
    if (report ~ /\]$/) {
      inspect(report)
      report = ""
    }
    next
  }
  report != "" {
    if ($0 !~ /^ [[:alnum:]_., ]+\]?$/) {
      print "Unrecognized continuation: " $0 > "/dev/stderr"
      bad = 1
    }
    report = report $0
    if (report ~ /\]$/) {
      inspect(report)
      report = ""
    }
    next
  }
  /depends on axioms/ {
    print "Unrecognized axiom line: " $0 > "/dev/stderr"
    bad = 1
  }
  END {
    if (report != "") bad = 1
    for (name in expected) {
      if (seen[name] != 1) {
        print "Expected exactly one axiom result for " name > "/dev/stderr"
        bad = 1
      }
    }
    if (bad) exit 1
  }
' "$build_dir/axioms.txt"
printf 'All 21 modules built; audited declarations use only the standard axiom allowlist.\n'
