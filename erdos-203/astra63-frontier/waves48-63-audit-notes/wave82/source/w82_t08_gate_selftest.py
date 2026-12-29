#!/usr/bin/env python3
"""Wave 82 Track T08: Hardened Gate Validator Self-Test (>=125 adversarial negative mocks)."""
from __future__ import annotations

import argparse
import copy
import json
import subprocess
import sys
import time
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import w82_gate_validator as gv


def _good_tracks() -> dict:
    return {
        "T01": {
            "track": "T01",
            "status": "PASS",
            "checks": {"c1": True, "c2": True},
            "strata_completely_factored": 56,
            "bezout_identities_verified": 116,
            "max_bezout_cgcd_bits": 302,
            "max_resultant_gcd_bits": 785,
            "exceptional_proper_primes_total": 201,
            "exceptional_proper_primes_unique": 106,
            "w4_consistent_exceptions_total": 118,
            "w4_consistent_exceptions_q_le_307": 42,
            "w4_consistent_exceptions_q_gt_307": 76,
            "w4_w6_eliminated_total": 110,
            "w4_w6_eliminated_q_gt_307": 76,
            "w4_w6_remaining_total": 8,
            "dedup_8_vs_176": {
                "remaining_w4_w6": 8,
                "w5_w6_survivors_q_le_307": 176,
                "overlap_count": 8,
                "only_in_rem8_count": 0,
                "union_unique_count": 176,
            },
            "specialization_78_partition": {
                "total": 78,
                "proven_inconsistent_count": 74,
                "genuine_local_cover_count": 2,
                "undecided_count": 2,
            },
            "exceptions_8_partition": {
                "total": 8,
                "proven_inconsistent_count": 4,
                "genuine_local_cover_count": 4,
                "undecided_count": 0,
            },
        },
        "T02": {
            "track": "W82-T02",
            "status": "PASS",
            "checks": {"c1": True},
            "integer_cover": {"M2_gcd": 163592, "prime_powers_verified": 60},
            "forcing_rectangles": {
                "total_count": 22,
                "all_D_diag": True,
                "unique_min_hitting_set_size": 4,
            },
            "q2_nonsingleton_lifting": {
                "c_only_3d_affine_kernel_verified": True,
                "drop_1_2_3_output_labels_consistent_q17": 0,
                "forced_D_total_lifts": 16,
                "forced_D_extra_slots_min": 12,
                "total_output_slots_with_singleton_ABC_and_nonzero_t": 29,
            },
            "scope_statement": "NOT a global Erdos #203 counterexample.",
        },
        "T03": {
            "track": "W82-T03",
            "status": "PASS",
            "checks": {"c1": True},
            "census_sha256": "fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d",
            "prime_occurrences": 49240,
            "distinct_joint_orders": 10157,
            "total_distinct_public_ids": 1126,
            "public_data_inventory": {"private_queues_touched": False},
            "overlap_pilots": {"s17_ge100": {}, "s18_ge100": {}, "s19_ge100": {}},
        },
        "T04": {
            "track": "W82-T04",
            "status": "PASS",
            "checks": {"c1": True},
            "abstract_width64": {
                "bound_k_min": 1412,
                "is_exact_abstract_optimum": True,
                "all_four_witness_tail_orders_zero_capacity": True,
            },
            "genuine_capacity_width64": {
                "strictly_improves_above_1412": True,
                "step_a_eliminate_4_witness_tail_orders": {
                    "k_min": 1424,
                    "gain_over_abstract_1412": 12,
                },
                "step_b_eliminate_all_zero_cap_123_130": {
                    "k_min": 1503,
                    "gain_over_abstract_1412": 91,
                },
            },
            "width128": {"cofactor_k_min": 2135, "gain_over_trivial": 3},
        },
        "T05": {
            "track": "W82_T05",
            "status": "PASS",
            "checks": {"c1": True},
            "ap_base_cases_verified": 28,
            "ap_singleton_configs_tested": 2040,
            "ap_singleton_necessary_consistent": 92,
            "ap_singleton_full_covers": 0,
            "q17_covers_verified": 224,
            "q17_orbits_verified": 20,
            "strict_drop_below_fixed_lb_orbits": 8,
            "tie_fixed_lb_orbits": 9,
            "above_fixed_lb_upper_only_orbits": 3,
            "ap_two_residue_configs_tested": 15564,
            "ap_two_residue_necessary_consistent": 1102,
            "ap_two_residue_full_covers": 18,
            "analytic_22slot_instances_verified": 164,
            "b1_b5_all_open": True,
        },
        "T06": {
            "track": "T06",
            "status": "PASS",
            "checks": {"c1": True},
            "repo_head": gv.EXPECTED_HEAD_DEFAULT,
            "counts": {
                "t03_survivors": 0,
                "t03_distinct_primes": 92,
                "t03_cert_nodes": 117,
                "t04_exhaustive_keys": 75,
                "t04_generic_rank2_shapes": 4,
                "t04_max_cubic_resultant_bits": 77,
                "rank3_strata": 63,
                "rank3_w4_eliminated": 56,
                "rank3_w5_to_w8_eliminated": 6,
                "rank3_generically_eliminated": 62,
                "rank3_generic_survivors": 1,
            },
            "integer_cover_witness": {"pairs_checked": 88, "missed_pairs": 0},
        },
        "T07": {
            "track": "T07",
            "status": "PASS",
            "checks": {"c1": True},
            "default_branch_head": gv.DEFAULT_BRANCH_HEAD,
            "pr_2_status": "HOLD",
            "issue_3_status": "OPEN",
            "issue_4_status": "OPEN",
            "erdos_203_status": "OPEN",
            "private_w62_688_accessed": False,
            "no_private_queue_published": True,
            "s19_exact_closure": {
                "periods_closed": 85,
                "periods_total": 85,
                "known_prime_occurrences": 6045,
                "residual_prime_occurrences": 36,
                "prime_occurrences": 6081,
            },
            "ge100_census": {
                "total_targets": 557,
                "known_mass_ge1": 557,
                "prime_occurrences": 49240,
                "distinct_joint_orders": 10157,
            },
        },
        "T08": {
            "track": "T08",
            "status": "PASS",
            "checks": {"c1": True},
            "neg_tests_total": 128,
            "neg_tests_rejected": 128,
            "w81_council_gap_negatives": 5,
            "expected_pins": gv.DEFAULT_EXPECTED_PINS,
            "outer_dispatch_positive_accepted": True,
        },
        "T09": {
            "track": "T09",
            "status": "PASS",
            "checks": {"c1": True},
            "repo_head": gv.EXPECTED_HEAD_DEFAULT,
            "primes_certified": 90,
            "pocklington_nodes": 100,
            "negative_schema_tests_rejected": 24,
            "wave81_source_manifest": {"verified": 14, "mismatches": 0},
            "wave81_review_manifest": {
                "verified": 111,
                "total_files_incl_manifest": 112,
                "mismatches": 0,
            },
        },
    }


def _good_outer(tracks: dict) -> dict:
    return {
        "status": "PASS",
        "head": gv.EXPECTED_HEAD_DEFAULT,
        "pins_verified": gv.DEFAULT_EXPECTED_PINS,
        "pins_total": gv.DEFAULT_EXPECTED_PINS,
        "ast_all_0_0_0": True,
        "semantic_contracts_enforced": True,
        "neg_tests_rejected": gv.EXPECTED_PREFLIGHT_NEG_TESTS,
        "neg_tests_total": gv.EXPECTED_PREFLIGHT_NEG_TESTS,
        "unified_gate": {
            "status": "PASS",
            "gate_label": gv.EXPECTED_GATE_LABEL,
            "repo_head": gv.EXPECTED_HEAD_DEFAULT,
            "executed_tracks": list(gv.EXPECTED_TRACKS),
            "tracks_passed": 9,
            "tracks_total": 9,
            "tracks": copy.deepcopy(tracks),
        },
    }


def _expect_reject(fn, name: str, failures: list) -> None:
    try:
        fn()
    except gv.GateValidationError:
        return
    failures.append(f"mock_not_rejected:{name}")


def main() -> int:
    parser = argparse.ArgumentParser(description="Wave 82 Track T08 Gate Self-Test")
    parser.add_argument("--repo", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    t0 = time.monotonic_ns()
    repo = Path(args.repo).resolve()
    head_proc = subprocess.run(
        ["git", "-C", str(repo), "rev-parse", "HEAD"],
        capture_output=True,
        text=True,
    )
    repo_head = head_proc.stdout.strip()
    pycache_count = sum(1 for _ in repo.rglob("__pycache__"))

    tracks = _good_tracks()
    positive_ok = 0
    for tid in gv.EXPECTED_TRACKS:
        gv.validate_track_record(tid, tracks[tid])
        positive_ok += 1

    outer = _good_outer(tracks)
    gv.validate_outer_dispatch_result(outer, gv.EXPECTED_HEAD_DEFAULT, gv.DEFAULT_EXPECTED_PINS)

    failures = []
    total_neg = 0
    w81_gap_neg = 0

    def run_track_neg(tid: str, mut_fn, label: str, is_w81_gap: bool = False):
        nonlocal total_neg, w81_gap_neg
        total_neg += 1
        if is_w81_gap:
            w81_gap_neg += 1
        rec = copy.deepcopy(tracks[tid])
        mut_fn(rec)
        _expect_reject(lambda: gv.validate_track_record(tid, rec), label, failures)

    def run_raw_neg(tid: str, rc: int, txt: str, err: str, label: str):
        nonlocal total_neg
        total_neg += 1
        _expect_reject(lambda: gv.validate_track_result(tid, rc, txt, err), label, failures)

    def run_outer_neg(mut_fn, label: str):
        nonlocal total_neg
        total_neg += 1
        obj = copy.deepcopy(outer)
        mut_fn(obj)
        _expect_reject(
            lambda: gv.validate_outer_dispatch_result(obj, gv.EXPECTED_HEAD_DEFAULT, gv.DEFAULT_EXPECTED_PINS),
            label,
            failures,
        )

    # 1) Five Wave 81 Council report-consistency gaps (explicitly closed)
    run_track_neg("T01", lambda r: r.__setitem__("strata_completely_factored", 0), "w81_gap_1_t01_strata_0", True)
    run_track_neg("T01", lambda r: r.__setitem__("bezout_identities_verified", 0), "w81_gap_2_t01_bezout_0", True)
    run_track_neg("T01", lambda r: r.__setitem__("w4_consistent_exceptions_total", 0), "w81_gap_3_t01_exc_0", True)
    run_track_neg("T01", lambda r: r.__setitem__("exceptional_proper_primes_total", 0), "w81_gap_4_t01_primes_0", True)
    run_track_neg("T05", lambda r: r.__setitem__("tie_fixed_lb_orbits", 0), "w81_gap_5_t05_tie_0", True)

    # 2) Structural & raw parsing negatives (25)
    good_t01_txt = json.dumps(tracks["T01"])
    run_raw_neg("T01", 1, good_t01_txt, "", "raw_nonzero_exit_1")
    run_raw_neg("T01", 2, good_t01_txt, "", "raw_nonzero_exit_2")
    run_raw_neg("T01", True, good_t01_txt, "", "raw_bool_exit")
    run_raw_neg("T01", 0, "", "", "raw_empty_stdout")
    run_raw_neg("T01", 0, "   \n", "", "raw_ws_stdout")
    run_raw_neg("T01", 0, "not-json", "", "raw_bad_json")
    run_raw_neg("T01", 0, "[]", "", "raw_json_list")
    run_raw_neg("T01", 0, '{"a":1,"a":2}', "", "raw_dup_keys")
    run_raw_neg("T01", 0, '{"status":"PASS","x":NaN}', "", "raw_nan_const")
    run_raw_neg("T01", 0, '{"status":"PASS","x":Infinity}', "", "raw_inf_const")
    run_raw_neg("T01", 0, good_t01_txt, "warning on stderr", "raw_nonempty_stderr")
    run_track_neg("T01", lambda r: r.__setitem__("status", "FAIL"), "struct_status_fail")
    run_track_neg("T01", lambda r: r.__setitem__("status", "WARN"), "struct_status_warn")
    run_track_neg("T01", lambda r: r.pop("status"), "struct_status_missing")
    run_track_neg("T01", lambda r: r.__setitem__("track", "T02"), "struct_track_mismatch")
    run_track_neg("T01", lambda r: r.pop("track"), "struct_track_missing")
    run_track_neg("T01", lambda r: r.__setitem__("checks", {}), "struct_checks_empty")
    run_track_neg("T01", lambda r: r.pop("checks"), "struct_checks_missing")
    run_track_neg("T01", lambda r: r.__setitem__("checks", []), "struct_checks_list")
    run_track_neg("T01", lambda r: r["checks"].__setitem__("c1", False), "struct_check_false")
    run_track_neg("T01", lambda r: r["checks"].__setitem__("c1", 1), "struct_check_int_1")
    run_track_neg("T01", lambda r: r["checks"].__setitem__("c1", "True"), "struct_check_str_true")
    run_track_neg("T01", lambda r: r["checks"].__setitem__("", True), "struct_check_empty_key")
    run_track_neg("T01", lambda r: r.__setitem__("errors", ["boom"]), "struct_errors_nonempty")
    run_track_neg("T01", lambda r: r.__setitem__("skipped", ["x"]), "struct_skipped_nonempty")

    # 3) T01 semantic & partition negatives (18)
    run_track_neg("T01", lambda r: r.__setitem__("strata_completely_factored", 55), "t01_strata_55")
    run_track_neg("T01", lambda r: r.__setitem__("strata_completely_factored", True), "t01_strata_bool")
    run_track_neg("T01", lambda r: r.__setitem__("bezout_identities_verified", 115), "t01_bezout_115")
    run_track_neg("T01", lambda r: r.__setitem__("max_bezout_cgcd_bits", 785), "t01_cgcd_785")
    run_track_neg("T01", lambda r: r.__setitem__("max_resultant_gcd_bits", 302), "t01_res_302")
    run_track_neg("T01", lambda r: r.__setitem__("exceptional_proper_primes_unique", 105), "t01_uniq_105")
    run_track_neg("T01", lambda r: r.__setitem__("w4_consistent_exceptions_q_le_307", 41), "t01_qle_41")
    run_track_neg("T01", lambda r: r.__setitem__("w4_consistent_exceptions_q_gt_307", 75), "t01_qgt_75")
    run_track_neg("T01", lambda r: r.__setitem__("w4_w6_eliminated_total", 109), "t01_elim_109")
    run_track_neg("T01", lambda r: r.__setitem__("w4_w6_remaining_total", 9), "t01_rem_9")
    run_track_neg("T01", lambda r: r["dedup_8_vs_176"].__setitem__("overlap_count", 7), "t01_dedup_7")
    run_track_neg("T01", lambda r: r["dedup_8_vs_176"].__setitem__("only_in_rem8_count", 1), "t01_dedup_only1")
    run_track_neg("T01", lambda r: r["specialization_78_partition"].__setitem__("total", 77), "t01_p78_77")
    run_track_neg("T01", lambda r: r["specialization_78_partition"].__setitem__("proven_inconsistent_count", 73), "t01_p78_73")
    run_track_neg("T01", lambda r: r["specialization_78_partition"].__setitem__("genuine_local_cover_count", 3), "t01_p78_gc3")
    run_track_neg("T01", lambda r: r["exceptions_8_partition"].__setitem__("total", 7), "t01_p8_7")
    run_track_neg("T01", lambda r: r["exceptions_8_partition"].__setitem__("proven_inconsistent_count", 3), "t01_p8_3")
    run_track_neg("T01", lambda r: r["exceptions_8_partition"].__setitem__("undecided_count", 1), "t01_p8_und1")

    # 4) T02 semantic negatives (10)
    run_track_neg("T02", lambda r: r["integer_cover"].__setitem__("M2_gcd", 1), "t02_m2_gcd_1")
    run_track_neg("T02", lambda r: r["integer_cover"].__setitem__("prime_powers_verified", 59), "t02_pp_59")
    run_track_neg("T02", lambda r: r["forcing_rectangles"].__setitem__("total_count", 21), "t02_fr_21")
    run_track_neg("T02", lambda r: r["forcing_rectangles"].__setitem__("all_D_diag", False), "t02_fr_diag_false")
    run_track_neg("T02", lambda r: r["forcing_rectangles"].__setitem__("unique_min_hitting_set_size", 3), "t02_fr_hit_3")
    run_track_neg("T02", lambda r: r["q2_nonsingleton_lifting"].__setitem__("c_only_3d_affine_kernel_verified", False), "t02_q2_ker_false")
    run_track_neg("T02", lambda r: r["q2_nonsingleton_lifting"].__setitem__("drop_1_2_3_output_labels_consistent_q17", 1), "t02_q2_drop_1")
    run_track_neg("T02", lambda r: r["q2_nonsingleton_lifting"].__setitem__("forced_D_total_lifts", 15), "t02_q2_lifts_15")
    run_track_neg("T02", lambda r: r["q2_nonsingleton_lifting"].__setitem__("total_output_slots_with_singleton_ABC_and_nonzero_t", 28), "t02_q2_slots_28")
    run_track_neg("T02", lambda r: r.__setitem__("scope_statement", "Global counterexample found"), "t02_scope_bad")

    # 5) T03 semantic negatives (7)
    run_track_neg("T03", lambda r: r.__setitem__("census_sha256", "0" * 64), "t03_sha_bad")
    run_track_neg("T03", lambda r: r.__setitem__("prime_occurrences", 49239), "t03_occ_bad")
    run_track_neg("T03", lambda r: r.__setitem__("distinct_joint_orders", 10156), "t03_ord_bad")
    run_track_neg("T03", lambda r: r.__setitem__("total_distinct_public_ids", 1125), "t03_ids_bad")
    run_track_neg("T03", lambda r: r["public_data_inventory"].__setitem__("private_queues_touched", True), "t03_priv_true")
    run_track_neg("T03", lambda r: r["overlap_pilots"].pop("s19_ge100"), "t03_missing_s19")
    run_track_neg("T03", lambda r: r["overlap_pilots"].__setitem__("extra", {}), "t03_extra_shard")

    # 6) T04 semantic negatives (10)
    run_track_neg("T04", lambda r: r["abstract_width64"].__setitem__("bound_k_min", 1411), "t04_aw_1411")
    run_track_neg("T04", lambda r: r["abstract_width64"].__setitem__("is_exact_abstract_optimum", False), "t04_aw_opt_false")
    run_track_neg("T04", lambda r: r["abstract_width64"].__setitem__("all_four_witness_tail_orders_zero_capacity", False), "t04_aw_zero_false")
    run_track_neg("T04", lambda r: r["genuine_capacity_width64"].__setitem__("strictly_improves_above_1412", False), "t04_gc_imp_false")
    run_track_neg("T04", lambda r: r["genuine_capacity_width64"]["step_a_eliminate_4_witness_tail_orders"].__setitem__("k_min", 1412), "t04_sa_1412")
    run_track_neg("T04", lambda r: r["genuine_capacity_width64"]["step_a_eliminate_4_witness_tail_orders"].__setitem__("gain_over_abstract_1412", 0), "t04_sa_gain_0")
    run_track_neg("T04", lambda r: r["genuine_capacity_width64"]["step_b_eliminate_all_zero_cap_123_130"].__setitem__("k_min", 1502), "t04_sb_1502")
    run_track_neg("T04", lambda r: r["genuine_capacity_width64"]["step_b_eliminate_all_zero_cap_123_130"].__setitem__("gain_over_abstract_1412", 90), "t04_sb_gain_90")
    run_track_neg("T04", lambda r: r["width128"].__setitem__("cofactor_k_min", 2132), "t04_w128_2132")
    run_track_neg("T04", lambda r: r["width128"].__setitem__("gain_over_trivial", 0), "t04_w128_gain_0")

    # 7) T05 semantic negatives (11)
    run_track_neg("T05", lambda r: r.__setitem__("ap_base_cases_verified", 27), "t05_base_27")
    run_track_neg("T05", lambda r: r.__setitem__("ap_singleton_configs_tested", 2039), "t05_cfg_2039")
    run_track_neg("T05", lambda r: r.__setitem__("ap_singleton_necessary_consistent", 91), "t05_nec_91")
    run_track_neg("T05", lambda r: r.__setitem__("ap_singleton_full_covers", 1), "t05_full_1")
    run_track_neg("T05", lambda r: r.__setitem__("q17_covers_verified", 223), "t05_cov_223")
    run_track_neg("T05", lambda r: r.__setitem__("strict_drop_below_fixed_lb_orbits", 7), "t05_drop_7")
    run_track_neg("T05", lambda r: r.__setitem__("above_fixed_lb_upper_only_orbits", 2), "t05_up_2")
    run_track_neg("T05", lambda r: r.__setitem__("ap_two_residue_configs_tested", 15563), "t05_2r_cfg")
    run_track_neg("T05", lambda r: r.__setitem__("ap_two_residue_necessary_consistent", 1101), "t05_2r_nec")
    run_track_neg("T05", lambda r: r.__setitem__("ap_two_residue_full_covers", 17), "t05_2r_full")
    run_track_neg("T05", lambda r: r.__setitem__("b1_b5_all_open", False), "t05_b1_b5_closed")

    # 8) T06 semantic negatives (10)
    run_track_neg("T06", lambda r: r.__setitem__("repo_head", "0" * 40), "t06_head_bad")
    run_track_neg("T06", lambda r: r["counts"].__setitem__("t03_survivors", 1), "t06_surv_1")
    run_track_neg("T06", lambda r: r["counts"].__setitem__("t03_distinct_primes", 91), "t06_primes_91")
    run_track_neg("T06", lambda r: r["counts"].__setitem__("t03_cert_nodes", 116), "t06_nodes_116")
    run_track_neg("T06", lambda r: r["counts"].__setitem__("t04_exhaustive_keys", 74), "t06_keys_74")
    run_track_neg("T06", lambda r: r["counts"].__setitem__("t04_generic_rank2_shapes", 3), "t06_rank2_3")
    run_track_neg("T06", lambda r: r["counts"].__setitem__("t04_max_cubic_resultant_bits", 76), "t06_bits_76")
    run_track_neg("T06", lambda r: r["counts"].__setitem__("rank3_generically_eliminated", 61), "t06_r3_61")
    run_track_neg("T06", lambda r: r["counts"].__setitem__("rank3_generic_survivors", 0), "t06_r3_surv_0")
    run_track_neg("T06", lambda r: r["integer_cover_witness"].__setitem__("missed_pairs", 1), "t06_missed_1")

    # 9) T07 semantic & governance negatives (12)
    run_track_neg("T07", lambda r: r.__setitem__("default_branch_head", "0" * 40), "t07_def_head_bad")
    run_track_neg("T07", lambda r: r.__setitem__("pr_2_status", "MERGED"), "t07_pr2_merged")
    run_track_neg("T07", lambda r: r.__setitem__("issue_3_status", "CLOSED"), "t07_i3_closed")
    run_track_neg("T07", lambda r: r.__setitem__("issue_4_status", "CLOSED"), "t07_i4_closed")
    run_track_neg("T07", lambda r: r.__setitem__("erdos_203_status", "SOLVED"), "t07_e203_solved")
    run_track_neg("T07", lambda r: r.__setitem__("private_w62_688_accessed", True), "t07_priv_acc")
    run_track_neg("T07", lambda r: r.__setitem__("no_private_queue_published", False), "t07_priv_pub")
    run_track_neg("T07", lambda r: r["s19_exact_closure"].__setitem__("periods_closed", 84), "t07_s19_84")
    run_track_neg("T07", lambda r: r["s19_exact_closure"].__setitem__("known_prime_occurrences", 6044), "t07_s19_6044")
    run_track_neg("T07", lambda r: r["s19_exact_closure"].__setitem__("residual_prime_occurrences", 35), "t07_s19_35")
    run_track_neg("T07", lambda r: r["ge100_census"].__setitem__("known_mass_ge1", 556), "t07_ge100_556")
    run_track_neg("T07", lambda r: r["ge100_census"].__setitem__("prime_occurrences", 49239), "t07_ge100_occ")

    # 10) T08 & T09 semantic negatives (10)
    run_track_neg("T08", lambda r: r.__setitem__("neg_tests_total", 119), "t08_total_119")
    run_track_neg("T08", lambda r: r.__setitem__("neg_tests_rejected", 127), "t08_rej_127")
    run_track_neg("T08", lambda r: r.__setitem__("w81_council_gap_negatives", 4), "t08_w81_gaps_4")
    run_track_neg("T08", lambda r: r.__setitem__("expected_pins", 562), "t08_pins_562")
    run_track_neg("T08", lambda r: r.__setitem__("outer_dispatch_positive_accepted", False), "t08_outer_false")
    run_track_neg("T09", lambda r: r.__setitem__("primes_certified", 89), "t09_primes_89")
    run_track_neg("T09", lambda r: r.__setitem__("pocklington_nodes", 99), "t09_nodes_99")
    run_track_neg("T09", lambda r: r.__setitem__("negative_schema_tests_rejected", 23), "t09_neg_23")
    run_track_neg("T09", lambda r: r["wave81_source_manifest"].__setitem__("verified", 13), "t09_sm_13")
    run_track_neg("T09", lambda r: r["wave81_review_manifest"].__setitem__("mismatches", 1), "t09_rm_mis_1")

    # 11) Outer dispatch & nested repo_head reconciliation negatives (16)
    run_outer_neg(lambda o: o.__setitem__("status", "FAIL"), "outer_status_fail")
    run_outer_neg(lambda o: o.__setitem__("head", "0" * 40), "outer_head_bad")
    run_outer_neg(lambda o: o["unified_gate"].__setitem__("repo_head", "0" * 40), "outer_nested_repo_head_mismatch")
    run_outer_neg(lambda o: o["unified_gate"].pop("repo_head"), "outer_nested_repo_head_missing")
    run_outer_neg(lambda o: o.__setitem__("pins_verified", 576), "outer_pins_576")
    run_outer_neg(lambda o: o.__setitem__("pins_total", 562), "outer_pins_total_562")
    run_outer_neg(lambda o: o.__setitem__("ast_all_0_0_0", False), "outer_ast_false")
    run_outer_neg(lambda o: o.__setitem__("semantic_contracts_enforced", False), "outer_sem_false")
    run_outer_neg(lambda o: o.__setitem__("neg_tests_rejected", 16), "outer_neg_16")
    run_outer_neg(lambda o: o.__setitem__("neg_tests_total", 18), "outer_neg_mismatch")
    run_outer_neg(lambda o: o["unified_gate"].__setitem__("gate_label", "WRONG"), "outer_label_bad")
    run_outer_neg(lambda o: o["unified_gate"].__setitem__("tracks_passed", 8), "outer_tp_8")
    run_outer_neg(lambda o: o["unified_gate"].__setitem__("executed_tracks", ["T01"]), "outer_exec_1")
    run_outer_neg(lambda o: o["unified_gate"]["tracks"].pop("T09"), "outer_missing_t09")
    run_outer_neg(lambda o: o["unified_gate"]["tracks"]["T01"].__setitem__("strata_completely_factored", 0), "outer_nested_t01_gap")
    run_outer_neg(lambda o: o["unified_gate"]["tracks"]["T05"].__setitem__("tie_fixed_lb_orbits", 0), "outer_nested_t05_gap")

    val_ast = gv.validate_ast_invariants(SCRIPT_DIR.joinpath("w82_gate_validator.py"))
    self_ast = gv.validate_ast_invariants(Path(__file__).resolve())
    val_ast_ok = all(v == 0 for v in val_ast.values())
    self_ast_ok = all(v == 0 for v in self_ast.values())

    checks = {
        "positive_controls_9_of_9": positive_ok == 9,
        "outer_dispatch_positive_ok": True,
        "all_negative_mocks_rejected": len(failures) == 0,
        "neg_tests_floor_ge_120": total_neg >= 120,
        "all_5_w81_council_gaps_closed": w81_gap_neg == 5,
        "repo_head_matches_expected": repo_head == gv.EXPECTED_HEAD_DEFAULT,
        "repo_pycache_zero": pycache_count == 0,
        "validator_ast_0_0_0": val_ast_ok,
        "selftest_ast_0_0_0": self_ast_ok,
    }
    status = "PASS" if all(checks.values()) else "FAIL"
    elapsed_ms = (time.monotonic_ns() - t0) // 1000000

    out_obj = {
        "track": "T08",
        "status": status,
        "checks": checks,
        "errors": failures,
        "skipped": [],
        "expected_head": gv.EXPECTED_HEAD_DEFAULT,
        "repo_head_observed": repo_head,
        "expected_pins": gv.DEFAULT_EXPECTED_PINS,
        "positive_controls_accepted": positive_ok,
        "outer_dispatch_positive_accepted": True,
        "neg_tests_total": total_neg,
        "neg_tests_rejected": total_neg - len(failures),
        "w81_council_gap_negatives": w81_gap_neg,
        "repo_pycache_count": pycache_count,
        "validator_ast": val_ast,
        "selftest_ast": self_ast,
        "elapsed_ms": elapsed_ms,
    }
    Path(args.out).write_text(json.dumps(out_obj, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return 0 if status == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
