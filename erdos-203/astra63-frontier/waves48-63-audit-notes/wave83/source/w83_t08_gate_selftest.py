#!/usr/bin/env python3
"""Wave 83 Track T08: Hardened Gate Validator Self-Test (>=150 adversarial negative mocks)."""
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

import w83_gate_validator as gv


def _good_tracks() -> dict:
    pilots = [
        {"L": 10057320, "excluded_strictly_below_1": True, "full_net_upper_bound": "1393033849/1470883050"},
        {"L": 10515600, "excluded_strictly_below_1": True, "full_net_upper_bound": "3578409217/3785616000"},
        {"L": 10932480, "excluded_strictly_below_1": True, "full_net_upper_bound": "5821937/6149520"},
    ]
    b10 = [
        {
            "L": 10467600 + i * 120,
            "gcd_sha256": "a" * 64,
            "matched_pairs": [[7, 13]],
            "excluded_strictly_below_1": True,
            "has_unfactored_residual": False,
            "full_net_upper_bound": "94/100",
        }
        for i in range(10)
    ]
    return {
        "T01": {
            "track": "W83-T01",
            "status": "PASS",
            "checks": {"c1": True, "c2": True},
            "census_sha256": "fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d",
            "public_ge100_total": 557,
            "remaining_after_w82_pilots": 554,
            "remaining_positive_known_margin_count": 306,
            "w82_pilot_reverification": pilots,
            "batch10_results": b10,
            "batch10_summary": {
                "attempted": 10,
                "newly_excluded_strictly_below_1": 10,
                "failed_count": 0,
                "unfactored_residual_count": 0,
                "cumulative_public_ge100_excluded": 13,
                "remaining_open_public_ge100": 544,
            },
        },
        "T02": {
            "track": "W83-T02",
            "status": "PASS",
            "checks": {"c1": True},
            "modular_classification": {
                "17": {"c_only": 60, "d_only": 14, "both": 14, "mandatory_equations": 74, "forcing_rectangles": 16, "coeff_rank": 33, "consistent_nonzero_tilt": False},
                "19": {"c_only": 60, "d_only": 16, "both": 12, "mandatory_equations": 76, "forcing_rectangles": 22, "coeff_rank": 33, "consistent_nonzero_tilt": False},
                "23": {"c_only": 60, "d_only": 16, "both": 12, "mandatory_equations": 76, "forcing_rectangles": 22, "coeff_rank": 33, "consistent_nonzero_tilt": False},
                "29": {"c_only": 60, "d_only": 16, "both": 12, "mandatory_equations": 76, "forcing_rectangles": 22, "coeff_rank": 33, "consistent_nonzero_tilt": False},
            },
            "unimodular_proof": {
                "num_c_only_equations": 60,
                "num_abc_variables": 32,
                "num_unit_pivots": 29,
                "num_residual_rows_nonzero": 0,
                "affine_determinant": -1,
                "direct_29x29_minor_det": 1,
                "d_required_count": 16,
                "total_output_slots_required": 29,
            },
            "sharpness_90": {"instances_verified": 90, "instances_failed": 0, "output_slots_per_instance": 29},
        },
        "T03": {
            "track": "W83-T03",
            "status": "PASS",
            "checks": {"c1": True},
            "inventory": {"distinct_finite_cover_keys": 8},
            "crt_boundary": [{"q1": 17, "q2": 19} for _ in range(6)],
            "prime_label_joint_order_bridge": {"13": {}},
        },
        "T04": {
            "track": "T04",
            "status": "PASS",
            "checks": {"c1": True},
            "strata_completely_factored": 56,
            "bezout_identities_verified": 116,
            "max_bezout_cgcd_bits": 302,
            "max_resultant_gcd_bits": 785,
            "exceptional_proper_primes_total": 201,
            "exceptional_proper_primes_unique": 106,
            "w4_consistent_exceptions_total": 118,
            "w4_consistent_exceptions_q_le_307": 42,
            "w4_consistent_exceptions_q_gt_307": 76,
            "ledgers_explicitly_separated": True,
            "naive_sum_forbidden": True,
            "specialization_78_partition": {
                "total": 78,
                "proven_inconsistent_count": 74,
                "genuine_local_cover_count": 4,
                "undecided_count": 0,
                "proven_inconsistent": [i for i in range(74)],
                "genuine_local_cover": [i for i in range(4)],
            },
            "exceptions_8_partition": {
                "total": 8,
                "proven_inconsistent_count": 4,
                "genuine_local_cover_count": 4,
                "undecided_count": 0,
                "proven_inconsistent": [i for i in range(4)],
                "genuine_local_cover": [i for i in range(4)],
            },
        },
        "T05": {
            "track": "W83_T05",
            "status": "PASS",
            "checks": {"c1": True},
            "m6_bounds": {
                "capacity_table_rows": 6144,
                "q13_fresh_capacity_matches": 128,
                "width_64_models": {"a": {}, "b": {}, "c": {}},
                "width_128_models": {"a": {}, "b": {}, "c": {}},
            },
            "q17_audit": {
                "covers_verified": 224,
                "orbits_verified": 20,
                "strict_drops": 8,
                "tie_fixed_lb_orbits": 9,
                "upper_only": 3,
            },
            "ap_single_residue": {"configs_tested": 2040, "necessary_consistent": 92, "full_covers": 0},
            "ap_two_residue_extension": {"configs_tested": 15564, "necessary_consistent": 1102, "full_covers": 18},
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
            "historical_s19_originals_missing": 85,
            "historical_s18_delta_rows_unresolved": 678,
            "public_ge100_remaining_outside_w82_pilot": 554,
            "s19_exact_closure": {
                "periods_closed": 85,
                "known_prime_occurrences": 6045,
                "residual_prime_occurrences": 36,
                "prime_occurrences": 6081,
            },
            "ge100_census": {
                "total_targets": 557,
                "known_mass_ge1": 557,
                "prime_occurrences": 49240,
                "distinct_prime_order_pairs": 10157,
                "distinct_order_values_e": 9169,
            },
        },
        "T08": {
            "track": "T08",
            "status": "PASS",
            "checks": {"c1": True},
            "neg_tests_total": 152,
            "neg_tests_rejected": 152,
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
            "wave82_source_manifest": {"verified": 14, "mismatches": 0},
            "wave82_review_manifest": {"verified": 71, "total_files_incl_manifest": 72, "mismatches": 0},
        },
    }


def _good_outer(tracks: dict) -> dict:
    total_chk = sum(len(t["checks"]) for t in tracks.values())
    return {
        "status": "PASS",
        "head": gv.EXPECTED_HEAD_DEFAULT,
        "pins_verified": gv.DEFAULT_EXPECTED_PINS,
        "pins_total": gv.DEFAULT_EXPECTED_PINS,
        "ast_all_0_0_0": True,
        "semantic_contracts_enforced": True,
        "neg_tests_rejected": gv.EXPECTED_PREFLIGHT_NEG_TESTS,
        "neg_tests_total": gv.EXPECTED_PREFLIGHT_NEG_TESTS,
        "errors": [],
        "unified_gate": {
            "status": "PASS",
            "gate_label": gv.EXPECTED_GATE_LABEL,
            "repo_head": gv.EXPECTED_HEAD_DEFAULT,
            "executed_tracks": list(gv.EXPECTED_TRACKS),
            "tracks_passed": 9,
            "tracks_total": 9,
            "total_checks_passed": total_chk,
            "errors": [],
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
    parser = argparse.ArgumentParser(description="Wave 83 Track T08 Gate Self-Test")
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

    # 1) Five Wave 81 Council report-consistency gaps
    run_track_neg("T04", lambda r: r.__setitem__("strata_completely_factored", 0), "w81_gap_1_strata_0", True)
    run_track_neg("T04", lambda r: r.__setitem__("bezout_identities_verified", 0), "w81_gap_2_bezout_0", True)
    run_track_neg("T04", lambda r: r.__setitem__("w4_consistent_exceptions_total", 0), "w81_gap_3_exc_0", True)
    run_track_neg("T04", lambda r: r.__setitem__("exceptional_proper_primes_total", 0), "w81_gap_4_primes_0", True)
    run_track_neg("T05", lambda r: r["q17_audit"].__setitem__("tie_fixed_lb_orbits", 0), "w81_gap_5_tie_0", True)

    # 2) Structural & raw parsing negatives (25)
    good_t01_txt = json.dumps(tracks["T01"])
    run_raw_neg("T01", 1, good_t01_txt, "", "raw_rc_1")
    run_raw_neg("T01", 2, good_t01_txt, "", "raw_rc_2")
    run_raw_neg("T01", True, good_t01_txt, "", "raw_rc_bool")
    run_raw_neg("T01", 0, "", "", "raw_empty")
    run_raw_neg("T01", 0, "  \n", "", "raw_ws")
    run_raw_neg("T01", 0, "bad-json", "", "raw_bad_json")
    run_raw_neg("T01", 0, "[]", "", "raw_list")
    run_raw_neg("T01", 0, '{"a":1,"a":2}', "", "raw_dup_keys")
    run_raw_neg("T01", 0, '{"status":"PASS","x":NaN}', "", "raw_nan")
    run_raw_neg("T01", 0, '{"status":"PASS","x":Infinity}', "", "raw_inf")
    run_raw_neg("T01", 0, good_t01_txt, "stderr noise", "raw_stderr")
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
    run_track_neg("T01", lambda r: r["checks"].__setitem__("c1", "True"), "struct_check_str")
    run_track_neg("T01", lambda r: r["checks"].__setitem__("", True), "struct_check_empty_key")
    run_track_neg("T01", lambda r: r.__setitem__("errors", ["err"]), "struct_errors_nonempty")
    run_track_neg("T01", lambda r: r.__setitem__("skipped", ["x"]), "struct_skipped_nonempty")

    # 3) T01 GE100 Batch-10 detail-level negatives (22)
    run_track_neg("T01", lambda r: r.__setitem__("census_sha256", "0" * 64), "t01_sha_bad")
    run_track_neg("T01", lambda r: r.__setitem__("public_ge100_total", 556), "t01_tot_556")
    run_track_neg("T01", lambda r: r.__setitem__("remaining_after_w82_pilots", 553), "t01_rem_553")
    run_track_neg("T01", lambda r: r.__setitem__("remaining_positive_known_margin_count", 305), "t01_pos_305")
    run_track_neg("T01", lambda r: r["w82_pilot_reverification"].pop(), "t01_pilots_len_2")
    run_track_neg("T01", lambda r: r["w82_pilot_reverification"].__setitem__(0, {}), "t01_pilot_empty_dict")
    run_track_neg("T01", lambda r: r["w82_pilot_reverification"][0].__setitem__("excluded_strictly_below_1", False), "t01_pilot_excl_false")
    run_track_neg("T01", lambda r: r["w82_pilot_reverification"][0].__setitem__("full_net_upper_bound", "101/100"), "t01_pilot_ge_1")
    run_track_neg("T01", lambda r: r["w82_pilot_reverification"][0].__setitem__("L", 999), "t01_pilot_wrong_L")
    run_track_neg("T01", lambda r: r["batch10_results"].pop(), "t01_b10_len_9")
    run_track_neg("T01", lambda r: r["batch10_results"].__setitem__(0, {}), "t01_b10_empty_dict")
    run_track_neg("T01", lambda r: r["batch10_results"][0].__setitem__("L", 10057320), "t01_b10_collides_pilot")
    run_track_neg("T01", lambda r: r["batch10_results"][1].__setitem__("L", r["batch10_results"][0]["L"]), "t01_b10_dup_L")
    run_track_neg("T01", lambda r: r["batch10_results"][0].__setitem__("gcd_sha256", "short"), "t01_b10_bad_sha")
    run_track_neg("T01", lambda r: r["batch10_results"][0].__setitem__("matched_pairs", []), "t01_b10_empty_pairs")
    run_track_neg("T01", lambda r: r["batch10_results"][0].__setitem__("excluded_strictly_below_1", False), "t01_b10_excl_false")
    run_track_neg("T01", lambda r: r["batch10_results"][0].__setitem__("has_unfactored_residual", True), "t01_b10_unfactored")
    run_track_neg("T01", lambda r: r["batch10_results"][0].__setitem__("full_net_upper_bound", "1/1"), "t01_b10_net_1")
    run_track_neg("T01", lambda r: r["batch10_summary"].__setitem__("attempted", 9), "t01_bsum_9")
    run_track_neg("T01", lambda r: r["batch10_summary"].__setitem__("newly_excluded_strictly_below_1", 9), "t01_bsum_new_9")
    run_track_neg("T01", lambda r: r["batch10_summary"].__setitem__("cumulative_public_ge100_excluded", 12), "t01_bsum_cum_12")
    run_track_neg("T01", lambda r: r["batch10_summary"].__setitem__("remaining_open_public_ge100", 545), "t01_bsum_rem_545")

    # 4) T02 q=17 wrap fix & unimodular proof negatives (18)
    run_track_neg("T02", lambda r: r["modular_classification"]["17"].__setitem__("d_only", 16), "t02_q17_donly_16_reg")
    run_track_neg("T02", lambda r: r["modular_classification"]["17"].__setitem__("both", 12), "t02_q17_both_12_reg")
    run_track_neg("T02", lambda r: r["modular_classification"]["17"].__setitem__("mandatory_equations", 76), "t02_q17_eqs_76_reg")
    run_track_neg("T02", lambda r: r["modular_classification"]["17"].__setitem__("forcing_rectangles", 22), "t02_q17_rect_22_reg")
    run_track_neg("T02", lambda r: r["modular_classification"]["17"].__setitem__("consistent_nonzero_tilt", True), "t02_q17_cons_true")
    run_track_neg("T02", lambda r: r["modular_classification"]["19"].__setitem__("mandatory_equations", 74), "t02_q19_eqs_74")
    run_track_neg("T02", lambda r: r["modular_classification"]["19"].__setitem__("forcing_rectangles", 16), "t02_q19_rect_16")
    run_track_neg("T02", lambda r: r["modular_classification"]["23"].__setitem__("d_only", 14), "t02_q23_donly_14")
    run_track_neg("T02", lambda r: r["modular_classification"]["29"].__setitem__("both", 14), "t02_q29_both_14")
    run_track_neg("T02", lambda r: r["unimodular_proof"].__setitem__("num_unit_pivots", 28), "t02_up_piv_28")
    run_track_neg("T02", lambda r: r["unimodular_proof"].__setitem__("num_residual_rows_nonzero", 1), "t02_up_res_1")
    run_track_neg("T02", lambda r: r["unimodular_proof"].__setitem__("affine_determinant", 1), "t02_up_aff_1")
    run_track_neg("T02", lambda r: r["unimodular_proof"].__setitem__("direct_29x29_minor_det", 0), "t02_up_det_0")
    run_track_neg("T02", lambda r: r["unimodular_proof"].__setitem__("d_required_count", 15), "t02_up_d_15")
    run_track_neg("T02", lambda r: r["unimodular_proof"].__setitem__("total_output_slots_required", 28), "t02_up_out_28")
    run_track_neg("T02", lambda r: r["sharpness_90"].__setitem__("instances_verified", 89), "t02_s90_89")
    run_track_neg("T02", lambda r: r["sharpness_90"].__setitem__("instances_failed", 1), "t02_s90_fail_1")
    run_track_neg("T02", lambda r: r["sharpness_90"].__setitem__("output_slots_per_instance", 28), "t02_s90_28")

    # 5) T03 & T04 detail negatives (20)
    run_track_neg("T03", lambda r: r["inventory"].__setitem__("distinct_finite_cover_keys", 7), "t03_inv_7")
    run_track_neg("T03", lambda r: r["crt_boundary"].pop(), "t03_crt_len_5")
    run_track_neg("T03", lambda r: r["crt_boundary"].__setitem__(0, {}), "t03_crt_empty_row")
    run_track_neg("T03", lambda r: r.__setitem__("prime_label_joint_order_bridge", {}), "t03_pb_empty")
    run_track_neg("T04", lambda r: r.__setitem__("strata_completely_factored", 55), "t04_strata_55")
    run_track_neg("T04", lambda r: r.__setitem__("max_bezout_cgcd_bits", 785), "t04_cgcd_785")
    run_track_neg("T04", lambda r: r.__setitem__("w4_consistent_exceptions_q_le_307", 41), "t04_qle_41")
    run_track_neg("T04", lambda r: r.__setitem__("ledgers_explicitly_separated", False), "t04_sep_false")
    run_track_neg("T04", lambda r: r.__setitem__("naive_sum_forbidden", False), "t04_naive_false")
    run_track_neg("T04", lambda r: r["specialization_78_partition"].__setitem__("total", 77), "t04_p78_77")
    run_track_neg("T04", lambda r: r["specialization_78_partition"].__setitem__("genuine_local_cover_count", 2), "t04_p78_gc_2")
    run_track_neg("T04", lambda r: r["specialization_78_partition"].__setitem__("undecided_count", 2), "t04_p78_und_2")
    run_track_neg("T04", lambda r: r["specialization_78_partition"]["genuine_local_cover"].pop(), "t04_p78_cov_list_3")
    run_track_neg("T04", lambda r: r["specialization_78_partition"]["proven_inconsistent"].pop(), "t04_p78_elim_list_73")
    run_track_neg("T04", lambda r: r["exceptions_8_partition"].__setitem__("total", 7), "t04_p8_7")
    run_track_neg("T04", lambda r: r["exceptions_8_partition"].__setitem__("undecided_count", 1), "t04_p8_und_1")
    run_track_neg("T04", lambda r: r["exceptions_8_partition"]["genuine_local_cover"].pop(), "t04_p8_cov_list_3")
    run_track_neg("T04", lambda r: r["exceptions_8_partition"]["proven_inconsistent"].pop(), "t04_p8_elim_list_3")
    run_track_neg("T04", lambda r: r.__setitem__("exceptional_proper_primes_unique", 105), "t04_uniq_105")
    run_track_neg("T04", lambda r: r.__setitem__("w4_consistent_exceptions_q_gt_307", 75), "t04_qgt_75")

    # 6) T05 & T06 negatives (18)
    run_track_neg("T05", lambda r: r["m6_bounds"].__setitem__("capacity_table_rows", 6143), "t05_cap_6143")
    run_track_neg("T05", lambda r: r["m6_bounds"].__setitem__("q13_fresh_capacity_matches", 127), "t05_q13_127")
    run_track_neg("T05", lambda r: r["m6_bounds"]["width_64_models"].pop("a"), "t05_w64_short")
    run_track_neg("T05", lambda r: r["m6_bounds"]["width_128_models"].pop("a"), "t05_w128_short")
    run_track_neg("T05", lambda r: r["q17_audit"].__setitem__("strict_drops", 7), "t05_drop_7")
    run_track_neg("T05", lambda r: r["q17_audit"].__setitem__("upper_only", 2), "t05_up_2")
    run_track_neg("T05", lambda r: r["ap_single_residue"].__setitem__("configs_tested", 2039), "t05_ap1_2039")
    run_track_neg("T05", lambda r: r["ap_two_residue_extension"].__setitem__("full_covers", 17), "t05_ap2_17")
    run_track_neg("T05", lambda r: r.__setitem__("b1_b5_all_open", False), "t05_b1_b5_false")
    run_track_neg("T06", lambda r: r.__setitem__("repo_head", "0" * 40), "t06_head_bad")
    run_track_neg("T06", lambda r: r["counts"].__setitem__("t03_survivors", 1), "t06_surv_1")
    run_track_neg("T06", lambda r: r["counts"].__setitem__("t03_distinct_primes", 91), "t06_primes_91")
    run_track_neg("T06", lambda r: r["counts"].__setitem__("t03_cert_nodes", 116), "t06_nodes_116")
    run_track_neg("T06", lambda r: r["counts"].__setitem__("t04_exhaustive_keys", 74), "t06_keys_74")
    run_track_neg("T06", lambda r: r["counts"].__setitem__("t04_generic_rank2_shapes", 3), "t06_r2_3")
    run_track_neg("T06", lambda r: r["counts"].__setitem__("rank3_generically_eliminated", 61), "t06_r3_61")
    run_track_neg("T06", lambda r: r["counts"].__setitem__("rank3_generic_survivors", 0), "t06_r3_0")
    run_track_neg("T06", lambda r: r["integer_cover_witness"].__setitem__("missed_pairs", 1), "t06_missed_1")

    # 7) T07, T08, T09 negatives (24)
    run_track_neg("T07", lambda r: r.__setitem__("default_branch_head", "0" * 40), "t07_def_head")
    run_track_neg("T07", lambda r: r.__setitem__("pr_2_status", "MERGED"), "t07_pr2_merged")
    run_track_neg("T07", lambda r: r.__setitem__("issue_3_status", "CLOSED"), "t07_i3_closed")
    run_track_neg("T07", lambda r: r.__setitem__("issue_4_status", "CLOSED"), "t07_i4_closed")
    run_track_neg("T07", lambda r: r.__setitem__("erdos_203_status", "SOLVED"), "t07_e203_solved")
    run_track_neg("T07", lambda r: r.__setitem__("private_w62_688_accessed", True), "t07_priv_true")
    run_track_neg("T07", lambda r: r.__setitem__("no_private_queue_published", False), "t07_nopriv_false")
    run_track_neg("T07", lambda r: r.__setitem__("historical_s19_originals_missing", 0), "t07_hist_s19_0")
    run_track_neg("T07", lambda r: r.__setitem__("historical_s18_delta_rows_unresolved", 0), "t07_hist_s18_0")
    run_track_neg("T07", lambda r: r.__setitem__("public_ge100_remaining_outside_w82_pilot", 553), "t07_rem_553")
    run_track_neg("T07", lambda r: r["s19_exact_closure"].__setitem__("known_prime_occurrences", 6044), "t07_s19_6044")
    run_track_neg("T07", lambda r: r["ge100_census"].__setitem__("distinct_prime_order_pairs", 10156), "t07_pairs_10156")
    run_track_neg("T07", lambda r: r["ge100_census"].__setitem__("distinct_order_values_e", 10157), "t07_orders_conflated")
    run_track_neg("T08", lambda r: r.__setitem__("neg_tests_total", 144), "t08_tot_144")
    run_track_neg("T08", lambda r: r.__setitem__("neg_tests_rejected", 151), "t08_rej_151")
    run_track_neg("T08", lambda r: r.__setitem__("w81_council_gap_negatives", 4), "t08_gaps_4")
    run_track_neg("T08", lambda r: r.__setitem__("expected_pins", 577), "t08_pins_577")
    run_track_neg("T08", lambda r: r.__setitem__("outer_dispatch_positive_accepted", False), "t08_outer_false")
    run_track_neg("T09", lambda r: r.__setitem__("repo_head", "0" * 40), "t09_head_bad")
    run_track_neg("T09", lambda r: r.__setitem__("primes_certified", 89), "t09_primes_89")
    run_track_neg("T09", lambda r: r.__setitem__("pocklington_nodes", 99), "t09_nodes_99")
    run_track_neg("T09", lambda r: r.__setitem__("negative_schema_tests_rejected", 23), "t09_neg_23")
    run_track_neg("T09", lambda r: r["wave82_source_manifest"].__setitem__("verified", 13), "t09_sm_13")
    run_track_neg("T09", lambda r: r["wave82_review_manifest"].__setitem__("verified", 70), "t09_rm_70")

    # 8) Outer dispatch negatives including GATE_REVIEW.md fixes (20)
    run_outer_neg(lambda o: o.__setitem__("status", "FAIL"), "outer_status_fail")
    run_outer_neg(lambda o: o.__setitem__("head", "0" * 40), "outer_head_bad")
    run_outer_neg(lambda o: o["unified_gate"].__setitem__("repo_head", "0" * 40), "outer_nested_head_mismatch")
    run_outer_neg(lambda o: o["unified_gate"].pop("repo_head"), "outer_nested_head_missing")
    run_outer_neg(lambda o: o["unified_gate"].__setitem__("errors", ["err"]), "outer_ug_errors_nonempty")
    run_outer_neg(lambda o: o["unified_gate"].pop("errors"), "outer_ug_errors_missing")
    run_outer_neg(lambda o: o.__setitem__("errors", ["err"]), "outer_errors_nonempty")
    run_outer_neg(lambda o: o["unified_gate"].__setitem__("total_checks_passed", 999), "outer_checks_sum_wrong")
    run_outer_neg(lambda o: o["unified_gate"].pop("total_checks_passed"), "outer_checks_sum_missing")
    run_outer_neg(lambda o: o["unified_gate"].__setitem__("total_checks_passed", True), "outer_checks_sum_bool")
    run_outer_neg(lambda o: o.__setitem__("pins_verified", 663), "outer_pins_663")
    run_outer_neg(lambda o: o.__setitem__("pins_total", 577), "outer_pins_total_577")
    run_outer_neg(lambda o: o.__setitem__("ast_all_0_0_0", False), "outer_ast_false")
    run_outer_neg(lambda o: o.__setitem__("semantic_contracts_enforced", False), "outer_sem_false")
    run_outer_neg(lambda o: o.__setitem__("neg_tests_rejected", 16), "outer_neg_16")
    run_outer_neg(lambda o: o["unified_gate"].__setitem__("gate_label", "WRONG"), "outer_label_bad")
    run_outer_neg(lambda o: o["unified_gate"].__setitem__("tracks_passed", 8), "outer_tp_8")
    run_outer_neg(lambda o: o["unified_gate"]["tracks"].pop("T09"), "outer_missing_t09")
    run_outer_neg(lambda o: o["unified_gate"]["tracks"]["T01"]["batch10_results"].__setitem__(0, {}), "outer_nested_t01_empty")
    run_outer_neg(lambda o: o["unified_gate"]["tracks"]["T02"]["modular_classification"]["17"].__setitem__("mandatory_equations", 76), "outer_nested_t02_q17_76")

    val_ast = gv.validate_ast_invariants(SCRIPT_DIR.joinpath("w83_gate_validator.py"))
    self_ast = gv.validate_ast_invariants(Path(__file__).resolve())
    val_ast_ok = all(v == 0 for v in val_ast.values())
    self_ast_ok = all(v == 0 for v in self_ast.values())

    checks = {
        "positive_controls_9_of_9": positive_ok == 9,
        "outer_dispatch_positive_ok": True,
        "all_negative_mocks_rejected": len(failures) == 0,
        "neg_tests_floor_ge_145": total_neg >= 145,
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
