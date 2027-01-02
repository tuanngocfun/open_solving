#!/usr/bin/env python3
"""Wave 84 Track T08: Hardened Gate Validator Self-Test (AST 0/0/0, 162 neg mocks)."""
from __future__ import annotations

import argparse
import copy
import json
import subprocess
import sys
import time
from pathlib import Path

import w84_gate_validator as gv


def _build_valid_tracks(expected_head: str, expected_pins: int) -> dict:
    prior_13 = [
        {
            "id": 10000000 + i,
            "excluded": True,
            "exact_bound": "9/10",
            "conservative_ap_bound": "9/10",
        }
        for i in range(13)
    ]
    batch_10 = [
        {
            "id": bid,
            "excluded": True,
            "residual_status": "trivial_one",
            "exact_bound": "9/10",
            "conservative_ap_bound": "9/10",
        }
        for bid in gv.EXPECTED_W84_BATCH10_IDS
    ]
    t01 = {
        "status": "PASS",
        "track": "T01",
        "errors": [],
        "skipped": [],
        "checks": {"c1": True, "c2": True},
        "public_ge100_total": 557,
        "census_sha256": "fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d",
        "prior_13_reverification": prior_13,
        "w84_batch10_results": batch_10,
        "w84_batch10_summary": {
            "attempted": 10,
            "newly_excluded_count": 10,
            "excluded_under_pure_ap_cap": 10,
            "cumulative_public_ge100_excluded": 23,
            "remaining_open_public_ge100": 534,
            "uncertified_ap_capped_count": 0,
        },
        "max_weight_matching_screen_248": {
            "screened_count": 248,
            "flipped_to_positive_known_margin": 2,
            "flipped_targets": [{"id": 10805760}, {"id": 10783080}],
        },
        "governance": {"pr_2": "HOLD", "erdos_203_status": "OPEN"},
    }
    k1000_dirs = {
        "17": {"0": {"minimum_prime_count": 8968}, "inf": {"minimum_prime_count": 5967}, "1": {"minimum_prime_count": 12996}, "-1": {"minimum_prime_count": 3995}},
        "19": {"0": {"minimum_prime_count": 10985}, "inf": {"minimum_prime_count": 7963}, "1": {"minimum_prime_count": 12999}, "-1": {"minimum_prime_count": 3994}},
        "23": {"0": {"minimum_prime_count": 15009}, "inf": {"minimum_prime_count": 12005}, "1": {"minimum_prime_count": 12994}, "-1": {"minimum_prime_count": 3982}},
        "29": {"0": {"minimum_prime_count": 21011}, "inf": {"minimum_prime_count": 17998}, "1": {"minimum_prime_count": 12995}, "-1": {"minimum_prime_count": 3981}},
    }
    t02 = {
        "status": "PASS",
        "track": "T02",
        "errors": [],
        "skipped": [],
        "checks": {"c1": True},
        "cutoff_k500": {q: {"minimum_prime_count": v} for q, v in gv.EXPECTED_K500_TOTALS.items()},
        "cutoff_k1000": {
            q: {"minimum_prime_count": v, "directions": k1000_dirs[q]}
            for q, v in gv.EXPECTED_K1000_TOTALS.items()
        },
        "marginal_gain_k1000_over_k500": {
            q: {"total_gain": v} for q, v in gv.EXPECTED_K1000_GAINS.items()
        },
        "nondiv_uniform_fiber_law": {
            "by_q": {q: {"attenuation_factor_q": int(q)} for q in ("17", "19", "23", "29")}
        },
    }
    t03 = {
        "status": "PASS",
        "track": "T03",
        "errors": [],
        "skipped": [],
        "checks": {"c1": True},
        "elapsed_ms": 350,
        "part_a_local_lifting_regression": {
            "modular_classification": {
                "17": {"c_only": 60, "d_only": 14, "both": 14, "mandatory_equations": 74, "forcing_rectangles": 16},
                "19": {"mandatory_equations": 76, "forcing_rectangles": 22},
                "23": {"mandatory_equations": 76, "forcing_rectangles": 22},
                "29": {"mandatory_equations": 76, "forcing_rectangles": 22},
            },
            "multiplicity_22_corollary": {"necessary_minimum_output_slots": 22, "attainment_claimed": False},
        },
        "part_b_two_moduli_crt_census": {
            "pairs": {
                "13,17": {"primes_with_q1q2_div_ep": 88},
                "17,19": {"primes_with_q1q2_div_ep": 57},
                "17,23": {"primes_with_q1q2_div_ep": 44},
                "19,23": {"primes_with_q1q2_div_ep": 44},
            }
        },
    }
    t04 = {
        "status": "PASS",
        "track": "T04",
        "errors": [],
        "skipped": [],
        "checks": {"c1": True},
        "ap_all_large_prime": {
            "active_configurations": 1016,
            "contradictions": 1012,
            "cover_families": 4,
            "cover_samples_verified": 240,
        },
        "q17_membership": {
            "covers": 224,
            "cert_terms": 4330,
            "mandatory_c_only_verified": 4330,
            "bad_count": 0,
        },
        "w83_t05_regression": {"w83_t05_status": "PASS", "w128_K_min": {"council_multi_atom_cofactor": 2136, "deficit_at_2135": "38921423/13676562900"}},
    }
    t05 = {
        "status": "PASS",
        "track": "T05",
        "errors": [],
        "skipped": [],
        "checks": {"c1": True},
        "w4_bezout": {
            "strata_completely_factored": 56,
            "bezout_identities_verified": 116,
            "max_resultant_gcd_bits": 785,
            "max_bezout_cgcd_bits": 302,
        },
        "ledgers_separated": {
            "specialization_78_partition": {"proven_inconsistent_count": 74, "genuine_local_cover_count": 4, "undecided_count": 0},
            "exceptions_8_partition": {"proven_inconsistent_count": 4, "genuine_local_cover_count": 4, "undecided_count": 0},
        },
    }
    t06 = {
        "status": "PASS",
        "track": "T06",
        "errors": [],
        "skipped": [],
        "checks": {"c1": True},
        "s19_exact_closure": {"periods_closed": 85, "distinct_primes": 2633},
        "ge100_census": {
            "rows_verified": 557,
            "total_occurrences": 49240,
            "distinct_prime_order_pairs": 10157,
            "distinct_order_values_e": 9169,
        },
        "historical_provenance_separated": {
            "historical_s19_originals_missing": 85,
            "historical_s18_delta_rows_unresolved": 678,
        },
        "git_private_queue_scan": {"private_queue_hits": 0},
        "wave83_source_manifest": {"verified": 14},
        "wave83_review_manifest": {"verified": 86},
    }
    t07 = {
        "status": "PASS",
        "track": "T07",
        "errors": [],
        "skipped": [],
        "checks": {"c1": True},
        "cert_schema": {
            "primes_certified": 90,
            "pocklington_nodes": 100,
            "negative_schema_tests_rejected": 24,
        },
        "governance": {
            "pr_2": "HOLD",
            "issue_3": "OPEN",
            "issue_4": "OPEN",
            "erdos_203": "OPEN",
            "default_branch_head": gv.DEFAULT_BRANCH_HEAD,
            "pr_2_head": expected_head,
            "private_w62_688_accessed": False,
        },
    }
    t08 = {
        "status": "PASS",
        "track": "T08",
        "errors": [],
        "skipped": [],
        "checks": {"c1": True},
        "expected_head": expected_head,
        "repo_head_observed": expected_head,
        "expected_pins": expected_pins,
        "positive_controls_accepted": 9,
        "outer_dispatch_positive_accepted": True,
        "repo_pycache_count": 0,
        "neg_tests_total": 162,
        "neg_tests_rejected": 162,
    }
    t09 = {
        "status": "PASS",
        "track": "T09",
        "errors": [],
        "skipped": [],
        "checks": {"c1": True},
        "repo_head": expected_head,
        "expected_pins": expected_pins,
        "repo_pycache_count": 0,
        "w84_scripts_audited": 11,
        "all_w84_scripts_ast_0_0_0": True,
        "ge100_public_total": 557,
        "ge100_cumulative_excluded": 23,
        "ge100_remaining_open": 534,
    }
    return {
        "T01": t01,
        "T02": t02,
        "T03": t03,
        "T04": t04,
        "T05": t05,
        "T06": t06,
        "T07": t07,
        "T08": t08,
        "T09": t09,
    }


def _build_valid_outer(tracks: dict, expected_head: str, expected_pins: int) -> dict:
    total_checks = sum(len(r["checks"]) for r in tracks.values())
    return {
        "status": "PASS",
        "head": expected_head,
        "pins_verified": expected_pins,
        "pins_total": expected_pins,
        "ast_all_0_0_0": True,
        "semantic_contracts_enforced": True,
        "neg_tests_total": gv.EXPECTED_PREFLIGHT_NEG_TESTS,
        "neg_tests_rejected": gv.EXPECTED_PREFLIGHT_NEG_TESTS,
        "errors": [],
        "unified_gate": {
            "status": "PASS",
            "gate_label": gv.EXPECTED_GATE_LABEL,
            "repo_head": expected_head,
            "executed_tracks": list(gv.EXPECTED_TRACKS),
            "tracks_passed": 9,
            "tracks_total": 9,
            "total_checks_passed": total_checks,
            "errors": [],
            "tracks": copy.deepcopy(tracks),
        },
    }


def run_selftest(repo: Path, expected_head: str, expected_pins: int) -> dict:
    t0 = time.monotonic_ns()
    head_proc = subprocess.run(
        ["git", "-C", str(repo), "rev-parse", "HEAD"],
        capture_output=True,
        text=True,
    )
    obs_head = head_proc.stdout.strip()
    pycache_count = sum(1 for _ in repo.rglob("__pycache__"))

    base_tracks = _build_valid_tracks(expected_head, expected_pins)
    pos_ok = 0
    for tid in gv.EXPECTED_TRACKS:
        gv.validate_track_record(
            tid,
            copy.deepcopy(base_tracks[tid]),
            expected_head=expected_head,
            expected_pins=expected_pins,
        )
        pos_ok += 1

    base_outer = _build_valid_outer(base_tracks, expected_head, expected_pins)
    gv.validate_outer_dispatch_result(copy.deepcopy(base_outer), expected_head, expected_pins)
    outer_pos_ok = True

    neg_total = 0
    neg_rejected = 0
    unrejected = []

    def test_track_neg(tid: str, label: str, mut_fn) -> None:
        nonlocal neg_total, neg_rejected
        neg_total += 1
        rec = copy.deepcopy(base_tracks[tid])
        mut_fn(rec)
        try:
            gv.validate_track_record(tid, rec, expected_head=expected_head, expected_pins=expected_pins)
        except gv.GateValidationError:
            neg_rejected += 1
            return
        unrejected.append(f"{tid}:{label}")

    def test_outer_neg(label: str, mut_fn) -> None:
        nonlocal neg_total, neg_rejected
        neg_total += 1
        obj = copy.deepcopy(base_outer)
        mut_fn(obj)
        try:
            gv.validate_outer_dispatch_result(obj, expected_head, expected_pins)
        except gv.GateValidationError:
            neg_rejected += 1
            return
        unrejected.append(f"outer:{label}")

    # Generic envelope mutations across all 9 tracks (9 * 7 = 63 mocks)
    for tid in gv.EXPECTED_TRACKS:
        test_track_neg(tid, "status_fail", lambda r: r.__setitem__("status", "FAIL"))
        test_track_neg(tid, "wrong_track", lambda r: r.__setitem__("track", "T99"))
        test_track_neg(tid, "nonempty_errors", lambda r: r.__setitem__("errors", ["boom"]))
        test_track_neg(tid, "nonempty_skipped", lambda r: r.__setitem__("skipped", ["x"]))
        test_track_neg(tid, "empty_checks", lambda r: r.__setitem__("checks", {}))
        test_track_neg(tid, "false_check", lambda r: r["checks"].__setitem__("c1", False))
        test_track_neg(tid, "nonbool_check", lambda r: r["checks"].__setitem__("c1", 1))

    # T01 semantic & fail-closed mocks (22 mocks)
    test_track_neg("T01", "total_556", lambda r: r.__setitem__("public_ge100_total", 556))
    test_track_neg("T01", "bad_census_sha", lambda r: r.__setitem__("census_sha256", "0" * 64))
    test_track_neg("T01", "prior_short", lambda r: r["prior_13_reverification"].pop())
    test_track_neg("T01", "prior_dup_id", lambda r: r["prior_13_reverification"][1].__setitem__("id", r["prior_13_reverification"][0]["id"]))
    test_track_neg("T01", "prior_not_excl", lambda r: r["prior_13_reverification"][0].__setitem__("excluded", False))
    test_track_neg("T01", "prior_bound_ge1", lambda r: r["prior_13_reverification"][0].__setitem__("exact_bound", "10/10"))
    test_track_neg("T01", "prior_ap_ge1", lambda r: r["prior_13_reverification"][0].__setitem__("conservative_ap_bound", "11/10"))
    test_track_neg("T01", "batch_short", lambda r: r["w84_batch10_results"].pop())
    test_track_neg("T01", "batch_overlap_prior", lambda r: r["w84_batch10_results"][0].__setitem__("id", r["prior_13_reverification"][0]["id"]))
    test_track_neg("T01", "batch_wrong_id", lambda r: r["w84_batch10_results"][0].__setitem__("id", 99999999))
    test_track_neg("T01", "batch_not_excl", lambda r: r["w84_batch10_results"][0].__setitem__("excluded", False))
    test_track_neg("T01", "batch_bad_rstat", lambda r: r["w84_batch10_results"][0].__setitem__("residual_status", "probable_prime_mr"))
    test_track_neg("T01", "batch_ap_bad_str", lambda r: r["w84_batch10_results"][0].__setitem__("conservative_ap_bound", "0.95"))
    test_track_neg("T01", "batch_exact_ge1", lambda r: r["w84_batch10_results"][0].__setitem__("exact_bound", "100/99"))
    test_track_neg("T01", "summ_cum_22", lambda r: r["w84_batch10_summary"].__setitem__("cumulative_public_ge100_excluded", 22))
    test_track_neg("T01", "summ_open_535", lambda r: r["w84_batch10_summary"].__setitem__("remaining_open_public_ge100", 535))
    test_track_neg("T01", "summ_uncert_1", lambda r: r["w84_batch10_summary"].__setitem__("uncertified_ap_capped_count", 1))
    test_track_neg("T01", "summ_ap_cap_9", lambda r: r["w84_batch10_summary"].__setitem__("excluded_under_pure_ap_cap", 9))
    test_track_neg("T01", "mw_screen_247", lambda r: r["max_weight_matching_screen_248"].__setitem__("screened_count", 247))
    test_track_neg("T01", "mw_flip_1", lambda r: r["max_weight_matching_screen_248"].__setitem__("flipped_to_positive_known_margin", 1))
    test_track_neg("T01", "gov_pr2_merge", lambda r: r["governance"].__setitem__("pr_2", "MERGE"))
    test_track_neg("T01", "gov_erdos_solved", lambda r: r["governance"].__setitem__("erdos_203_status", "SOLVED"))

    # T02 arithmetic bridge mocks (12 mocks)
    for q in ("17", "19", "23", "29"):
        test_track_neg("T02", f"k500_bad_{q}", lambda r, qq=q: r["cutoff_k500"][qq].__setitem__("minimum_prime_count", 1))
        test_track_neg("T02", f"k1000_bad_{q}", lambda r, qq=q: r["cutoff_k1000"][qq].__setitem__("minimum_prime_count", 1))
        test_track_neg("T02", f"dir_sum_bad_{q}", lambda r, qq=q: r["cutoff_k1000"][qq]["directions"]["0"].__setitem__("minimum_prime_count", 1))

    # T03 lifting & CRT mocks (11 mocks)
    test_track_neg("T03", "legacy_runtime_seconds", lambda r: r.__setitem__("runtime_seconds", 123))
    test_track_neg("T03", "q17_eq_76", lambda r: r["part_a_local_lifting_regression"]["modular_classification"]["17"].__setitem__("mandatory_equations", 76))
    test_track_neg("T03", "q17_rect_22", lambda r: r["part_a_local_lifting_regression"]["modular_classification"]["17"].__setitem__("forcing_rectangles", 22))
    test_track_neg("T03", "q17_d_only_16", lambda r: r["part_a_local_lifting_regression"]["modular_classification"]["17"].__setitem__("d_only", 16))
    test_track_neg("T03", "q19_eq_74", lambda r: r["part_a_local_lifting_regression"]["modular_classification"]["19"].__setitem__("mandatory_equations", 74))
    test_track_neg("T03", "m22_val_21", lambda r: r["part_a_local_lifting_regression"]["multiplicity_22_corollary"].__setitem__("necessary_minimum_output_slots", 21))
    test_track_neg("T03", "m22_attainable_true", lambda r: r["part_a_local_lifting_regression"]["multiplicity_22_corollary"].__setitem__("attainment_claimed", True))
    test_track_neg("T03", "pair_13_17_87", lambda r: r["part_b_two_moduli_crt_census"]["pairs"]["13,17"].__setitem__("primes_with_q1q2_div_ep", 87))
    test_track_neg("T03", "pair_17_19_56", lambda r: r["part_b_two_moduli_crt_census"]["pairs"]["17,19"].__setitem__("primes_with_q1q2_div_ep", 56))
    test_track_neg("T03", "pair_17_23_43", lambda r: r["part_b_two_moduli_crt_census"]["pairs"]["17,23"].__setitem__("primes_with_q1q2_div_ep", 43))
    test_track_neg("T03", "pair_19_23_43", lambda r: r["part_b_two_moduli_crt_census"]["pairs"]["19,23"].__setitem__("primes_with_q1q2_div_ep", 43))

    # T04 AP & q=17 membership mocks (9 mocks)
    test_track_neg("T04", "ap_active_1015", lambda r: r["ap_all_large_prime"].__setitem__("active_configurations", 1015))
    test_track_neg("T04", "ap_contra_1011", lambda r: r["ap_all_large_prime"].__setitem__("contradictions", 1011))
    test_track_neg("T04", "ap_fam_3", lambda r: r["ap_all_large_prime"].__setitem__("cover_families", 3))
    test_track_neg("T04", "ap_samples_239", lambda r: r["ap_all_large_prime"].__setitem__("cover_samples_verified", 239))
    test_track_neg("T04", "q17m_covers_223", lambda r: r["q17_membership"].__setitem__("covers", 223))
    test_track_neg("T04", "q17m_terms_4329", lambda r: r["q17_membership"].__setitem__("cert_terms", 4329))
    test_track_neg("T04", "q17m_verified_4329", lambda r: r["q17_membership"].__setitem__("mandatory_c_only_verified", 4329))
    test_track_neg("T04", "q17m_bad_1", lambda r: r["q17_membership"].__setitem__("bad_count", 1))
    test_track_neg("T04", "m6_2135", lambda r: r["w83_t05_regression"]["w128_K_min"].__setitem__("council_multi_atom_cofactor", 2135))

    # T05 roots & canonical mocks (8 mocks)
    test_track_neg("T05", "w4_strata_55", lambda r: r["w4_bezout"].__setitem__("strata_completely_factored", 55))
    test_track_neg("T05", "w4_bezout_115", lambda r: r["w4_bezout"].__setitem__("bezout_identities_verified", 115))
    test_track_neg("T05", "w4_res_784", lambda r: r["w4_bezout"].__setitem__("max_resultant_gcd_bits", 784))
    test_track_neg("T05", "w4_cgcd_303", lambda r: r["w4_bezout"].__setitem__("max_bezout_cgcd_bits", 303))
    test_track_neg("T05", "s78_elim_73", lambda r: r["ledgers_separated"]["specialization_78_partition"].__setitem__("proven_inconsistent_count", 73))
    test_track_neg("T05", "s78_undec_1", lambda r: r["ledgers_separated"]["specialization_78_partition"].__setitem__("undecided_count", 1))
    test_track_neg("T05", "e8_elim_3", lambda r: r["ledgers_separated"]["exceptions_8_partition"].__setitem__("proven_inconsistent_count", 3))
    test_track_neg("T05", "e8_undec_1", lambda r: r["ledgers_separated"]["exceptions_8_partition"].__setitem__("undecided_count", 1))

    # T06 provenance & W83 manifests mocks (10 mocks)
    test_track_neg("T06", "s19_84", lambda r: r["s19_exact_closure"].__setitem__("periods_closed", 84))
    test_track_neg("T06", "s19_primes_2632", lambda r: r["s19_exact_closure"].__setitem__("distinct_primes", 2632))
    test_track_neg("T06", "ge100_rows_556", lambda r: r["ge100_census"].__setitem__("rows_verified", 556))
    test_track_neg("T06", "ge100_occ_49239", lambda r: r["ge100_census"].__setitem__("total_occurrences", 49239))
    test_track_neg("T06", "ge100_pairs_10156", lambda r: r["ge100_census"].__setitem__("distinct_prime_order_pairs", 10156))
    test_track_neg("T06", "ge100_e_9168", lambda r: r["ge100_census"].__setitem__("distinct_order_values_e", 9168))
    test_track_neg("T06", "hist_s19_84", lambda r: r["historical_provenance_separated"].__setitem__("historical_s19_originals_missing", 84))
    test_track_neg("T06", "private_hit_1", lambda r: r["git_private_queue_scan"].__setitem__("private_queue_hits", 1))
    test_track_neg("T06", "w83s_13", lambda r: r["wave83_source_manifest"].__setitem__("verified", 13))
    test_track_neg("T06", "w83r_85", lambda r: r["wave83_review_manifest"].__setitem__("verified", 85))

    # T07 certs & governance mocks (8 mocks)
    test_track_neg("T07", "primes_89", lambda r: r["cert_schema"].__setitem__("primes_certified", 89))
    test_track_neg("T07", "nodes_99", lambda r: r["cert_schema"].__setitem__("pocklington_nodes", 99))
    test_track_neg("T07", "schema_neg_23", lambda r: r["cert_schema"].__setitem__("negative_schema_tests_rejected", 23))
    test_track_neg("T07", "pr2_merge", lambda r: r["governance"].__setitem__("pr_2", "MERGE"))
    test_track_neg("T07", "issue3_closed", lambda r: r["governance"].__setitem__("issue_3", "CLOSED"))
    test_track_neg("T07", "issue4_closed", lambda r: r["governance"].__setitem__("issue_4", "CLOSED"))
    test_track_neg("T07", "erdos_closed", lambda r: r["governance"].__setitem__("erdos_203", "CLOSED"))
    test_track_neg("T07", "private_queue_true", lambda r: r["governance"].__setitem__("private_w62_688_accessed", True))

    # T08 & T09 mocks (9 mocks)
    test_track_neg("T08", "wrong_head", lambda r: r.__setitem__("repo_head_observed", "0" * 40))
    test_track_neg("T08", "wrong_pins", lambda r: r.__setitem__("expected_pins", expected_pins - 1))
    test_track_neg("T08", "neg_below_160", lambda r: (r.__setitem__("neg_tests_total", 159), r.__setitem__("neg_tests_rejected", 159)))
    test_track_neg("T08", "pycache_1", lambda r: r.__setitem__("repo_pycache_count", 1))
    test_track_neg("T09", "t09_wrong_head", lambda r: r.__setitem__("repo_head", "0" * 40))
    test_track_neg("T09", "t09_wrong_pins", lambda r: r.__setitem__("expected_pins", expected_pins - 1))
    test_track_neg("T09", "t09_ast_false", lambda r: r.__setitem__("all_w84_scripts_ast_0_0_0", False))
    test_track_neg("T09", "t09_excl_22", lambda r: r.__setitem__("ge100_cumulative_excluded", 22))
    test_track_neg("T09", "t09_open_535", lambda r: r.__setitem__("ge100_remaining_open", 535))

    # Outer dispatch & cross-track mocks (10 mocks)
    test_outer_neg("wrong_gate_label_release", lambda o: o["unified_gate"].__setitem__("gate_label", "W84_UNIFIED_GATE_RELEASE_ALL_TRACKS"))
    test_outer_neg("nested_head_mismatch", lambda o: o["unified_gate"].__setitem__("repo_head", "0" * 40))
    test_outer_neg("pins_short", lambda o: o.__setitem__("pins_verified", expected_pins - 1))
    test_outer_neg("outer_errors_nonempty", lambda o: o.__setitem__("errors", ["err"]))
    test_outer_neg("ug_errors_nonempty", lambda o: o["unified_gate"].__setitem__("errors", ["err"]))
    test_outer_neg("total_checks_wrong", lambda o: o["unified_gate"].__setitem__("total_checks_passed", 999))
    test_outer_neg("missing_track_t09", lambda o: o["unified_gate"]["tracks"].pop("T09"))
    test_outer_neg("neg_tests_short", lambda o: o.__setitem__("neg_tests_rejected", 16))
    test_outer_neg("xtrack_t01_t09_mismatch", lambda o: o["unified_gate"]["tracks"]["T09"].__setitem__("ge100_cumulative_excluded", 13))
    test_outer_neg("ast_false", lambda o: o.__setitem__("ast_all_0_0_0", False))

    val_ast = gv.validate_ast_invariants(Path(gv.__file__))
    self_ast = gv.validate_ast_invariants(Path(__file__))
    val_ast_ok = all(v == 0 for v in val_ast.values())
    self_ast_ok = all(v == 0 for v in self_ast.values())

    checks = {
        "repo_head_matches_expected": obs_head == expected_head,
        "repo_pycache_zero": pycache_count == 0,
        "positive_controls_9_of_9": pos_ok == 9,
        "outer_dispatch_positive_ok": outer_pos_ok,
        "all_negative_mocks_rejected": neg_rejected == neg_total and len(unrejected) == 0,
        "neg_tests_floor_ge_160": neg_total >= 160,
        "validator_ast_0_0_0": val_ast_ok,
        "selftest_ast_0_0_0": self_ast_ok,
    }
    errors = []
    if not all(checks.values()):
        errors.append(f"selftest_failed:unrejected={unrejected}")
    elapsed_ms = (time.monotonic_ns() - t0) // 1000000
    return {
        "status": "PASS" if len(errors) == 0 else "FAIL",
        "track": "T08",
        "expected_head": expected_head,
        "repo_head_observed": obs_head,
        "expected_pins": expected_pins,
        "positive_controls_accepted": pos_ok,
        "outer_dispatch_positive_accepted": outer_pos_ok,
        "neg_tests_total": neg_total,
        "neg_tests_rejected": neg_rejected,
        "repo_pycache_count": pycache_count,
        "validator_ast": val_ast,
        "selftest_ast": self_ast,
        "checks": checks,
        "errors": errors,
        "skipped": [],
        "elapsed_ms": elapsed_ms,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Wave 84 T08 Gate Self-Test")
    parser.add_argument("--repo", required=True)
    parser.add_argument("--out", default="")
    parser.add_argument("--expected-head", default=gv.EXPECTED_HEAD_DEFAULT)
    parser.add_argument("--expected-pins", type=int, default=gv.DEFAULT_EXPECTED_PINS)
    args = parser.parse_args()

    res = run_selftest(Path(args.repo).resolve(), args.expected_head, args.expected_pins)
    text = json.dumps(res, indent=2, sort_keys=True) + "\n"
    if args.out:
        Path(args.out).write_text(text, encoding="utf-8")
    else:
        sys.stdout.write(text)
    return 0 if res["status"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
