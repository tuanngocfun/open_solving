"""Wave 85 Track T08: negative mock self-test suite for w85_gate_validator (AST 0/0/0)."""
import argparse
import copy
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import w85_gate_validator as gv


def _load_json(path):
    with open(path, "r", encoding="utf-8") as fh:
        return json.load(fh)


def _del_path(doc, path):
    cur = doc
    for part in path[:-1]:
        cur = cur[part]
    if isinstance(cur, dict) and path[-1] in cur:
        del cur[path[-1]]


def _set_path(doc, path, val):
    cur = doc
    for part in path[:-1]:
        cur = cur[part]
    cur[path[-1]] = val


def _make_valid_mocks(live_dir):
    mocks = {}
    for tid in ("T01", "T02", "T03", "T04", "T05", "T06", "T07"):
        p = os.path.join(live_dir, "w85_" + tid.lower() + "_live.json")
        mocks[tid] = _load_json(p)
    mocks["T08"] = {
        "track": "T08",
        "status": "PASS",
        "errors": [],
        "skipped": [],
        "total_mocks": 130,
        "passed_mocks": 130,
        "checks": {
            "all_negative_mocks_rejected": True,
            "valid_baseline_accepted": True,
        },
    }
    mocks["T09"] = {
        "track": "T09",
        "status": "PASS",
        "errors": [],
        "skipped": [],
        "transitive_pins_verified": 871,
        "gate_label": gv.EXPECTED_GATE_LABEL,
        "repo_head": gv.EXPECTED_REPO_HEAD,
        "checks": {
            "ge100_35_plus_522_eq_557": True,
            "census_sha256_consistent_t01_t02": True,
            "census_49240_consistent_t01_t02_t06": True,
            "governance_consistent_t01_t07": True,
            "transitive_pins_871_of_871_verified": True,
            "zero_pycache_in_repo": True,
            "gate_label_non_release": True,
        },
    }
    return mocks


def _build_mutations(mocks):
    muts = []

    def add(tid, name, fn):
        muts.append((tid, name, fn))

    # Generic base mutations across all 9 tracks
    for tid in gv.EXPECTED_TRACKS:
        add(tid, "status_fail", lambda d: _set_path(d, ("status",), "FAIL"))
        add(tid, "status_missing", lambda d: _del_path(d, ("status",)))
        add(tid, "track_mismatch", lambda d: _set_path(d, ("track",), "TXX"))
        add(tid, "nonempty_errors", lambda d: _set_path(d, ("errors",), ["boom"]))
        add(tid, "nonempty_skipped", lambda d: _set_path(d, ("skipped",), ["skip"]))
        add(tid, "errors_wrong_type", lambda d: _set_path(d, ("errors",), "none"))
        add(tid, "skipped_wrong_type", lambda d: _set_path(d, ("skipped",), None))
        add(tid, "empty_checks", lambda d: _set_path(d, ("checks",), {}))
        add(tid, "checks_missing", lambda d: _del_path(d, ("checks",)))

    # T01 specific
    for k in (
        "all_targets_in_557_ledger",
        "batch10_disjoint_from_prior_25",
        "census_sha256_matches_w81_triage",
        "cumulative_set_union_consistent",
        "distinct_joint_orders_10157",
        "no_private_queues_touched",
        "no_uncertified_mr_charged_as_prime",
        "occurrences_49240",
        "prior_25_all_failclosed_verified",
        "prior_25_cohorts_pairwise_disjoint",
        "public_ge100_count_557",
        "w85_batch10_count_10",
    ):
        add("T01", "check_false_" + k, lambda d, kk=k: _set_path(d, ("checks", kk), False))
    add("T01", "bad_census_sha", lambda d: _set_path(d, ("census_sha256",), "0" * 64))
    add("T01", "bad_ge100_total", lambda d: _set_path(d, ("public_ge100_total",), 556))
    add("T01", "bad_attempted", lambda d: _set_path(d, ("w85_batch10_summary", "attempted"), 9))
    add("T01", "bad_prior_excl", lambda d: _set_path(d, ("w85_batch10_summary", "prior_public_ge100_excluded"), 24))
    add("T01", "bad_newly_excl", lambda d: _set_path(d, ("w85_batch10_summary", "newly_excluded_count"), 11))
    add("T01", "bad_cumulative", lambda d: _set_path(d, ("w85_batch10_summary", "cumulative_public_ge100_excluded"), 34))
    add("T01", "bad_remaining", lambda d: _set_path(d, ("w85_batch10_summary", "remaining_open_public_ge100"), 523))
    add("T01", "nonzero_uncertified", lambda d: _set_path(d, ("w85_batch10_summary", "uncertified_ap_capped_count"), 1))
    add("T01", "bad_pure_ap_cap", lambda d: _set_path(d, ("w85_batch10_summary", "excluded_under_pure_ap_cap"), 9))
    add("T01", "gov_pr2_merge", lambda d: _set_path(d, ("governance", "pr_2"), "MERGED"))
    add("T01", "gov_issue3_closed", lambda d: _set_path(d, ("governance", "issue_3"), "CLOSED"))
    add("T01", "gov_issue4_closed", lambda d: _set_path(d, ("governance", "issue_4"), "CLOSED"))
    add("T01", "gov_erdos_solved", lambda d: _set_path(d, ("governance", "erdos_203_status"), "SOLVED"))

    # T02 specific
    add("T02", "bad_public_count", lambda d: _set_path(d, ("checks", "public_ge100_count"), 556))
    add("T02", "bad_excl_count", lambda d: _set_path(d, ("checks", "verified_excluded_count"), 26))
    add("T02", "bad_open_count", lambda d: _set_path(d, ("checks", "open_target_count"), 531))
    add("T02", "bad_census_sha", lambda d: _set_path(d, ("checks", "census_sha256"), "f" * 64))
    add("T02", "bad_occ", lambda d: _set_path(d, ("checks", "census_occurrences"), 49239))
    add("T02", "bad_nonpos", lambda d: _set_path(d, ("checks", "nonpositive_after_top16"), 245))
    add("T02", "bad_pa_flipped", lambda d: _set_path(d, ("checks", "part_a_top24_matching", "flipped_by_top24_matching"), 1))
    add("T02", "bad_pb_flipped", lambda d: _set_path(d, ("checks", "part_b_disjoint_blocks", "flipped_by_disjoint_blocks"), 100))
    add("T02", "bad_pb_quads", lambda d: _set_path(d, ("checks", "part_b_disjoint_blocks", "targets_with_valid_quad"), 151))
    add("T02", "bad_pb_beat24", lambda d: _set_path(d, ("checks", "part_b_disjoint_blocks", "blocks_strictly_beat_top24"), 245))
    add("T02", "short_flipped_list", lambda d: _set_path(d, ("checks", "part_b_disjoint_blocks", "flipped_targets"), []))

    # T03 specific
    add("T03", "bad_fiber_cases", lambda d: _set_path(d, ("checks", "part_a_arbitrary_modulus_fiber_law", "cases_verified"), 14))
    add("T03", "missing_fiber_cat", lambda d: _set_path(d, ("checks", "part_a_arbitrary_modulus_fiber_law", "all_4_categories_covered_for_each_Q"), False))
    add("T03", "missing_noncoprime_ce", lambda d: _set_path(d, ("checks", "part_a_mixed_background_theorem", "has_noncoprime_counterexample"), False))
    add("T03", "bad_pilot_L", lambda d: _set_path(d, ("checks", "part_b_integer_offset_pilot", "L"), 10057321))
    add("T03", "bad_pilot_Q", lambda d: _set_path(d, ("checks", "part_b_integer_offset_pilot", "Q"), 3))
    add("T03", "bad_pilot_res", lambda d: _set_path(d, ("checks", "part_b_integer_offset_pilot", "residual_hex"), "0x2"))
    add("T03", "bad_pilot_status", lambda d: _set_path(d, ("checks", "part_b_integer_offset_pilot", "result", "status"), "FEASIBLE"))
    add("T03", "bad_pilot_nodes", lambda d: _set_path(d, ("checks", "part_b_integer_offset_pilot", "result", "nodes_explored"), 8))

    # T04 specific
    for k in (
        "ast_0_0_0",
        "delayed_tilt_ap_1016_1012_8009_4_verified",
        "delayed_tilt_unit_support_1_2_7_8_9_10_verified",
        "delayed_tilt_4_families_verified",
        "q17_4330_c_only_membership_verified",
        "m6_w128_2136_deficit_verified",
        "ap_single_2040_92_0_verified",
        "q17_tie_fixed_lb_orbits_9_verified",
        "ap_two_residue_15564_1102_18_verified",
        "two_moduli_restricted_bounds_577143_705399_793583_verified",
    ):
        add("T04", "check_false_" + k, lambda d, kk=k: _set_path(d, ("checks", kk), False))
    add("T04", "bad_orders_checked", lambda d: _set_path(d, ("two_moduli_restricted_bounds", "orders_checked"), 1999))

    # T05 specific
    for k in (
        "w4_bezout_785_to_302_and_census_verified",
        "roots_78_74_4_0_and_2_singular_w8_verified",
        "exceptions_8_4_4_0_and_8_covers_verified",
        "canonical_v2_0_v3_nz_92_117_verified",
        "char0_62_63_m_neg1_88_verified",
        "m2_4_rank2_shapes_verified",
    ):
        add("T05", "check_false_" + k, lambda d, kk=k: _set_path(d, ("checks", kk), False))
    add("T05", "bad_bezout_bits", lambda d: _set_path(d, ("w4_bezout", "max_bezout_cgcd_bits"), 303))

    # T06 specific
    for k in (
        "s19_85_6081_2633_verified",
        "ge100_557_49240_10157_9169_verified",
        "historical_gaps_85_and_678_separated",
        "git_tracked_0_private_queue",
        "wave84_source_manifest_14_of_14",
        "wave84_review_manifest_89_of_89_plus_manifest",
        "wave84_total_105_files",
    ):
        add("T06", "check_false_" + k, lambda d, kk=k: _set_path(d, ("checks", kk), False))
    add("T06", "bad_w84_total", lambda d: _set_path(d, ("wave84_total_files",), 104))

    # T07 specific
    for k in (
        "strict_cert_schema_90_100_24_verified",
        "repo_head_is_3c8d5de",
        "zero_pycache",
        "wave82_83_84_manifests_present",
        "wave85_governance_strict",
    ):
        add("T07", "check_false_" + k, lambda d, kk=k: _set_path(d, ("checks", kk), False))
    add("T07", "bad_cert_primes", lambda d: _set_path(d, ("cert_schema", "primes_certified"), 89))
    add("T07", "bad_gov_head", lambda d: _set_path(d, ("governance", "pr_2_head"), "deadbeef"))
    add("T07", "nonzero_pycache", lambda d: _set_path(d, ("governance", "pycache_count"), 1))
    add("T07", "private_queue_true", lambda d: _set_path(d, ("governance", "private_w62_688_accessed"), True))

    # T08 specific
    add("T08", "low_total_mocks", lambda d: _set_path(d, ("total_mocks",), 10))
    add("T08", "mismatched_passed", lambda d: _set_path(d, ("passed_mocks",), 129))

    # T09 specific
    for k in (
        "ge100_35_plus_522_eq_557",
        "census_sha256_consistent_t01_t02",
        "census_49240_consistent_t01_t02_t06",
        "governance_consistent_t01_t07",
        "transitive_pins_871_of_871_verified",
        "zero_pycache_in_repo",
        "gate_label_non_release",
    ):
        add("T09", "check_false_" + k, lambda d, kk=k: _set_path(d, ("checks", kk), False))
    add("T09", "bad_pins_count", lambda d: _set_path(d, ("transitive_pins_verified",), 870))
    add("T09", "release_label", lambda d: _set_path(d, ("gate_label",), "W85_RELEASE_GATE"))
    add("T09", "bad_repo_head", lambda d: _set_path(d, ("repo_head",), "0" * 40))

    return muts


def main():
    t0 = time.monotonic()
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--live-dir", default="/tmp")
    args = ap.parse_args()

    mocks = _make_valid_mocks(args.live_dir)
    baseline_errs = {}
    for tid in gv.EXPECTED_TRACKS:
        errs = gv.validate_track(tid, mocks[tid])
        if errs:
            baseline_errs[tid] = errs

    muts = _build_mutations(mocks)
    passed = 0
    failed = []
    for tid, name, fn in muts:
        d = copy.deepcopy(mocks[tid])
        fn(d)
        errs = gv.validate_track(tid, d)
        if len(errs) > 0:
            passed = passed + 1
        else:
            failed.append(tid + ":" + name)

    # Also test gate-level mutations
    valid_gate = {
        "gate_label": gv.EXPECTED_GATE_LABEL,
        "status": "PASS",
        "repo_head": gv.EXPECTED_REPO_HEAD,
        "tracks_total": 9,
        "tracks_passed": 9,
        "transitive_pins_verified": 871,
        "tracks": {tid: {"status": "PASS", "rc": 0, "validator_errors": []} for tid in gv.EXPECTED_TRACKS},
    }
    gate_base_errs = gv.validate_unified_gate(valid_gate)
    gate_muts = [
        ("gate_release_label", lambda d: _set_path(d, ("gate_label",), "W85_RELEASE_GATE")),
        ("gate_status_fail", lambda d: _set_path(d, ("status",), "FAIL")),
        ("gate_tracks_8", lambda d: _set_path(d, ("tracks_passed",), 8)),
        ("gate_pins_870", lambda d: _set_path(d, ("transitive_pins_verified",), 870)),
        ("gate_missing_t09", lambda d: _del_path(d, ("tracks", "T09"))),
        ("gate_t01_rc1", lambda d: _set_path(d, ("tracks", "T01", "rc"), 1)),
    ]
    for name, fn in gate_muts:
        d = copy.deepcopy(valid_gate)
        fn(d)
        errs = gv.validate_unified_gate(d)
        if len(errs) > 0:
            passed = passed + 1
        else:
            failed.append("GATE:" + name)

    total = len(muts) + len(gate_muts)
    elapsed_ms = int((time.monotonic() - t0) * 1000)
    ok = len(baseline_errs) == 0 and len(gate_base_errs) == 0 and passed == total
    out = {
        "track": "T08",
        "status": "PASS" if ok else "FAIL",
        "elapsed_ms": elapsed_ms,
        "total_mocks": total,
        "passed_mocks": passed,
        "failed_mocks": failed,
        "baseline_errors": baseline_errs,
        "gate_baseline_errors": gate_base_errs,
        "checks": {
            "valid_baseline_accepted": len(baseline_errs) == 0 and len(gate_base_errs) == 0,
            "all_negative_mocks_rejected": passed == total,
        },
        "errors": [] if ok else failed,
        "skipped": [],
    }
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
