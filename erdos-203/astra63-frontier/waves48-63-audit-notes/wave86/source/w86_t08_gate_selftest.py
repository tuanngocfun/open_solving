"""Wave 86 Track T08: negative mock self-test suite for hardened w86_gate_validator (AST 0/0/0)."""
import argparse
import copy
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import w86_gate_validator as gv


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
        p = os.path.join(live_dir, "w86_" + tid.lower() + "_live.json")
        mocks[tid] = _load_json(p)
    mocks["T08"] = {
        "track": "T08",
        "status": "PASS",
        "errors": [],
        "skipped": [],
        "total_mocks": 180,
        "passed_mocks": 180,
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
        "transitive_pins_verified": 970,
        "gate_label": gv.EXPECTED_GATE_LABEL,
        "repo_head": gv.EXPECTED_REPO_HEAD,
        "checks": {
            "ge100_51_plus_506_eq_557": True,
            "t01_51_ids_disjoint_from_t02_35_noncart_flips": True,
            "census_sha256_consistent_t01_t02": True,
            "census_49240_consistent_t01_t02_t06": True,
            "governance_consistent_t01_t07": True,
            "transitive_pins_970_of_970_verified": True,
            "zero_pycache_in_repo": True,
            "gate_label_non_release": True,
        },
    }
    return mocks


def _build_mutations(mocks):
    muts = []

    def add(tid, name, fn):
        muts.append((tid, name, fn))

    # Generic base mutations across all 9 tracks (81)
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

    # T01 hardened mutations (period IDs, Fraction arithmetic, counts, governance)
    for k in (
        "public_ge100_count_557",
        "census_sha256_matches_pin",
        "census_occurrences_49240",
        "prior_39_cohorts_pairwise_disjoint",
        "promoted_4_match_pinned_jsons",
        "targets_12_disjoint_from_prior_39",
        "all_12_gcd_routes_match",
        "all_12_primary_rank_verified",
        "uncertified_mr_count_zero",
        "no_private_queues_touched",
    ):
        add("T01", "check_false_" + k, lambda d, kk=k: _set_path(d, ("checks", kk), False))
    add("T01", "bad_census_sha", lambda d: _set_path(d, ("census_sha256",), "0" * 64))
    add("T01", "bad_prior_39", lambda d: _set_path(d, ("counts", "prior_39"), 38))
    add("T01", "bad_newly_12", lambda d: _set_path(d, ("counts", "newly_excluded_count"), 11))
    add("T01", "bad_cum_51", lambda d: _set_path(d, ("counts", "cumulative_excluded"), 50))
    add("T01", "bad_open_506", lambda d: _set_path(d, ("counts", "remaining_open"), 507))
    add("T01", "nonzero_mr", lambda d: _set_path(d, ("counts", "uncertified_mr_count"), 1))
    add("T01", "row0_bad_total_bound", lambda d: _set_path(d, ("results", 0, "total_upper_bound"), "999/1000"))
    add("T01", "row0_bad_margin", lambda d: _set_path(d, ("results", 0, "margin"), "1/2"))
    add("T01", "row0_bad_known_bound", lambda d: _set_path(d, ("results", 0, "known_block_bound"), "1/2"))
    add("T01", "row0_total_ge_1", lambda d: _set_path(d, ("results", 0, "total_upper_bound"), "1/1"))
    add("T01", "row0_gcd_routes_false", lambda d: _set_path(d, ("results", 0, "gcd_routes_match"), False))
    add("T01", "row0_excluded_false", lambda d: _set_path(d, ("results", 0, "excluded"), False))
    add("T01", "row0_wrong_period_id", lambda d: _set_path(d, ("results", 0, "L"), 10339560))
    add("T01", "bad_prior_cohort_sum", lambda d: _set_path(d, ("prior_39_cohorts", "W85_T01"), 9))
    add("T01", "bad_promoted_4", lambda d: _set_path(d, ("promoted_4_verified",), [10137600, 10173240, 10339560]))
    add("T01", "gov_pr2_merged", lambda d: _set_path(d, ("governance", "pr_2"), "MERGED"))
    add("T01", "gov_erdos_solved", lambda d: _set_path(d, ("governance", "erdos_203_status"), "SOLVED"))

    # T02 mutations
    add("T02", "bad_selftest_cnt", lambda d: _set_path(d, ("checks", "selftest_triples", "count"), 3))
    add("T02", "bad_census_sha", lambda d: _set_path(d, ("checks", "census", "sha256"), "f" * 64))
    add("T02", "bad_excl39", lambda d: _set_path(d, ("checks", "census", "baseline_certified_exclusions"), 38))
    add("T02", "bad_open518", lambda d: _set_path(d, ("checks", "census", "open_targets"), 517))
    add("T02", "bad_cart98", lambda d: _set_path(d, ("checks", "cartesian_only_packing", "remaining_known_only_screens"), 97))
    add("T02", "bad_enh133", lambda d: _set_path(d, ("checks", "enhanced_noncartesian_packing", "total_enhanced_screens"), 132))
    add("T02", "bad_flips35", lambda d: _set_path(d, ("checks", "enhanced_noncartesian_packing", "new_noncartesian_flips_count"), 34))
    add("T02", "short_flips", lambda d: _set_path(d, ("checks", "enhanced_noncartesian_packing", "new_noncartesian_flips"), []))
    add("T02", "flip0_net_ge1", lambda d: _set_path(d, ("checks", "enhanced_noncartesian_packing", "new_noncartesian_flips", 0, "enhanced_net"), "1/1"))

    # T03 mutations
    add("T03", "bad_pilot_L", lambda d: _set_path(d, ("checks", "fix1_label_consistency", "pilot_L"), 10057321))
    add("T03", "pilot_feasible", lambda d: _set_path(d, ("checks", "fix1_label_consistency", "pilot_result", "status"), "FEASIBLE"))
    add("T03", "bad_fiber15", lambda d: _set_path(d, ("checks", "fix2_exact_fraction", "fiber_law_cases_verified"), 14))
    add("T03", "bad_mixed3", lambda d: _set_path(d, ("checks", "fix2_exact_fraction", "mixed_background_cases_verified"), 2))
    add("T03", "bad_rc35", lambda d: _set_path(d, ("checks", "regression_controls_35", "verified_count"), 34))
    add("T03", "rc_double_count", lambda d: _set_path(d, ("checks", "regression_controls_35", "new_exclusions_from_regression"), 1))
    add("T03", "bad_dir473", lambda d: _set_path(d, ("checks", "adaptive_open_518_scan", "known_only_directional_screens"), 472))
    add("T03", "bad_disj375", lambda d: _set_path(d, ("checks", "adaptive_open_518_scan", "disjoint_from_cart98_count"), 374))

    # T04 mutations
    for k in (
        "delayed_tilt_ap_1016_1012_8009_4_verified",
        "duplicate_label_80_570_verified",
        "duplicate_label_zero_one_92_692_verified",
        "duplicate_label_9356_construction_checks_and_peer_verified",
        "q17_4330_c_only_membership_verified",
        "m6_w128_2136_deficit_verified",
        "two_moduli_restricted_bounds_577143_705399_793583_verified",
    ):
        add("T04", "check_false_" + k, lambda d, kk=k: _set_path(d, ("checks", kk), False))
    add("T04", "bad_dup80", lambda d: _set_path(d, ("duplicate_label_extension", "duplicate_cases"), 79))
    add("T04", "bad_dup570", lambda d: _set_path(d, ("duplicate_label_extension", "duplicate_terms"), 569))
    add("T04", "bad_samples9356", lambda d: _set_path(d, ("duplicate_label_extension", "construction_samples"), 9355))

    # T05 mutations
    for k in (
        "w4_bezout_785_to_302_and_census_verified",
        "roots_78_74_4_0_and_2_singular_w8_verified",
        "exceptions_8_4_4_0_and_8_covers_verified",
        "canonical_v2_0_v3_nz_92_117_verified",
        "char0_62_63_m_neg1_88_verified",
        "m2_4_rank2_shapes_verified",
    ):
        add("T05", "check_false_" + k, lambda d, kk=k: _set_path(d, ("checks", kk), False))

    # T06 mutations
    for k in (
        "s19_85_6081_2633_verified",
        "ge100_557_49240_10157_9169_verified",
        "historical_gaps_85_and_678_separated",
        "git_tracked_0_private_queue",
        "wave85_source_manifest_15_of_15",
        "wave85_review_manifest_83_of_83_plus_manifest",
        "wave85_total_99_files",
    ):
        add("T06", "check_false_" + k, lambda d, kk=k: _set_path(d, ("checks", kk), False))
    add("T06", "bad_w85_99", lambda d: _set_path(d, ("wave85_manifests", "total_wave85_files"), 98))

    # T07 mutations
    for k in (
        "w83_t09_nested_integrity_verified",
        "strict_cert_schema_90_100_24_verified",
        "repo_head_is_a433e53",
        "zero_pycache",
        "wave82_83_84_85_manifests_8_of_8_present",
        "wave86_governance_strict",
    ):
        add("T07", "check_false_" + k, lambda d, kk=k: _set_path(d, ("checks", kk), False))
    add("T07", "bad_obs_head", lambda d: _set_path(d, ("governance", "observed_repo_head"), "0" * 40))
    add("T07", "nonzero_pycache", lambda d: _set_path(d, ("governance", "pycache_count"), 1))
    add("T07", "private_true", lambda d: _set_path(d, ("governance", "private_w62_688_accessed"), True))

    # T08 mutations
    add("T08", "low_total", lambda d: _set_path(d, ("total_mocks",), 10))
    add("T08", "passed_mismatch", lambda d: _set_path(d, ("passed_mocks",), 179))

    # T09 mutations
    for k in (
        "ge100_51_plus_506_eq_557",
        "t01_51_ids_disjoint_from_t02_35_noncart_flips",
        "census_sha256_consistent_t01_t02",
        "census_49240_consistent_t01_t02_t06",
        "governance_consistent_t01_t07",
        "transitive_pins_970_of_970_verified",
        "zero_pycache_in_repo",
        "gate_label_non_release",
    ):
        add("T09", "check_false_" + k, lambda d, kk=k: _set_path(d, ("checks", kk), False))
    add("T09", "bad_pins_969", lambda d: _set_path(d, ("transitive_pins_verified",), 969))
    add("T09", "release_label", lambda d: _set_path(d, ("gate_label",), "W86_RELEASE_GATE"))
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

    valid_gate = {
        "gate_label": gv.EXPECTED_GATE_LABEL,
        "status": "PASS",
        "repo_head": gv.EXPECTED_REPO_HEAD,
        "tracks_total": 9,
        "tracks_passed": 9,
        "transitive_pins_verified": 970,
        "tracks": {tid: {"status": "PASS", "rc": 0, "validator_errors": []} for tid in gv.EXPECTED_TRACKS},
    }
    gate_base_errs = gv.validate_unified_gate(valid_gate)
    gate_muts = [
        ("gate_release_label", lambda d: _set_path(d, ("gate_label",), "W86_RELEASE_GATE")),
        ("gate_status_fail", lambda d: _set_path(d, ("status",), "FAIL")),
        ("gate_tracks_8", lambda d: _set_path(d, ("tracks_passed",), 8)),
        ("gate_pins_969", lambda d: _set_path(d, ("transitive_pins_verified",), 969)),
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
    ok = len(baseline_errs) == 0 and len(gate_base_errs) == 0 and passed == total
    out = {
        "track": "T08",
        "status": "PASS" if ok else "FAIL",
        "elapsed_ms": int((time.monotonic() - t0) * 1000),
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
