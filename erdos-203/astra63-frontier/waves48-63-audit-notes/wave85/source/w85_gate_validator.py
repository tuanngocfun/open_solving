"""Wave 85 strict unified gate validator (AST 0/0/0, zero external deps)."""
import json
import sys

EXPECTED_REPO_HEAD = "3c8d5de9b4fe4302ebfb6fded8e3049ca567d705"
EXPECTED_DEFAULT_BRANCH_HEAD = "b4437020f3761252f5f7538008176fa3496f2009"
EXPECTED_GATE_LABEL = "W85_UNIFIED_GATE_AUDIT_ALL_TRACKS"
EXPECTED_CENSUS_SHA256 = "fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d"
EXPECTED_TRACKS = ("T01", "T02", "T03", "T04", "T05", "T06", "T07", "T08", "T09")
EXPECTED_TRANSITIVE_PIN_COUNT = 871


def _err(errs, msg):
    errs.append(msg)


def _require_bool_true(errs, obj, key, ctx):
    if not isinstance(obj, dict) or key not in obj:
        _err(errs, ctx + ": missing key " + key)
        return
    if obj[key] is not True:
        _err(errs, ctx + ": expected True for " + key + ", got " + repr(obj[key]))


def _require_eq(errs, actual, expected, label):
    if type(actual) is not type(expected) or actual != expected:
        _err(errs, label + ": expected " + repr(expected) + ", got " + repr(actual))


def _check_base(errs, doc, expected_track):
    if not isinstance(doc, dict):
        _err(errs, expected_track + ": payload is not a dict")
        return False
    _require_eq(errs, doc.get("track"), expected_track, expected_track + ".track")
    _require_eq(errs, doc.get("status"), "PASS", expected_track + ".status")
    errors = doc.get("errors")
    skipped = doc.get("skipped")
    if not isinstance(errors, list) or len(errors) != 0:
        _err(errs, expected_track + ".errors must be empty list")
    if not isinstance(skipped, list) or len(skipped) != 0:
        _err(errs, expected_track + ".skipped must be empty list")
    checks = doc.get("checks")
    if not isinstance(checks, dict) or len(checks) == 0:
        _err(errs, expected_track + ".checks must be non-empty dict")
        return False
    return True


def validate_t01(doc):
    errs = []
    if not _check_base(errs, doc, "T01"):
        return errs
    checks = doc["checks"]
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
        _require_bool_true(errs, checks, k, "T01.checks")
    _require_eq(errs, doc.get("census_sha256"), EXPECTED_CENSUS_SHA256, "T01.census_sha256")
    _require_eq(errs, doc.get("public_ge100_total"), 557, "T01.public_ge100_total")
    summary = doc.get("w85_batch10_summary")
    if not isinstance(summary, dict):
        _err(errs, "T01.w85_batch10_summary missing")
        return errs
    _require_eq(errs, summary.get("attempted"), 10, "T01.attempted")
    _require_eq(errs, summary.get("prior_public_ge100_excluded"), 25, "T01.prior_excluded")
    _require_eq(errs, summary.get("newly_excluded_count"), 10, "T01.newly_excluded")
    _require_eq(errs, summary.get("cumulative_public_ge100_excluded"), 35, "T01.cumulative")
    _require_eq(errs, summary.get("remaining_open_public_ge100"), 522, "T01.remaining_open")
    _require_eq(errs, summary.get("uncertified_ap_capped_count"), 0, "T01.uncertified")
    _require_eq(errs, summary.get("excluded_under_pure_ap_cap"), 10, "T01.pure_ap_cap")
    if isinstance(summary.get("newly_excluded_count"), int) and isinstance(
        summary.get("prior_public_ge100_excluded"), int
    ):
        _require_eq(
            errs,
            summary["prior_public_ge100_excluded"] + summary["newly_excluded_count"],
            summary.get("cumulative_public_ge100_excluded"),
            "T01.cum_sum",
        )
    if isinstance(summary.get("cumulative_public_ge100_excluded"), int) and isinstance(
        summary.get("remaining_open_public_ge100"), int
    ):
        _require_eq(
            errs,
            summary["cumulative_public_ge100_excluded"] + summary["remaining_open_public_ge100"],
            557,
            "T01.total_557",
        )
    gov = doc.get("governance")
    if not isinstance(gov, dict):
        _err(errs, "T01.governance missing")
    else:
        _require_eq(errs, gov.get("pr_2"), "HOLD", "T01.governance.pr_2")
        _require_eq(errs, gov.get("issue_3"), "OPEN", "T01.governance.issue_3")
        _require_eq(errs, gov.get("issue_4"), "OPEN", "T01.governance.issue_4")
        _require_eq(errs, gov.get("erdos_203_status"), "OPEN", "T01.governance.erdos_203_status")
    return errs


def validate_t02(doc):
    errs = []
    if not _check_base(errs, doc, "T02"):
        return errs
    c = doc["checks"]
    _require_eq(errs, c.get("public_ge100_count"), 557, "T02.public_ge100_count")
    _require_eq(errs, c.get("verified_excluded_count"), 25, "T02.verified_excluded_count")
    _require_eq(errs, c.get("open_target_count"), 532, "T02.open_target_count")
    _require_eq(errs, c.get("census_sha256"), EXPECTED_CENSUS_SHA256, "T02.census_sha256")
    _require_eq(errs, c.get("census_occurrences"), 49240, "T02.census_occurrences")
    _require_eq(errs, c.get("positive_greedy_286"), 286, "T02.positive_greedy_286")
    _require_eq(errs, c.get("nonpositive_after_top16"), 246, "T02.nonpositive_after_top16")
    pa = c.get("part_a_top24_matching")
    if not isinstance(pa, dict):
        _err(errs, "T02.part_a_top24_matching missing")
    else:
        _require_eq(errs, pa.get("targets_tested"), 246, "T02.pa.targets_tested")
        _require_eq(errs, pa.get("flipped_by_top24_matching"), 0, "T02.pa.flipped")
        _require_eq(errs, pa.get("top24_improved_over_top16_count"), 105, "T02.pa.improved")
    pb = c.get("part_b_disjoint_blocks")
    if not isinstance(pb, dict):
        _err(errs, "T02.part_b_disjoint_blocks missing")
    else:
        _require_eq(errs, pb.get("targets_tested"), 246, "T02.pb.targets_tested")
        _require_eq(errs, pb.get("targets_with_valid_triple"), 246, "T02.pb.valid_triple")
        _require_eq(errs, pb.get("targets_with_valid_quad"), 152, "T02.pb.valid_quad")
        _require_eq(errs, pb.get("blocks_strictly_beat_top16"), 246, "T02.pb.beat_top16")
        _require_eq(errs, pb.get("blocks_strictly_beat_top24"), 246, "T02.pb.beat_top24")
        _require_eq(errs, pb.get("flipped_by_disjoint_blocks"), 101, "T02.pb.flipped")
        ft = pb.get("flipped_targets")
        if not isinstance(ft, list) or len(ft) != 101:
            _err(errs, "T02.pb.flipped_targets must have length 101")
    return errs


def validate_t03(doc):
    errs = []
    if not _check_base(errs, doc, "T03"):
        return errs
    c = doc["checks"]
    pa = c.get("part_a_arbitrary_modulus_fiber_law")
    if not isinstance(pa, dict):
        _err(errs, "T03.part_a_arbitrary_modulus_fiber_law missing")
    else:
        _require_eq(errs, pa.get("cases_verified"), 15, "T03.pa.cases_verified")
        _require_bool_true(errs, pa, "all_4_categories_covered_for_each_Q", "T03.pa")
    mb = c.get("part_a_mixed_background_theorem")
    if not isinstance(mb, dict):
        _err(errs, "T03.part_a_mixed_background_theorem missing")
    else:
        _require_eq(errs, mb.get("cases_verified"), 3, "T03.mb.cases_verified")
        _require_bool_true(errs, mb, "has_coprime_exact_independence", "T03.mb")
        _require_bool_true(errs, mb, "has_noncoprime_counterexample", "T03.mb")
    pb = c.get("part_b_integer_offset_pilot")
    if not isinstance(pb, dict):
        _err(errs, "T03.part_b_integer_offset_pilot missing")
    else:
        _require_eq(errs, pb.get("L"), 10057320, "T03.pb.L")
        _require_eq(errs, pb.get("Q"), 2, "T03.pb.Q")
        _require_eq(errs, pb.get("prime_count"), 73, "T03.pb.prime_count")
        _require_eq(errs, pb.get("residual_hex"), "0x1", "T03.pb.residual_hex")
        _require_eq(errs, pb.get("exact_sum_1_over_ep"), "47893/47892", "T03.pb.sum")
        res = pb.get("result")
        if not isinstance(res, dict):
            _err(errs, "T03.pb.result missing")
        else:
            _require_eq(errs, res.get("status"), "INFEASIBLE", "T03.pb.result.status")
            _require_eq(errs, res.get("nodes_explored"), 7, "T03.pb.result.nodes_explored")
    return errs


def validate_t04(doc):
    errs = []
    if not _check_base(errs, doc, "T04"):
        return errs
    checks = doc["checks"]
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
        _require_bool_true(errs, checks, k, "T04.checks")
    tm = doc.get("two_moduli_restricted_bounds")
    if not isinstance(tm, dict):
        _err(errs, "T04.two_moduli_restricted_bounds missing")
    else:
        _require_eq(errs, tm.get("orders_checked"), 2000, "T04.tm.orders_checked")
        _require_eq(errs, tm.get("nontrivial_bins"), 18, "T04.tm.nontrivial_bins")
    return errs


def validate_t05(doc):
    errs = []
    if not _check_base(errs, doc, "T05"):
        return errs
    checks = doc["checks"]
    for k in (
        "ast_0_0_0",
        "w4_bezout_785_to_302_and_census_verified",
        "dedup_8_subset_176_verified",
        "roots_78_74_4_0_and_2_singular_w8_verified",
        "exceptions_8_4_4_0_and_8_covers_verified",
        "canonical_v2_0_v3_nz_92_117_verified",
        "char0_62_63_m_neg1_88_verified",
        "m2_4_rank2_shapes_verified",
        "w83_t04_and_t06_math_pass_at_w85_head",
    ):
        _require_bool_true(errs, checks, k, "T05.checks")
    wb = doc.get("w4_bezout")
    if not isinstance(wb, dict):
        _err(errs, "T05.w4_bezout missing")
    else:
        _require_eq(errs, wb.get("max_resultant_gcd_bits"), 785, "T05.wb.res_bits")
        _require_eq(errs, wb.get("max_bezout_cgcd_bits"), 302, "T05.wb.bezout_bits")
    return errs


def validate_t06(doc):
    errs = []
    if not _check_base(errs, doc, "T06"):
        return errs
    checks = doc["checks"]
    for k in (
        "ast_0_0_0",
        "w83_t07_live_pass_at_w85_head",
        "s19_85_6081_2633_verified",
        "ge100_557_49240_10157_9169_verified",
        "historical_gaps_85_and_678_separated",
        "git_tracked_0_private_queue",
        "wave84_source_manifest_14_of_14",
        "wave84_review_manifest_89_of_89_plus_manifest",
        "wave84_total_105_files",
    ):
        _require_bool_true(errs, checks, k, "T06.checks")
    _require_eq(errs, doc.get("wave84_total_files"), 105, "T06.wave84_total_files")
    s19 = doc.get("s19_exact_closure")
    if isinstance(s19, dict):
        _require_eq(errs, s19.get("periods_closed"), 85, "T06.s19.periods_closed")
        _require_eq(errs, s19.get("prime_occurrences"), 6081, "T06.s19.prime_occurrences")
    else:
        _err(errs, "T06.s19_exact_closure missing")
    gc = doc.get("ge100_census")
    if isinstance(gc, dict):
        _require_eq(errs, gc.get("rows_verified"), 557, "T06.ge100.rows_verified")
        _require_eq(errs, gc.get("total_occurrences"), 49240, "T06.ge100.total_occurrences")
    else:
        _err(errs, "T06.ge100_census missing")
    return errs


def validate_t07(doc):
    errs = []
    if not _check_base(errs, doc, "T07"):
        return errs
    checks = doc["checks"]
    for k in (
        "ast_0_0_0",
        "w83_t09_math_and_manifests_pass_at_w85_head",
        "strict_cert_schema_90_100_24_verified",
        "repo_head_is_3c8d5de",
        "zero_pycache",
        "wave82_83_84_manifests_present",
        "wave85_governance_strict",
    ):
        _require_bool_true(errs, checks, k, "T07.checks")
    cs = doc.get("cert_schema")
    if not isinstance(cs, dict):
        _err(errs, "T07.cert_schema missing")
    else:
        _require_eq(errs, cs.get("primes_certified"), 90, "T07.cs.primes_certified")
        _require_eq(errs, cs.get("pocklington_nodes"), 100, "T07.cs.pocklington_nodes")
        _require_eq(errs, cs.get("negative_schema_tests_rejected"), 24, "T07.cs.neg_tests")
    gov = doc.get("governance")
    if not isinstance(gov, dict):
        _err(errs, "T07.governance missing")
    else:
        _require_eq(errs, gov.get("pr_2"), "HOLD", "T07.gov.pr_2")
        _require_eq(errs, gov.get("issue_3"), "OPEN", "T07.gov.issue_3")
        _require_eq(errs, gov.get("issue_4"), "OPEN", "T07.gov.issue_4")
        _require_eq(errs, gov.get("erdos_203"), "OPEN", "T07.gov.erdos_203")
        _require_eq(errs, gov.get("default_branch_head"), EXPECTED_DEFAULT_BRANCH_HEAD, "T07.gov.default_branch_head")
        _require_eq(errs, gov.get("pr_2_head"), EXPECTED_REPO_HEAD, "T07.gov.pr_2_head")
        _require_eq(errs, gov.get("observed_repo_head"), EXPECTED_REPO_HEAD, "T07.gov.observed_repo_head")
        _require_eq(errs, gov.get("pycache_count"), 0, "T07.gov.pycache_count")
        _require_eq(errs, gov.get("private_w62_688_accessed"), False, "T07.gov.private_queue")
    return errs


def validate_t08(doc):
    errs = []
    if not _check_base(errs, doc, "T08"):
        return errs
    total = doc.get("total_mocks")
    passed = doc.get("passed_mocks")
    if not isinstance(total, int) or total < 120:
        _err(errs, "T08.total_mocks must be int >= 120")
    if passed != total:
        _err(errs, "T08.passed_mocks != total_mocks")
    _require_bool_true(errs, doc["checks"], "all_negative_mocks_rejected", "T08.checks")
    _require_bool_true(errs, doc["checks"], "valid_baseline_accepted", "T08.checks")
    return errs


def validate_t09(doc):
    errs = []
    if not _check_base(errs, doc, "T09"):
        return errs
    checks = doc["checks"]
    for k in (
        "ge100_35_plus_522_eq_557",
        "census_sha256_consistent_t01_t02",
        "census_49240_consistent_t01_t02_t06",
        "governance_consistent_t01_t07",
        "transitive_pins_871_of_871_verified",
        "zero_pycache_in_repo",
        "gate_label_non_release",
    ):
        _require_bool_true(errs, checks, k, "T09.checks")
    _require_eq(errs, doc.get("transitive_pins_verified"), EXPECTED_TRANSITIVE_PIN_COUNT, "T09.pins")
    _require_eq(errs, doc.get("gate_label"), EXPECTED_GATE_LABEL, "T09.gate_label")
    _require_eq(errs, doc.get("repo_head"), EXPECTED_REPO_HEAD, "T09.repo_head")
    return errs


VALIDATORS = {
    "T01": validate_t01,
    "T02": validate_t02,
    "T03": validate_t03,
    "T04": validate_t04,
    "T05": validate_t05,
    "T06": validate_t06,
    "T07": validate_t07,
    "T08": validate_t08,
    "T09": validate_t09,
}


def validate_track(track_id, doc):
    if track_id not in VALIDATORS:
        return ["Unknown track: " + repr(track_id)]
    return VALIDATORS[track_id](doc)


def validate_unified_gate(gate_doc):
    errs = []
    if not isinstance(gate_doc, dict):
        return ["unified_gate must be a dict"]
    _require_eq(errs, gate_doc.get("gate_label"), EXPECTED_GATE_LABEL, "gate.gate_label")
    if "RELEASE" in str(gate_doc.get("gate_label", "")):
        _err(errs, "gate.gate_label must not contain RELEASE")
    _require_eq(errs, gate_doc.get("status"), "PASS", "gate.status")
    _require_eq(errs, gate_doc.get("repo_head"), EXPECTED_REPO_HEAD, "gate.repo_head")
    _require_eq(errs, gate_doc.get("tracks_total"), 9, "gate.tracks_total")
    _require_eq(errs, gate_doc.get("tracks_passed"), 9, "gate.tracks_passed")
    _require_eq(errs, gate_doc.get("transitive_pins_verified"), EXPECTED_TRANSITIVE_PIN_COUNT, "gate.pins")
    tracks = gate_doc.get("tracks")
    if not isinstance(tracks, dict):
        _err(errs, "gate.tracks must be dict")
        return errs
    for tid in EXPECTED_TRACKS:
        if tid not in tracks:
            _err(errs, "gate.tracks missing " + tid)
            continue
        t_entry = tracks[tid]
        if not isinstance(t_entry, dict):
            _err(errs, "gate.tracks." + tid + " must be dict")
            continue
        _require_eq(errs, t_entry.get("status"), "PASS", "gate.tracks." + tid + ".status")
        _require_eq(errs, t_entry.get("rc"), 0, "gate.tracks." + tid + ".rc")
        if t_entry.get("validator_errors"):
            _err(errs, "gate.tracks." + tid + " has validator_errors")
    return errs


def main():
    if len(sys.argv) != 3:
        sys.stderr.write("Usage: w85_gate_validator.py <track_or_GATE> <json_path>\n")
        return 2
    kind = sys.argv[1]
    with open(sys.argv[2], "r", encoding="utf-8") as fh:
        doc = json.load(fh)
    if kind == "GATE":
        errs = validate_unified_gate(doc)
    else:
        errs = validate_track(kind, doc)
    if errs:
        for e in errs:
            sys.stderr.write("FAIL: " + e + "\n")
        return 1
    sys.stdout.write("OK: " + kind + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
