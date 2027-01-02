"""Wave 86 hardened unified gate validator (AST 0/0/0, binds period IDs & exact Fraction arithmetic)."""
from fractions import Fraction
import json
import sys

EXPECTED_REPO_HEAD = "a433e534a5a64e7676dff765343410f8248e9124"
EXPECTED_DEFAULT_BRANCH_HEAD = "b4437020f3761252f5f7538008176fa3496f2009"
EXPECTED_GATE_LABEL = "W86_UNIFIED_GATE_AUDIT_ALL_TRACKS"
EXPECTED_CENSUS_SHA256 = "fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d"
EXPECTED_TRACKS = ("T01", "T02", "T03", "T04", "T05", "T06", "T07", "T08", "T09")
EXPECTED_TRANSITIVE_PIN_COUNT = 970
EXPECTED_T01_12_IDS = (
    10071600,
    10940160,
    10741500,
    10884720,
    10064340,
    10441200,
    10082160,
    10684080,
    10553400,
    10187100,
    10177200,
    10414800,
)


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


def _parse_frac(errs, val, label):
    if not isinstance(val, str):
        _err(errs, label + ": expected fraction string")
        return None
    try:
        return Fraction(val)
    except Exception as exc:
        _err(errs, label + ": invalid fraction " + str(exc))
        return None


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
        _require_bool_true(errs, checks, k, "T01.checks")
    _require_eq(errs, doc.get("census_sha256"), EXPECTED_CENSUS_SHA256, "T01.census_sha256")
    _require_eq(errs, doc.get("census_occurrences"), 49240, "T01.census_occurrences")

    counts = doc.get("counts")
    if not isinstance(counts, dict):
        _err(errs, "T01.counts missing")
        return errs
    _require_eq(errs, counts.get("public_ge100_total"), 557, "T01.counts.total")
    _require_eq(errs, counts.get("prior_39"), 39, "T01.counts.prior_39")
    _require_eq(errs, counts.get("attempted_12"), 12, "T01.counts.attempted_12")
    _require_eq(errs, counts.get("newly_excluded_count"), 12, "T01.counts.newly_excluded")
    _require_eq(errs, counts.get("cumulative_excluded"), 51, "T01.counts.cumulative")
    _require_eq(errs, counts.get("remaining_open"), 506, "T01.counts.remaining_open")
    _require_eq(errs, counts.get("uncertified_mr_count"), 0, "T01.counts.uncertified_mr")
    if isinstance(counts.get("cumulative_excluded"), int) and isinstance(counts.get("remaining_open"), int):
        _require_eq(errs, counts["cumulative_excluded"] + counts["remaining_open"], 557, "T01.51_plus_506")

    # Bind prior 39 cohort counts + promoted 4 IDs + 12 new IDs
    expected_cohorts = {
        "W82_W83": 13,
        "W84_SOURCE": 10,
        "W84_COUNCIL_MW": 2,
        "W85_T01": 10,
        "W85_COUNCIL_PROMOTED": 4,
    }
    cohorts = doc.get("prior_39_cohorts")
    if not isinstance(cohorts, dict) or cohorts != expected_cohorts:
        _err(errs, "T01.prior_39_cohorts mismatch: expected exact 5-cohort counts totaling 39")
    elif sum(cohorts.values()) != 39:
        _err(errs, "T01.prior_39_cohorts sum != 39")
    promoted_4 = doc.get("promoted_4_verified")
    expected_promoted_4 = {10137600, 10173240, 10339560, 10852380}
    if not isinstance(promoted_4, list) or len(promoted_4) != 4:
        _err(errs, "T01.promoted_4_verified must have length 4")
    else:
        p4_ids = set()
        for entry in promoted_4:
            if not isinstance(entry, dict) or entry.get("strict") is not True or not isinstance(entry.get("L"), int):
                _err(errs, "T01.promoted_4_verified invalid entry")
            else:
                p4_ids.add(entry["L"])
        if p4_ids != expected_promoted_4:
            _err(errs, "T01.promoted_4_verified IDs mismatch")
    prior_ids = set(expected_promoted_4)

    # Bind exact 12 results and exact Fraction arithmetic on every row
    results = doc.get("results")
    if not isinstance(results, list) or len(results) != 12:
        _err(errs, "T01.results must have length 12")
    else:
        seen_new = []
        for idx, row in enumerate(results):
            if not isinstance(row, dict):
                _err(errs, "T01.results[" + str(idx) + "] not dict")
                continue
            pid = row.get("L")
            seen_new.append(pid)
            if pid in prior_ids:
                _err(errs, "T01.results[" + str(idx) + "] overlaps prior_39: " + str(pid))
            _require_bool_true(errs, row, "gcd_routes_match", "T01.row." + str(pid))
            _require_bool_true(errs, row, "excluded", "T01.row." + str(pid))
            am = _parse_frac(errs, row.get("additive_mass"), "T01.row." + str(pid) + ".additive_mass")
            bs = _parse_frac(errs, row.get("block_saving"), "T01.row." + str(pid) + ".block_saving")
            kb = _parse_frac(errs, row.get("known_block_bound"), "T01.row." + str(pid) + ".known_block_bound")
            rt = _parse_frac(errs, row.get("residual_tail_bound"), "T01.row." + str(pid) + ".residual_tail_bound")
            tb = _parse_frac(errs, row.get("total_upper_bound"), "T01.row." + str(pid) + ".total_upper_bound")
            mg = _parse_frac(errs, row.get("margin"), "T01.row." + str(pid) + ".margin")
            if None not in (am, bs, kb, rt, tb, mg):
                if am - bs != kb:
                    _err(errs, "T01.row." + str(pid) + ": additive_mass - block_saving != known_block_bound")
                if kb + rt != tb:
                    _err(errs, "T01.row." + str(pid) + ": known_block_bound + residual_tail != total_upper_bound")
                if Fraction(1, 1) - tb != mg:
                    _err(errs, "T01.row." + str(pid) + ": 1 - total_upper_bound != margin")
                if tb >= Fraction(1, 1) or mg <= Fraction(0, 1):
                    _err(errs, "T01.row." + str(pid) + ": total_upper_bound not strictly < 1")
        if set(seen_new) != set(EXPECTED_T01_12_IDS) or len(seen_new) != 12:
            _err(errs, "T01.results period IDs do not match expected 12 council priority IDs")

    gov = doc.get("governance")
    if not isinstance(gov, dict):
        _err(errs, "T01.governance missing")
    else:
        _require_eq(errs, gov.get("pr_2"), "HOLD", "T01.gov.pr_2")
        _require_eq(errs, gov.get("issue_3"), "OPEN", "T01.gov.issue_3")
        _require_eq(errs, gov.get("issue_4"), "OPEN", "T01.gov.issue_4")
        _require_eq(errs, gov.get("erdos_203_status"), "OPEN", "T01.gov.erdos_203")
        _require_eq(errs, gov.get("default_branch"), EXPECTED_DEFAULT_BRANCH_HEAD, "T01.gov.default_branch")
    return errs


def validate_t02(doc):
    errs = []
    if not _check_base(errs, doc, "T02"):
        return errs
    c = doc["checks"]
    st = c.get("selftest_triples")
    if not isinstance(st, dict) or st.get("count") != 4:
        _err(errs, "T02.selftest_triples.count must be 4")
    cen = c.get("census")
    if not isinstance(cen, dict):
        _err(errs, "T02.census missing")
    else:
        _require_eq(errs, cen.get("public_ge100_targets"), 557, "T02.census.total")
        _require_eq(errs, cen.get("sha256"), EXPECTED_CENSUS_SHA256, "T02.census.sha256")
        _require_eq(errs, cen.get("occurrences"), 49240, "T02.census.occ")
        _require_eq(errs, cen.get("baseline_certified_exclusions"), 39, "T02.census.excl39")
        _require_eq(errs, cen.get("open_targets"), 518, "T02.census.open518")
        _require_eq(errs, cen.get("hard_nonpositive_top16"), 242, "T02.census.hard242")
    cart = c.get("cartesian_only_packing")
    if not isinstance(cart, dict):
        _err(errs, "T02.cartesian_only_packing missing")
    else:
        _require_eq(errs, cart.get("remaining_known_only_screens"), 98, "T02.cart.98")
    enh = c.get("enhanced_noncartesian_packing")
    if not isinstance(enh, dict):
        _err(errs, "T02.enhanced_noncartesian_packing missing")
    else:
        _require_eq(errs, enh.get("total_enhanced_screens"), 133, "T02.enh.133")
        _require_eq(errs, enh.get("new_noncartesian_flips_count"), 35, "T02.enh.35")
        _require_eq(errs, enh.get("targets_improved_by_noncartesian_triples"), 242, "T02.enh.242")
        flips = enh.get("new_noncartesian_flips")
        if not isinstance(flips, list) or len(flips) != 35:
            _err(errs, "T02.enh.new_noncartesian_flips must have length 35")
        else:
            seen = set()
            for row in flips:
                pid = row.get("L")
                if pid in seen:
                    _err(errs, "T02.duplicate flip ID: " + str(pid))
                seen.add(pid)
                net = _parse_frac(errs, row.get("enhanced_net", row.get("net")), "T02.flip." + str(pid))
                if net is not None and net >= Fraction(1, 1):
                    _err(errs, "T02.flip." + str(pid) + " net not < 1")
    return errs


def validate_t03(doc):
    errs = []
    if not _check_base(errs, doc, "T03"):
        return errs
    c = doc["checks"]
    f1 = c.get("fix1_label_consistency")
    if not isinstance(f1, dict):
        _err(errs, "T03.fix1_label_consistency missing")
    else:
        _require_eq(errs, f1.get("pilot_L"), 10057320, "T03.f1.pilot_L")
        _require_eq(errs, f1.get("pilot_Q"), 2, "T03.f1.pilot_Q")
        _require_eq(errs, f1.get("pilot_primes"), 73, "T03.f1.pilot_primes")
        pr = f1.get("pilot_result")
        if not isinstance(pr, dict) or pr.get("status") != "INFEASIBLE":
            _err(errs, "T03.f1.pilot_result must be INFEASIBLE")
    f2 = c.get("fix2_exact_fraction")
    if not isinstance(f2, dict):
        _err(errs, "T03.fix2_exact_fraction missing")
    else:
        _require_eq(errs, f2.get("fiber_law_cases_verified"), 15, "T03.f2.fiber15")
        _require_eq(errs, f2.get("mixed_background_cases_verified"), 3, "T03.f2.mixed3")
    rc = c.get("regression_controls_35")
    if not isinstance(rc, dict):
        _err(errs, "T03.regression_controls_35 missing")
    else:
        _require_eq(errs, rc.get("verified_count"), 35, "T03.rc.35")
        _require_bool_true(errs, rc, "all_pass_q2", "T03.rc")
        _require_eq(errs, rc.get("new_exclusions_from_regression"), 0, "T03.rc.zero_new")
    sc = c.get("adaptive_open_518_scan")
    if not isinstance(sc, dict):
        _err(errs, "T03.adaptive_open_518_scan missing")
    else:
        _require_eq(errs, sc.get("open_targets"), 518, "T03.sc.open518")
        _require_eq(errs, sc.get("known_only_directional_screens"), 473, "T03.sc.dir473")
        _require_eq(errs, sc.get("overlap_with_cart98"), 98, "T03.sc.ov98")
        _require_eq(errs, sc.get("disjoint_from_cart98_count"), 375, "T03.sc.disj375")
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
        "duplicate_label_80_570_verified",
        "duplicate_label_zero_one_92_692_verified",
        "duplicate_label_9356_construction_checks_and_peer_verified",
        "q17_4330_c_only_membership_verified",
        "m6_w128_2136_deficit_verified",
        "ap_single_2040_92_0_verified",
        "q17_tie_fixed_lb_orbits_9_verified",
        "ap_two_residue_15564_1102_18_verified",
        "two_moduli_restricted_bounds_577143_705399_793583_verified",
    ):
        _require_bool_true(errs, checks, k, "T04.checks")
    dl = doc.get("duplicate_label_extension")
    if not isinstance(dl, dict):
        _err(errs, "T04.duplicate_label_extension missing")
    else:
        _require_eq(errs, dl.get("duplicate_cases"), 80, "T04.dl.cases80")
        _require_eq(errs, dl.get("duplicate_terms"), 570, "T04.dl.terms570")
        _require_eq(errs, dl.get("construction_samples"), 9356, "T04.dl.samples9356")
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
        "w83_t04_and_t06_math_pass_at_w86_head",
    ):
        _require_bool_true(errs, checks, k, "T05.checks")
    return errs


def validate_t06(doc):
    errs = []
    if not _check_base(errs, doc, "T06"):
        return errs
    checks = doc["checks"]
    for k in (
        "ast_0_0_0",
        "w83_t07_live_pass_at_w86_head",
        "s19_85_6081_2633_verified",
        "ge100_557_49240_10157_9169_verified",
        "historical_gaps_85_and_678_separated",
        "git_tracked_0_private_queue",
        "wave85_source_manifest_15_of_15",
        "wave85_review_manifest_83_of_83_plus_manifest",
        "wave85_total_99_files",
    ):
        _require_bool_true(errs, checks, k, "T06.checks")
    wm = doc.get("wave85_manifests")
    if not isinstance(wm, dict) or wm.get("total_wave85_files") != 99:
        _err(errs, "T06.wave85_manifests.total_wave85_files must be 99")
    return errs


def validate_t07(doc):
    errs = []
    if not _check_base(errs, doc, "T07"):
        return errs
    checks = doc["checks"]
    for k in (
        "ast_0_0_0",
        "w83_t09_math_and_manifests_pass_at_w86_head",
        "w83_t09_nested_integrity_verified",
        "strict_cert_schema_90_100_24_verified",
        "repo_head_is_a433e53",
        "zero_pycache",
        "wave82_83_84_85_manifests_8_of_8_present",
        "wave86_governance_strict",
    ):
        _require_bool_true(errs, checks, k, "T07.checks")
    gov = doc.get("governance")
    if not isinstance(gov, dict):
        _err(errs, "T07.governance missing")
    else:
        _require_eq(errs, gov.get("pr_2"), "HOLD", "T07.gov.pr_2")
        _require_eq(errs, gov.get("issue_3"), "OPEN", "T07.gov.issue_3")
        _require_eq(errs, gov.get("issue_4"), "OPEN", "T07.gov.issue_4")
        _require_eq(errs, gov.get("erdos_203"), "OPEN", "T07.gov.erdos_203")
        _require_eq(errs, gov.get("default_branch_head"), EXPECTED_DEFAULT_BRANCH_HEAD, "T07.gov.default_branch")
        _require_eq(errs, gov.get("pr_2_head"), EXPECTED_REPO_HEAD, "T07.gov.pr_2_head")
        _require_eq(errs, gov.get("observed_repo_head"), EXPECTED_REPO_HEAD, "T07.gov.observed_head")
        _require_eq(errs, gov.get("pycache_count"), 0, "T07.gov.pycache")
        _require_eq(errs, gov.get("private_w62_688_accessed"), False, "T07.gov.private")
    return errs


def validate_t08(doc):
    errs = []
    if not _check_base(errs, doc, "T08"):
        return errs
    total = doc.get("total_mocks")
    passed = doc.get("passed_mocks")
    if not isinstance(total, int) or total < 150:
        _err(errs, "T08.total_mocks must be int >= 150")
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
        "ge100_51_plus_506_eq_557",
        "t01_51_ids_disjoint_from_t02_35_noncart_flips",
        "census_sha256_consistent_t01_t02",
        "census_49240_consistent_t01_t02_t06",
        "governance_consistent_t01_t07",
        "transitive_pins_970_of_970_verified",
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
        sys.stderr.write("Usage: w86_gate_validator.py <track_or_GATE> <json_path>\n")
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
