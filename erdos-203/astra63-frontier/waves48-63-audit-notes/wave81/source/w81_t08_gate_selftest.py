#!/usr/bin/env python3
"""Wave 81 Track 8: Hardened Self-Test Suite for w81_gate_validator.

Imports w81_gate_validator directly -- zero duplicate validator logic.
Runs >= 90 negative mock-failure tests including:
- All 27 W78/W79/W80 structural negatives
- Semantic contract negatives across T01..T09
- ALL 9 Wave 80 Council report_consistency.py gaps (8 per-track contradictions
  mapped to W81 tracks + 1 nested outer contradiction)
- Cross-field sum/equality invariants (T02 strata sum 7, q<=307 sum 409,
  T08 neg_tests_rejected == neg_tests_total)
- Release-mode contract negatives (9)
- Outer-dispatch failure & aggregate-reconciliation negatives (18)
Uses genuine full-shaped positive track records in _make_valid_dispatch() with
EXPECTED_PINS = 450.

AST invariants: 0 float literals, 0 assert statements, 0 ast.Div nodes.
"""
import copy
import json
import pathlib
import sys

_HERE = str(pathlib.Path(__file__).resolve().parent)
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import w81_gate_validator as gv

EXPECTED_HEAD = "d8b90c1ecadac036fc0fdc9e2e0626ac85fd5b8e"
EXPECTED_PINS = 450


def _make_valid_record(track_id):
    contract = gv.TRACK_CONTRACTS[track_id]
    checks = {name: True for name in contract["required_checks"]}
    rec = {
        "track": track_id,
        "status": "PASS",
        "skipped": [],
        "errors": [],
        "checks": checks,
    }
    for field, bounds in contract["int_floors"].items():
        rec[field] = bounds[0]
    for field, val in contract["exact_bools"].items():
        rec[field] = val
    for field, val in contract["exact_strings"].items():
        rec[field] = val
    if track_id == "T02":
        rec["strata_eliminated_at_w5_w6"] = 7
        rec["strata_remaining_after_w6"] = 0
        rec["q_le_307_eliminated_at_w5_w6"] = 409
        rec["q_le_307_remaining_after_w6"] = 0
    return rec


def _make_valid_json(track_id):
    return json.dumps(_make_valid_record(track_id))


def _make_valid_cmd_map():
    return {
        tid: ["python3", "-B", "-O", gv.EXPECTED_SCRIPTS[tid]]
        for tid in gv.EXPECTED_TRACKS
    }


def _make_valid_dispatch():
    return {
        "preflight": "PASS",
        "head": EXPECTED_HEAD,
        "pins_verified": EXPECTED_PINS,
        "neg_tests": {"rejected": 17, "total": 17},
        "unified_gate": {
            "status": "PASS",
            "gate_label": gv.EXPECTED_GATE_LABEL,
            "skipped": [],
            "errors": [],
            "executed_tracks": list(gv.EXPECTED_TRACKS),
            "total_tracks": len(gv.EXPECTED_TRACKS),
            "passed_tracks": len(gv.EXPECTED_TRACKS),
            "failed_tracks": 0,
            "ast_all_0_0_0": True,
            "semantic_contracts_enforced": True,
            "tracks": {
                tid: _make_valid_record(tid)
                for tid in gv.EXPECTED_TRACKS
            },
        },
    }


def _mutate_record(track_id, **overrides):
    rec = _make_valid_record(track_id)
    for k, v in overrides.items():
        rec[k] = v
    return json.dumps(rec)


def _drop_record_key(track_id, key_to_drop):
    rec = _make_valid_record(track_id)
    del rec[key_to_drop]
    return json.dumps(rec)


def _drop_check_key(track_id, check_to_drop):
    rec = _make_valid_record(track_id)
    del rec["checks"][check_to_drop]
    return json.dumps(rec)


def _mutate_dispatch(mutator):
    obj = copy.deepcopy(_make_valid_dispatch())
    mutator(obj)
    return obj


def run_selftest():
    errors = []

    # ------------------------------------------------------------------
    # 1. All 27 W78/W79/W80 track structural negative tests
    # ------------------------------------------------------------------
    t01_fail = _mutate_record("T01", status="FAIL")
    t02_dup_key = json.dumps(_make_valid_record("T02"))
    t02_dup_key = t02_dup_key.replace('"status": "PASS"', '"status": "FAIL", "status": "PASS"', 1)

    t07_check_false = _mutate_record("T07", checks={
        **{k: True for k in gv.TRACK_CONTRACTS["T07"]["required_checks"]},
        "ok": False,
    })
    t07_check_int_one = _mutate_record("T07", checks={
        **{k: True for k in gv.TRACK_CONTRACTS["T07"]["required_checks"]},
        "ok": 1,
    })
    t07_check_str_true = _mutate_record("T07", checks={
        **{k: True for k in gv.TRACK_CONTRACTS["T07"]["required_checks"]},
        "ok": "true",
    })
    t07_check_none = _mutate_record("T07", checks={
        **{k: True for k in gv.TRACK_CONTRACTS["T07"]["required_checks"]},
        "ok": None,
    })
    t07_check_empty_key = _mutate_record("T07", checks={
        **{k: True for k in gv.TRACK_CONTRACTS["T07"]["required_checks"]},
        "": True,
    })

    structural_negatives = [
        ("pass_substring_with_fail_json_status", "T01", 0, "PASS ALL CHECKS W6_ELIM W6_SURV\n" + t01_fail, "PASS"),
        ("non_json_stdout_with_pass_substring", "T08", 0, "FAIL mathematical identity; PASS_LIVE_50M: 66/66 PASS_TOY_5000", "PASS"),
        ("valid_json_only_on_stderr", "T01", 0, "PASS", _make_valid_json("T01")),
        ("duplicate_json_summary_lines", "T02", 0, _make_valid_json("T02") + "\n" + _make_valid_json("T02"), ""),
        ("duplicate_json_keys_in_object", "T02", 0, t02_dup_key, ""),
        ("missing_required_key_track", "T03", 0, _drop_record_key("T03", "track"), ""),
        ("missing_required_key_status", "T03", 0, _drop_record_key("T03", "status"), ""),
        ("missing_required_key_skipped", "T03", 0, _drop_record_key("T03", "skipped"), ""),
        ("missing_required_key_errors", "T03", 0, _drop_record_key("T03", "errors"), ""),
        ("missing_required_key_checks", "T03", 0, _drop_record_key("T03", "checks"), ""),
        ("wrong_stale_track_id", "T04", 0, _make_valid_json("T05"), ""),
        ("skipped_nonempty", "T09", 0, _mutate_record("T09", skipped=["T08_50M_LIVE_REPLAY"]), ""),
        ("errors_nonempty", "T06", 0, _mutate_record("T06", errors=["hensel_lift_mismatch"]), ""),
        ("nonzero_exit_code_with_pass_json", "T07", 1, _make_valid_json("T07"), ""),
        ("bool_returncode_with_pass_json", "T07", False, _make_valid_json("T07"), ""),
        ("malformed_json_line", "T05", 0, '{"track":"T05","status":"PASS",}', ""),
        ("json_array_instead_of_object", "T05", 0, '["PASS"]', ""),
        ("skipped_wrong_type", "T08", 0, _mutate_record("T08", skipped="none"), ""),
        ("errors_wrong_type", "T08", 0, _mutate_record("T08", errors="none"), ""),
        ("status_with_extra_text", "T08", 0, _mutate_record("T08", status="PASS_WITH_WARNINGS"), ""),
        ("checks_entry_false", "T07", 0, t07_check_false, ""),
        ("checks_entry_int_one", "T07", 0, t07_check_int_one, ""),
        ("checks_entry_string_true", "T07", 0, t07_check_str_true, ""),
        ("checks_entry_none", "T07", 0, t07_check_none, ""),
        ("checks_empty_dict", "T07", 0, _mutate_record("T07", checks={}), ""),
        ("checks_wrong_type_list", "T07", 0, _mutate_record("T07", checks=["ok"]), ""),
        ("checks_empty_key_name", "T07", 0, t07_check_empty_key, ""),
    ]

    # ------------------------------------------------------------------
    # 2. Semantic contract negatives across T01..T09 (22 tests)
    # ------------------------------------------------------------------
    semantic_negatives = [
        ("sem_t01_inconsistent_strata_short", "T01", 0, _mutate_record("T01", inconsistent_strata_total=55), ""),
        ("sem_t01_strata_resultants_short", "T01", 0, _mutate_record("T01", strata_resultants_computed=55), ""),
        ("sem_t01_bool_as_factored_count", "T01", 0, _mutate_record("T01", strata_completely_factored=True), ""),
        ("sem_t01_max_gcd_bits_zero", "T01", 0, _mutate_record("T01", max_resultant_gcd_bits=0), ""),
        ("sem_t02_missing_required_check", "T02", 0, _drop_check_key("T02", "all_409_cases_tested"), ""),
        ("sem_t02_w4_consistent_strata_wrong", "T02", 0, _mutate_record("T02", w4_consistent_strata_total=6), ""),
        ("sem_t03_unrelated_only_checks", "T03", 0, _mutate_record("T03", checks={"unrelated": True}), ""),
        ("sem_t03_reciprocal_weights_false", "T03", 0, _mutate_record("T03", reciprocal_weights_6_8_9_enforced=False), ""),
        ("sem_t04_canonical_shapes_low", "T04", 0, _mutate_record("T04", canonical_shapes_checked=60), ""),
        ("sem_t04_canonical_shapes_high", "T04", 0, _mutate_record("T04", canonical_shapes_checked=62), ""),
        ("sem_t04_kernel_scope_false", "T04", 0, _mutate_record("T04", kernel_scope_edge_examples_verified=False), ""),
        ("sem_t05_q17_covers_zero", "T05", 0, _mutate_record("T05", q17_covers_verified=0), ""),
        ("sem_t05_b1_b5_all_open_false", "T05", 0, _mutate_record("T05", b1_b5_all_open=False), ""),
        ("sem_t06_capacity_rows_short", "T06", 0, _mutate_record("T06", capacity_rows_verified=6143), ""),
        ("sem_t06_missing_deficit_string", "T06", 0, _drop_record_key("T06", "w64_1411_deficit"), ""),
        ("sem_t07_periods_closed_zero", "T07", 0, _mutate_record("T07", periods_closed=0), ""),
        ("sem_t07_private_w62_688_accessed_true", "T07", 0, _mutate_record("T07", private_w62_688_accessed=True), ""),
        ("sem_t07_missing_exact_string_field", "T07", 0, _drop_record_key("T07", "worst_qtot"), ""),
        ("sem_t08_neg_tests_rejected_short", "T08", 0, _mutate_record("T08", neg_tests_rejected=89, neg_tests_total=89), ""),
        ("sem_t08_bool_true_as_int_count", "T08", 0, _mutate_record("T08", neg_tests_rejected=True), ""),
        ("sem_t09_bool_false_as_int_count", "T09", 0, _mutate_record("T09", private_queue_leaks=False), ""),
        ("sem_unknown_track_contract", "T99", 0, json.dumps({
            "track": "T99",
            "status": "PASS",
            "skipped": [],
            "errors": [],
            "checks": {"ok": True},
        }), ""),
    ]

    # ------------------------------------------------------------------
    # 3. Wave 80 Council report_consistency.py gaps (8 per-track cases)
    # ------------------------------------------------------------------
    council_track_negatives = [
        ("council_gap1_t04_exhaustive_rank_drop_keys_0", "T04", 0, _mutate_record("T04", exhaustive_proper_prime_rank_drop_keys=0), ""),
        ("council_gap2_t04_missing_vs_w76_keys_75", "T04", 0, _mutate_record("T04", missing_vs_w76_keys=75), ""),
        ("council_gap3_t03_v2zero_v3nonzero_survivors_1", "T03", 0, _mutate_record("T03", v2zero_v3nonzero_survivors=1), ""),
        ("council_gap4_t05_strict_drop_below_fixed_lb_0", "T05", 0, _mutate_record("T05", strict_drop_below_fixed_lb_orbits=0), ""),
        ("council_gap5_t06_m6_w64_unfiltered_bound_0", "T06", 0, _mutate_record("T06", m6_w64_unfiltered_bound=0), ""),
        ("council_gap6_t07_sum_of_exponents_0", "T07", 0, _mutate_record("T07", sum_of_exponents=0), ""),
        ("council_gap7_t08_neg_tests_total_missing", "T08", 0, _drop_record_key("T08", "neg_tests_total"), ""),
        ("council_gap8_t09_negative_schema_tests_rejected_0", "T09", 0, _mutate_record("T09", negative_schema_tests_rejected=0), ""),
    ]

    # ------------------------------------------------------------------
    # 4. Contradictory mathematical & cross-field negatives (14 tests)
    # ------------------------------------------------------------------
    contradictory_negatives = [
        ("contra_t02_strata_sum_mismatch", "T02", 0, _mutate_record("T02", strata_eliminated_at_w5_w6=5, strata_remaining_after_w6=1), ""),
        ("contra_t02_q_le_307_sum_mismatch", "T02", 0, _mutate_record("T02", q_le_307_eliminated_at_w5_w6=400, q_le_307_remaining_after_w6=8), ""),
        ("contra_t03_finite_roots_wrong", "T03", 0, _mutate_record("T03", finite_proper_prime_roots_eliminated=111), ""),
        ("contra_t03_residual_primes_wrong", "T03", 0, _mutate_record("T03", distinct_residual_primes_certified=91), ""),
        ("contra_t04_cubic_res_bits_wrong", "T04", 0, _mutate_record("T04", max_cubic_resultant_bits=76), ""),
        ("contra_t04_non_centered_1", "T04", 0, _mutate_record("T04", non_centered_exceptions=1), ""),
        ("contra_t05_ap_singleton_covers_1", "T05", 0, _mutate_record("T05", ap_singleton_full_covers=1), ""),
        ("contra_t05_mod289_consistent_1", "T05", 0, _mutate_record("T05", mod289_strict_consistent=1), ""),
        ("contra_t06_m6_w32_unfiltered_old", "T06", 0, _mutate_record("T06", m6_w32_unfiltered_bound=1034), ""),
        ("contra_t06_m6_w64_primitive_short", "T06", 0, _mutate_record("T06", m6_w64_primitive_bound=1411), ""),
        ("contra_t06_w64_1411_deficit_wrong", "T06", 0, _mutate_record("T06", w64_1411_deficit="0/1"), ""),
        ("contra_t07_worst_qtot_wrong", "T07", 0, _mutate_record("T07", worst_qtot="2/1"), ""),
        ("contra_t07_issue_3_closed", "T07", 0, _mutate_record("T07", issue_3="CLOSED"), ""),
        ("contra_t08_neg_total_mismatch", "T08", 0, _mutate_record("T08", neg_tests_rejected=90, neg_tests_total=95), ""),
        ("contra_t09_prior_pins_old_301", "T09", 0, _mutate_record("T09", prior_pins_unchanged=301), ""),
        ("contra_t09_w80_manifest_short", "T09", 0, _mutate_record("T09", w80_review_manifest_verified=73), ""),
        ("contra_t09_pocklington_nodes_short", "T09", 0, _mutate_record("T09", pocklington_nodes=99), ""),
        ("contra_t09_private_queue_leaks_1", "T09", 0, _mutate_record("T09", private_queue_leaks=1), ""),
    ]

    track_negative_cases = (
        structural_negatives
        + semantic_negatives
        + council_track_negatives
        + contradictory_negatives
    )
    rejected = []
    for name, expected_track, rc, out, err in track_negative_cases:
        try:
            gv.validate_track_result(
                expected_track,
                rc,
                out,
                err,
                require_empty_skipped=True,
                require_semantic_contract=True,
            )
            errors.append(f"negative_case_not_rejected:{name}")
        except gv.GateValidationError:
            rejected.append(name)

    # ------------------------------------------------------------------
    # 5. Release-mode contract negative tests (9 tests)
    # ------------------------------------------------------------------
    base_cmds = _make_valid_cmd_map()
    missing_b_cmds = dict(base_cmds)
    missing_b_cmds["T01"] = ["python3", "-O", gv.EXPECTED_SCRIPTS["T01"]]
    missing_o_cmds = dict(base_cmds)
    missing_o_cmds["T02"] = ["python3", "-B", gv.EXPECTED_SCRIPTS["T02"]]
    wrong_script_cmds = dict(base_cmds)
    wrong_script_cmds["T03"] = ["python3", "-B", "-O", "wrong_script_name.py"]
    missing_flag_t07_cmds = dict(base_cmds)
    missing_flag_t07_cmds["T07"] = ["python3", "-B", "-O", gv.EXPECTED_SCRIPTS["T07"]]
    nonadj_flag_t09_cmds = dict(base_cmds)
    nonadj_flag_t09_cmds["T09"] = [
        "python3", "-B", "-O", gv.EXPECTED_SCRIPTS["T09"], "--count", "1", "--unused", "25",
    ]
    missing_flag_t09_cmds = dict(base_cmds)
    missing_flag_t09_cmds["T09"] = ["python3", "-B", "-O", gv.EXPECTED_SCRIPTS["T09"]]
    partial_executed = [t for t in gv.EXPECTED_TRACKS if t != "T02"]
    dup_executed = list(gv.EXPECTED_TRACKS) + ["T07"]

    release_negative_cases = [
        ("release_nonempty_skipped", list(gv.EXPECTED_TRACKS), ["T02_HEAVY_45_RESIDUALS"], list(gv.EXPECTED_TRACKS), base_cmds, None),
        ("release_missing_track", partial_executed, [], list(gv.EXPECTED_TRACKS), base_cmds, None),
        ("release_missing_required_flag_t07", list(gv.EXPECTED_TRACKS), [], list(gv.EXPECTED_TRACKS), missing_flag_t07_cmds, {"T07": ("--run-public-85",)}),
        ("release_missing_required_flag_t09", list(gv.EXPECTED_TRACKS), [], list(gv.EXPECTED_TRACKS), missing_flag_t09_cmds, {"T09": ("--count", "25")}),
        ("release_nonadjacent_flag_pair", list(gv.EXPECTED_TRACKS), [], list(gv.EXPECTED_TRACKS), nonadj_flag_t09_cmds, {"T09": ("--count", "25")}),
        ("release_duplicate_executed_track", dup_executed, [], list(gv.EXPECTED_TRACKS), base_cmds, None),
        ("release_missing_B_flag", list(gv.EXPECTED_TRACKS), [], list(gv.EXPECTED_TRACKS), missing_b_cmds, None),
        ("release_missing_O_flag", list(gv.EXPECTED_TRACKS), [], list(gv.EXPECTED_TRACKS), missing_o_cmds, None),
        ("release_wrong_script_name", list(gv.EXPECTED_TRACKS), [], list(gv.EXPECTED_TRACKS), wrong_script_cmds, None),
    ]
    for name, exec_t, skip_t, exp_t, cmap, rflags in release_negative_cases:
        try:
            gv.validate_release_mode_contract(
                exec_t,
                skip_t,
                exp_t,
                cmap,
                required_flags_map=rflags,
            )
            errors.append(f"release_negative_case_not_rejected:{name}")
        except gv.GateValidationError:
            rejected.append(name)

    # ------------------------------------------------------------------
    # 6. Outer-dispatch negatives incl. Council gap 9 & aggregate counts
    # ------------------------------------------------------------------
    def _mutate_council_gap9(d):
        d["unified_gate"]["tracks"]["T03"]["v2zero_v3nonzero_survivors"] = 1
        d["unified_gate"]["tracks"]["T03"]["checks"]["zero_v2zero_v3nonzero_survivors"] = False

    def _mutate_outer_nested_missing_metric(d):
        del d["unified_gate"]["tracks"]["T07"]["sum_of_exponents"]

    outer_negative_cases = [
        ("outer_preflight_fail", _mutate_dispatch(lambda d: d.__setitem__("preflight", "FAIL"))),
        ("outer_head_mismatch", _mutate_dispatch(lambda d: d.__setitem__("head", "0" * 40))),
        ("outer_pins_mismatch", _mutate_dispatch(lambda d: d.__setitem__("pins_verified", EXPECTED_PINS - 1))),
        ("outer_neg_tests_short", _mutate_dispatch(lambda d: d.__setitem__("neg_tests", {"rejected": 16, "total": 17}))),
        ("outer_neg_tests_none", _mutate_dispatch(lambda d: d.__setitem__("neg_tests", None))),
        ("outer_ug_status_fail", _mutate_dispatch(lambda d: d["unified_gate"].__setitem__("status", "FAIL"))),
        ("outer_ug_label_wrong", _mutate_dispatch(lambda d: d["unified_gate"].__setitem__("gate_label", "W80_UNIFIED_GATE_RELEASE_ALL_TRACKS"))),
        ("outer_ug_skipped_nonempty", _mutate_dispatch(lambda d: d["unified_gate"].__setitem__("skipped", ["T07"]))),
        ("outer_ug_errors_nonempty", _mutate_dispatch(lambda d: d["unified_gate"].__setitem__("errors", ["fixture failure"]))),
        ("outer_ug_executed_tracks_missing", _mutate_dispatch(lambda d: d["unified_gate"].__setitem__("executed_tracks", list(gv.EXPECTED_TRACKS[:-1])))),
        ("outer_ug_total_tracks_wrong", _mutate_dispatch(lambda d: d["unified_gate"].__setitem__("total_tracks", 8))),
        ("outer_ug_passed_tracks_wrong", _mutate_dispatch(lambda d: d["unified_gate"].__setitem__("passed_tracks", 8))),
        ("outer_ug_failed_tracks_nonzero", _mutate_dispatch(lambda d: d["unified_gate"].__setitem__("failed_tracks", 1))),
        ("outer_ug_ast_false", _mutate_dispatch(lambda d: d["unified_gate"].__setitem__("ast_all_0_0_0", False))),
        ("outer_ug_semantic_false", _mutate_dispatch(lambda d: d["unified_gate"].__setitem__("semantic_contracts_enforced", False))),
        ("outer_ug_track_status_fail", _mutate_dispatch(lambda d: d["unified_gate"]["tracks"]["T05"].__setitem__("status", "FAIL"))),
        ("outer_ug_tracks_missing_key", _mutate_dispatch(lambda d: d["unified_gate"]["tracks"].pop("T09"))),
        ("council_gap9_outer_nested_contradiction_t03", _mutate_dispatch(_mutate_council_gap9)),
        ("outer_nested_missing_metric_t07", _mutate_dispatch(_mutate_outer_nested_missing_metric)),
        ("outer_nested_minimal_stub_rejected", _mutate_dispatch(lambda d: d["unified_gate"]["tracks"].__setitem__("T01", {"status": "PASS", "script": gv.EXPECTED_SCRIPTS["T01"], "checks_passed": 3, "elapsed_ms": 0}))),
    ]
    outer_rejected = []
    for name, payload in outer_negative_cases:
        try:
            gv.validate_outer_dispatch_result(payload, EXPECTED_HEAD, EXPECTED_PINS)
            errors.append(f"outer_negative_case_not_rejected:{name}")
        except gv.GateValidationError:
            rejected.append(name)
            outer_rejected.append(name)

    # ------------------------------------------------------------------
    # 7. Positive controls for T01..T09, release contract & outer dispatch
    # ------------------------------------------------------------------
    positive_accepted = 0
    for track_id in gv.EXPECTED_TRACKS:
        try:
            gv.validate_track_result(
                track_id,
                0,
                _make_valid_json(track_id),
                "ignored stderr",
                require_empty_skipped=True,
                require_semantic_contract=True,
            )
            positive_accepted += 1
        except gv.GateValidationError as exc:
            errors.append(f"positive_case_rejected:{track_id}:{exc}")

    try:
        release_positive_ok = gv.validate_release_mode_contract(
            list(gv.EXPECTED_TRACKS),
            [],
            list(gv.EXPECTED_TRACKS),
            base_cmds,
        )
    except gv.GateValidationError as exc:
        release_positive_ok = False
        errors.append(f"release_positive_rejected:{exc}")

    try:
        outer_positive_ok = gv.validate_outer_dispatch_result(
            _make_valid_dispatch(), EXPECTED_HEAD, EXPECTED_PINS
        )
    except gv.GateValidationError as exc:
        outer_positive_ok = False
        errors.append(f"outer_positive_rejected:{exc}")

    # ------------------------------------------------------------------
    # 8. AST 0/0/0 + LF-only checks on validator & selftest
    # ------------------------------------------------------------------
    try:
        validator_ast = gv.validate_ast_invariants(pathlib.Path(gv.__file__).resolve())
    except gv.GateValidationError as exc:
        validator_ast = {"floats": -1, "asserts": -1, "divs": -1}
        errors.append(f"validator_ast_failed:{exc}")

    try:
        selftest_ast = gv.validate_ast_invariants(pathlib.Path(__file__).resolve())
    except gv.GateValidationError as exc:
        selftest_ast = {"floats": -1, "asserts": -1, "divs": -1}
        errors.append(f"selftest_ast_failed:{exc}")

    total_neg = len(track_negative_cases) + len(release_negative_cases) + len(outer_negative_cases)
    council_names = tuple(item[0] for item in council_track_negatives) + (
        "council_gap9_outer_nested_contradiction_t03",
    )
    council_all_closed = all(n in rejected for n in council_names)
    outer_ok = (len(outer_rejected) == len(outer_negative_cases)) and (outer_positive_ok is True)
    ast_ok = (
        validator_ast == {"floats": 0, "asserts": 0, "divs": 0}
        and selftest_ast == {"floats": 0, "asserts": 0, "divs": 0}
    )

    status = "PASS" if len(errors) == 0 else "FAIL"
    summary = {
        "track": "T08",
        "status": status,
        "skipped": [],
        "errors": errors,
        "checks": {
            "ast_0_0_0": ast_ok,
            "all_negative_mocks_rejected": len(rejected) == total_neg,
            "all_positive_controls_accepted": positive_accepted == len(gv.EXPECTED_TRACKS),
            "all_9_council_consistency_gaps_closed": council_all_closed,
            "outer_dispatch_nested_revalidation_verified": outer_ok,
            "shared_production_validator_imported": True,
            "release_mode_contract_ok": release_positive_ok is True,
            "validator_ast_0_0_0": validator_ast == {"floats": 0, "asserts": 0, "divs": 0},
            "selftest_ast_0_0_0": selftest_ast == {"floats": 0, "asserts": 0, "divs": 0},
        },
        "neg_tests_total": total_neg,
        "neg_tests_rejected": len(rejected),
        "structural_negatives": len(structural_negatives),
        "semantic_negatives": len(semantic_negatives),
        "council_gap_negatives": len(council_names),
        "contradictory_outcome_negatives": len(contradictory_negatives),
        "release_mode_negatives": len(release_negative_cases),
        "outer_dispatch_negatives": len(outer_negative_cases),
        "positive_controls_accepted": positive_accepted,
        "outer_dispatch_positive_accepted": outer_positive_ok is True,
        "expected_head": EXPECTED_HEAD,
        "expected_pins": EXPECTED_PINS,
        "validator_module": str(pathlib.Path(gv.__file__).resolve()),
        "validator_ast": validator_ast,
        "selftest_ast": selftest_ast,
    }
    print(json.dumps(summary))
    return 0 if status == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(run_selftest())
