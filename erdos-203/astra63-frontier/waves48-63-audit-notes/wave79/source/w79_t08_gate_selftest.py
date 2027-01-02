#!/usr/bin/env python3
"""Wave 79 Track 8: Hardened Self-Test Suite for w79_gate_validator.

Imports w79_gate_validator directly -- zero duplicate validator logic.
Runs >= 45 negative mock-failure tests (all 31 W78 structural negatives plus
semantic contract, bool-as-int spoof, and strict release-command negatives)
and positive controls for every track T01..T09.

AST invariants: 0 float literals, 0 assert statements, 0 ast.Div nodes.
"""
import json
import pathlib
import sys

_HERE = str(pathlib.Path(__file__).resolve().parent)
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import w79_gate_validator as gv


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
    return rec


def _make_valid_json(track_id):
    return json.dumps(_make_valid_record(track_id))


def _make_valid_cmd_map():
    return {
        tid: ["python3", "-B", "-O", gv.EXPECTED_SCRIPTS[tid]]
        for tid in gv.EXPECTED_TRACKS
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


def run_selftest():
    errors = []

    # ------------------------------------------------------------------
    # 1. All 27 W78 track structural negative tests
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

    w78_track_negatives = [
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
    # 2. Semantic contract negative tests (>= 14 required; 17 here)
    # ------------------------------------------------------------------
    semantic_negatives = [
        ("sem_t06_periods_closed_zero", "T06", 0, _mutate_record("T06", periods_closed=0), ""),
        ("sem_t03_covers_verified_zero", "T03", 0, _mutate_record("T03", covers_verified=0), ""),
        ("sem_t01_shapes_checked_too_low", "T01", 0, _mutate_record("T01", shapes_checked=60), ""),
        ("sem_t01_centered_eliminated_too_high", "T01", 0, _mutate_record("T01", centered_eliminated=62), ""),
        ("sem_t02_unrelated_only_checks", "T02", 0, _mutate_record("T02", checks={"unrelated": True}), ""),
        ("sem_t03_missing_required_check_key", "T03", 0, _drop_check_key("T03", "ap_slope_rigidity_verified"), ""),
        ("sem_t07_pari_gp_used_true", "T07", 0, _mutate_record("T07", pari_gp_used=True), ""),
        ("sem_t06_private_w62_688_accessed_true", "T06", 0, _mutate_record("T06", private_w62_688_accessed=True), ""),
        ("sem_t04_b1_b5_all_open_false", "T04", 0, _mutate_record("T04", b1_b5_all_open=False), ""),
        ("sem_t05_capacity_rows_short", "T05", 0, _mutate_record("T05", capacity_rows_verified=6143), ""),
        ("sem_t07_malformed_certs_rejected_short", "T07", 0, _mutate_record("T07", malformed_certs_rejected=11), ""),
        ("sem_t09_private_queue_leaks_nonzero", "T09", 0, _mutate_record("T09", private_queue_leaks=1), ""),
        ("sem_t08_neg_tests_rejected_short", "T08", 0, _mutate_record("T08", neg_tests_rejected=44), ""),
        ("sem_t08_bool_true_as_int_count", "T08", 0, _mutate_record("T08", neg_tests_rejected=True), ""),
        ("sem_t09_bool_false_as_int_count", "T09", 0, _mutate_record("T09", private_queue_leaks=False), ""),
        ("sem_t04_missing_int_floor_field", "T04", 0, _drop_record_key("T04", "q13_cases_checked"), ""),
        ("sem_t07_missing_exact_bool_field", "T07", 0, _drop_record_key("T07", "pari_gp_used"), ""),
        ("sem_unknown_track_contract", "T99", 0, json.dumps({
            "track": "T99",
            "status": "PASS",
            "skipped": [],
            "errors": [],
            "checks": {"ok": True},
        }), ""),
    ]

    track_negative_cases = w78_track_negatives + semantic_negatives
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
    # 3. Release-mode contract negative tests (4 W78 + 5 strict W79 = 9)
    # ------------------------------------------------------------------
    base_cmds = _make_valid_cmd_map()
    missing_b_cmds = dict(base_cmds)
    missing_b_cmds["T01"] = ["python3", "-O", gv.EXPECTED_SCRIPTS["T01"]]
    missing_o_cmds = dict(base_cmds)
    missing_o_cmds["T02"] = ["python3", "-B", gv.EXPECTED_SCRIPTS["T02"]]
    wrong_script_cmds = dict(base_cmds)
    wrong_script_cmds["T03"] = ["python3", "-B", "-O", "wrong_script_name.py"]
    missing_flag_t06_cmds = dict(base_cmds)
    missing_flag_t06_cmds["T06"] = ["python3", "-B", "-O", gv.EXPECTED_SCRIPTS["T06"]]
    nonadj_flag_t07_cmds = dict(base_cmds)
    nonadj_flag_t07_cmds["T07"] = [
        "python3", "-B", "-O", gv.EXPECTED_SCRIPTS["T07"], "--count", "1", "--unused", "25",
    ]
    missing_flag_t07_cmds = dict(base_cmds)
    missing_flag_t07_cmds["T07"] = ["python3", "-B", "-O", gv.EXPECTED_SCRIPTS["T07"]]
    partial_executed = [t for t in gv.EXPECTED_TRACKS if t != "T02"]
    dup_executed = list(gv.EXPECTED_TRACKS) + ["T07"]

    release_negative_cases = [
        ("release_nonempty_skipped", list(gv.EXPECTED_TRACKS), ["T02_HEAVY_45_RESIDUALS"], list(gv.EXPECTED_TRACKS), base_cmds, None),
        ("release_missing_track", partial_executed, [], list(gv.EXPECTED_TRACKS), base_cmds, None),
        ("release_missing_required_flag_t06", list(gv.EXPECTED_TRACKS), [], list(gv.EXPECTED_TRACKS), missing_flag_t06_cmds, {"T06": ("--run-public-85",)}),
        ("release_missing_required_flag_t07", list(gv.EXPECTED_TRACKS), [], list(gv.EXPECTED_TRACKS), missing_flag_t07_cmds, {"T07": ("--count", "25")}),
        ("release_nonadjacent_flag_pair", list(gv.EXPECTED_TRACKS), [], list(gv.EXPECTED_TRACKS), nonadj_flag_t07_cmds, {"T07": ("--count", "25")}),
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
    # 4. Positive controls for every track T01..T09 + release contract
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

    # ------------------------------------------------------------------
    # 5. AST 0/0/0 + LF-only checks on validator & selftest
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

    total_neg = len(track_negative_cases) + len(release_negative_cases)
    zero_spoof_names = ("sem_t06_periods_closed_zero", "sem_t03_covers_verified_zero")
    zero_spoof_rejected = all(n in rejected for n in zero_spoof_names)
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
            "semantic_zero_count_spoof_rejected": zero_spoof_rejected,
            "shared_production_validator_imported": True,
            "release_mode_contract_ok": release_positive_ok is True,
            "validator_ast_0_0_0": validator_ast == {"floats": 0, "asserts": 0, "divs": 0},
            "selftest_ast_0_0_0": selftest_ast == {"floats": 0, "asserts": 0, "divs": 0},
        },
        "neg_tests_rejected": len(rejected),
        "neg_tests_total": total_neg,
        "w78_structural_negatives": len(w78_track_negatives) + 4,
        "semantic_and_contract_negatives": len(semantic_negatives) + (len(release_negative_cases) - 4),
        "positive_controls_accepted": positive_accepted,
        "validator_module": str(pathlib.Path(gv.__file__).resolve()),
        "validator_ast": validator_ast,
        "selftest_ast": selftest_ast,
    }
    print(json.dumps(summary))
    return 0 if status == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(run_selftest())
