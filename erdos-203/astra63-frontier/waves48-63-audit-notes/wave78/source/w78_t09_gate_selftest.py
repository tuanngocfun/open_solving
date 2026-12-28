#!/usr/bin/env python3
"""Wave 78 Track 9: Unified Self-Test Suite for w78_gate_validator.

Imports w78_gate_validator directly — zero duplicate validator logic.
AST invariants: 0 float literals, 0 assert statements, 0 ast.Div nodes.
"""
import json
import pathlib
import sys

_HERE = str(pathlib.Path(__file__).resolve().parent)
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import w78_gate_validator as gv


def _make_valid_json(track_id):
    return json.dumps({
        "track": track_id,
        "status": "PASS",
        "skipped": [],
        "errors": [],
        "checks": {"exact_identity": True},
    })


def _make_valid_cmd_map():
    return {
        "T01": ["python3", "-B", "-O", "w78_t01.py"],
        "T02": ["python3", "-B", "-O", "w78_t02.py"],
        "T03": ["python3", "-B", "-O", "w78_t03.py"],
        "T04": ["python3", "-B", "-O", "w78_t04.py"],
        "T05": ["python3", "-B", "-O", "w78_t05.py"],
        "T06": ["python3", "-B", "-O", "w78_t06.py", "--run-d1-gmp"],
        "T07": ["python3", "-B", "-O", "w78_t07.py"],
        "T08": ["python3", "-B", "-O", "w78_t08.py", "--run-50m"],
        "T09": ["python3", "-B", "-O", "w78_t09_gate_selftest.py"],
    }


def run_selftest():
    errors = []

    track_negative_cases = [
        (
            "pass_substring_with_fail_json_status",
            "T01",
            0,
            "PASS ALL CHECKS W6_ELIM W6_SURV\n" + json.dumps({
                "track": "T01",
                "status": "FAIL",
                "skipped": [],
                "errors": [],
                "checks": {"exact_identity": True},
            }),
            "PASS",
        ),
        (
            "non_json_stdout_with_pass_substring",
            "T08",
            0,
            "FAIL mathematical identity; PASS_LIVE_50M: 66/66 PASS_TOY_5000",
            "PASS",
        ),
        (
            "valid_json_only_on_stderr",
            "T01",
            0,
            "PASS",
            _make_valid_json("T01"),
        ),
        (
            "duplicate_json_summary_lines",
            "T02",
            0,
            _make_valid_json("T02") + "\n" + _make_valid_json("T02"),
            "",
        ),
        (
            "duplicate_json_keys_in_object",
            "T02",
            0,
            '{"track":"T02","status":"FAIL","status":"PASS","skipped":[],"errors":[],"checks":{"exact_identity":true}}',
            "",
        ),
        (
            "missing_required_key_track",
            "T03",
            0,
            json.dumps({
                "status": "PASS",
                "skipped": [],
                "errors": [],
                "checks": {"exact_identity": True},
            }),
            "",
        ),
        (
            "missing_required_key_status",
            "T03",
            0,
            json.dumps({
                "track": "T03",
                "skipped": [],
                "errors": [],
                "checks": {"exact_identity": True},
            }),
            "",
        ),
        (
            "missing_required_key_skipped",
            "T03",
            0,
            json.dumps({
                "track": "T03",
                "status": "PASS",
                "errors": [],
                "checks": {"exact_identity": True},
            }),
            "",
        ),
        (
            "missing_required_key_errors",
            "T03",
            0,
            json.dumps({
                "track": "T03",
                "status": "PASS",
                "skipped": [],
                "checks": {"exact_identity": True},
            }),
            "",
        ),
        (
            "missing_required_key_checks",
            "T03",
            0,
            json.dumps({
                "track": "T03",
                "status": "PASS",
                "skipped": [],
                "errors": [],
            }),
            "",
        ),
        (
            "wrong_stale_track_id",
            "T04",
            0,
            _make_valid_json("T05"),
            "",
        ),
        (
            "skipped_nonempty",
            "T09",
            0,
            json.dumps({
                "track": "T09",
                "status": "PASS",
                "skipped": ["T08_50M_LIVE_REPLAY"],
                "errors": [],
                "checks": {"exact_identity": True},
            }),
            "",
        ),
        (
            "errors_nonempty",
            "T06",
            0,
            json.dumps({
                "track": "T06",
                "status": "PASS",
                "skipped": [],
                "errors": ["hensel_lift_mismatch"],
                "checks": {"exact_identity": True},
            }),
            "",
        ),
        (
            "nonzero_exit_code_with_pass_json",
            "T07",
            1,
            _make_valid_json("T07"),
            "",
        ),
        (
            "bool_returncode_with_pass_json",
            "T07",
            False,
            _make_valid_json("T07"),
            "",
        ),
        (
            "malformed_json_line",
            "T05",
            0,
            '{"track":"T05","status":"PASS",}',
            "",
        ),
        (
            "json_array_instead_of_object",
            "T05",
            0,
            '["PASS"]',
            "",
        ),
        (
            "skipped_wrong_type",
            "T08",
            0,
            json.dumps({
                "track": "T08",
                "status": "PASS",
                "skipped": "none",
                "errors": [],
                "checks": {"exact_identity": True},
            }),
            "",
        ),
        (
            "errors_wrong_type",
            "T08",
            0,
            json.dumps({
                "track": "T08",
                "status": "PASS",
                "skipped": [],
                "errors": "none",
                "checks": {"exact_identity": True},
            }),
            "",
        ),
        (
            "status_with_extra_text",
            "T08",
            0,
            json.dumps({
                "track": "T08",
                "status": "PASS_WITH_WARNINGS",
                "skipped": [],
                "errors": [],
                "checks": {"exact_identity": True},
            }),
            "",
        ),
        (
            "checks_entry_false",
            "T07",
            0,
            json.dumps({
                "track": "T07",
                "status": "PASS",
                "skipped": [],
                "errors": [],
                "checks": {"ok": False},
            }),
            "",
        ),
        (
            "checks_entry_int_one",
            "T07",
            0,
            json.dumps({
                "track": "T07",
                "status": "PASS",
                "skipped": [],
                "errors": [],
                "checks": {"ok": 1},
            }),
            "",
        ),
        (
            "checks_entry_string_true",
            "T07",
            0,
            json.dumps({
                "track": "T07",
                "status": "PASS",
                "skipped": [],
                "errors": [],
                "checks": {"ok": "true"},
            }),
            "",
        ),
        (
            "checks_entry_none",
            "T07",
            0,
            json.dumps({
                "track": "T07",
                "status": "PASS",
                "skipped": [],
                "errors": [],
                "checks": {"ok": None},
            }),
            "",
        ),
        (
            "checks_empty_dict",
            "T07",
            0,
            json.dumps({
                "track": "T07",
                "status": "PASS",
                "skipped": [],
                "errors": [],
                "checks": {},
            }),
            "",
        ),
        (
            "checks_wrong_type_list",
            "T07",
            0,
            json.dumps({
                "track": "T07",
                "status": "PASS",
                "skipped": [],
                "errors": [],
                "checks": ["ok"],
            }),
            "",
        ),
        (
            "checks_empty_key_name",
            "T07",
            0,
            json.dumps({
                "track": "T07",
                "status": "PASS",
                "skipped": [],
                "errors": [],
                "checks": {"": True},
            }),
            "",
        ),
    ]

    rejected = []
    for name, expected_track, rc, out, err in track_negative_cases:
        try:
            gv.validate_track_result(expected_track, rc, out, err, require_empty_skipped=True)
            errors.append(f"negative_case_not_rejected:{name}")
        except gv.GateValidationError:
            rejected.append(name)

    base_cmds = _make_valid_cmd_map()
    missing_d1_cmds = dict(base_cmds)
    missing_d1_cmds["T06"] = ["python3", "-B", "-O", "w78_t06.py"]
    missing_50m_cmds = dict(base_cmds)
    missing_50m_cmds["T08"] = ["python3", "-B", "-O", "w78_t08.py"]
    partial_executed = [t for t in gv.EXPECTED_TRACKS if t != "T02"]

    release_negative_cases = [
        ("release_nonempty_skipped", list(gv.EXPECTED_TRACKS), ["T02_HEAVY_45_RESIDUALS"], list(gv.EXPECTED_TRACKS), base_cmds),
        ("release_missing_track", partial_executed, [], list(gv.EXPECTED_TRACKS), base_cmds),
        ("release_missing_run_d1_gmp_flag", list(gv.EXPECTED_TRACKS), [], list(gv.EXPECTED_TRACKS), missing_d1_cmds),
        ("release_missing_run_50m_flag", list(gv.EXPECTED_TRACKS), [], list(gv.EXPECTED_TRACKS), missing_50m_cmds),
    ]
    for name, exec_t, skip_t, exp_t, cmap in release_negative_cases:
        try:
            gv.validate_release_mode_contract(exec_t, skip_t, exp_t, cmap)
            errors.append(f"release_negative_case_not_rejected:{name}")
        except gv.GateValidationError:
            rejected.append(name)

    positive_accepted = 0
    for track_id in gv.EXPECTED_TRACKS:
        try:
            gv.validate_track_result(track_id, 0, _make_valid_json(track_id), "ignored stderr", require_empty_skipped=True)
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
    status = "PASS" if len(errors) == 0 else "FAIL"
    summary = {
        "track": "T09",
        "status": status,
        "skipped": [],
        "errors": errors,
        "checks": {
            "shared_production_validator_imported": True,
            "structured_json_only_validator": True,
            "zero_substring_pass_checks": True,
            "negative_cases_all_rejected": len(rejected) == total_neg,
            "positive_controls_all_accepted": positive_accepted == len(gv.EXPECTED_TRACKS),
            "release_mode_contract_ok": release_positive_ok is True,
            "validator_ast_0_0_0": validator_ast == {"floats": 0, "asserts": 0, "divs": 0},
            "selftest_ast_0_0_0": selftest_ast == {"floats": 0, "asserts": 0, "divs": 0},
        },
        "negative_cases_rejected": len(rejected),
        "negative_cases_total": total_neg,
        "positive_controls_accepted": positive_accepted,
        "validator_module": str(pathlib.Path(gv.__file__).resolve()),
        "validator_ast": validator_ast,
        "selftest_ast": selftest_ast,
    }
    print(json.dumps(summary))
    return 0 if status == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(run_selftest())
