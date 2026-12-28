#!/usr/bin/env python3
"""Wave 77 Track 9: Strict Structured-JSON-Only Gate Validator & Mock-Failure Rejection Suite.

AST invariants: 0 float literals, 0 assert statements, 0 ast.Div nodes.
Zero substring PASS checks in validator logic.
"""
import ast
import json
import pathlib
import sys

REQUIRED_KEYS = ("track", "status", "skipped", "errors", "checks")
EXPECTED_TRACKS = ("T01", "T02", "T03", "T04", "T05", "T06", "T07", "T08", "T09")


class GateValidationError(Exception):
    """Raised whenever a track result violates the fail-closed JSON contract."""


def _no_duplicate_keys_hook(pairs):
    obj = {}
    for k, v in pairs:
        if k in obj:
            raise GateValidationError(f"duplicate_json_key:{k}")
        obj[k] = v
    return obj


def _parse_single_json_object(stdout_text):
    if not isinstance(stdout_text, str):
        raise GateValidationError("stdout_not_str")
    json_objects = []
    for raw_line in stdout_text.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith("{") or line.startswith("["):
            try:
                parsed = json.loads(line, object_pairs_hook=_no_duplicate_keys_hook)
            except GateValidationError:
                raise
            except json.JSONDecodeError as exc:
                raise GateValidationError(f"malformed_json:{exc.msg}") from exc
            json_objects.append(parsed)
    if len(json_objects) == 0:
        raise GateValidationError("missing_json_summary_line")
    if len(json_objects) > 1:
        raise GateValidationError(f"duplicate_json_summary_lines:{len(json_objects)}")
    obj = json_objects[0]
    if not isinstance(obj, dict):
        raise GateValidationError("json_summary_not_object")
    return obj


def validate_track_result(expected_track, returncode, stdout_text, stderr_text, require_strict_release=True):
    """Strictly validate one track execution using structured JSON on stdout ONLY.

    Never scans stdout or stderr for substring pass markers.
    """
    if not isinstance(returncode, int) or isinstance(returncode, bool):
        raise GateValidationError("invalid_returncode_type")
    if returncode != 0:
        raise GateValidationError(f"nonzero_exit_code:{returncode}")

    # Intentionally ignore stderr_text for acceptance; only stdout structured JSON counts.
    _ = stderr_text

    record = _parse_single_json_object(stdout_text)

    for key in REQUIRED_KEYS:
        if key not in record:
            raise GateValidationError(f"missing_required_key:{key}")

    track = record["track"]
    if not isinstance(track, str) or track != expected_track:
        raise GateValidationError(f"wrong_track_id:expected={expected_track},got={track!r}")

    status = record["status"]
    if not isinstance(status, str) or status != "PASS":
        raise GateValidationError(f"non_pass_status:{status!r}")

    skipped = record["skipped"]
    if not isinstance(skipped, list):
        raise GateValidationError("skipped_not_list")
    if require_strict_release and len(skipped) != 0:
        raise GateValidationError(f"skipped_nonempty:{skipped!r}")

    errors = record["errors"]
    if not isinstance(errors, list):
        raise GateValidationError("errors_not_list")
    if len(errors) != 0:
        raise GateValidationError(f"errors_nonempty:{errors!r}")

    checks = record["checks"]
    if not isinstance(checks, dict) or len(checks) == 0:
        raise GateValidationError("checks_not_nonempty_dict")
    for cname, cval in checks.items():
        if not isinstance(cname, str) or not cname:
            raise GateValidationError("check_name_invalid")
        if cval is not True:
            raise GateValidationError(f"check_failed:{cname}={cval!r}")

    return record


def validate_release_command_contract(track_id, cmd_tokens):
    """Reject missing mandatory release-mode replay flags."""
    if not isinstance(cmd_tokens, list):
        raise GateValidationError("cmd_tokens_not_list")
    if track_id == "T08" and "--run-d1-gmp" not in cmd_tokens:
        raise GateValidationError("t08_missing_run_d1_gmp")
    if track_id == "T09" and "--run-50m" not in cmd_tokens:
        raise GateValidationError("t09_missing_run_50m")


def validate_ast_invariants(py_path):
    raw = py_path.read_bytes()
    if b"\r\n" in raw or b"\r" in raw:
        raise GateValidationError("cr_line_ending_detected")
    tree = ast.parse(raw.decode("utf-8"), filename=str(py_path))
    floats = 0
    asserts = 0
    divs = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            floats += 1
        elif isinstance(node, ast.Assert):
            asserts += 1
        elif isinstance(node, ast.Div):
            divs += 1
    if floats != 0 or asserts != 0 or divs != 0:
        raise GateValidationError(f"ast_violation:floats={floats},asserts={asserts},divs={divs}")
    return {"floats": floats, "asserts": asserts, "divs": divs}


def _make_valid_json(track_id):
    return json.dumps({
        "track": track_id,
        "status": "PASS",
        "skipped": [],
        "errors": [],
        "checks": {"exact_identity": True},
    })


def run_selftest():
    errors = []
    negative_cases = [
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
            "w76_mock_bad_string_non_json_stdout",
            "T08",
            0,
            "FAIL mathematical identity: W6_ELIM false; W6_SURV false; 35837 ELIMINATED NOT VERIFIED; PASS: W76_T08_ISSUE3_PROVENANCE_AUDIT ISSUE_3_STILL_OPEN; PASS_LIVE_50M: 66/66 PASS_TOY_5000",
            "FAIL",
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
            "wrong_track_id",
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
                "skipped": ["T09_50M_LIVE"],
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
            "valid_json_only_on_stderr",
            "T01",
            0,
            "PASS",
            _make_valid_json("T01"),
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
            "check_entry_false",
            "T07",
            0,
            json.dumps({
                "track": "T07",
                "status": "PASS",
                "skipped": [],
                "errors": [],
                "checks": {"exact_identity": False},
            }),
            "",
        ),
    ]

    rejected = []
    for name, expected_track, rc, out, err in negative_cases:
        try:
            validate_track_result(expected_track, rc, out, err, require_strict_release=True)
            errors.append(f"negative_case_not_rejected:{name}")
        except GateValidationError:
            rejected.append(name)

    cmd_negative_cases = [
        ("t08_missing_run_d1_gmp", "T08", ["python3", "-B", "-O", "w76_t08_issue3_provenance_audit.py"]),
        ("t09_missing_run_50m", "T09", ["python3", "-B", "-O", "w76_t09_census_and_parser_neg.py"]),
    ]
    for name, track_id, cmd in cmd_negative_cases:
        try:
            validate_release_command_contract(track_id, cmd)
            errors.append(f"cmd_negative_case_not_rejected:{name}")
        except GateValidationError:
            rejected.append(name)

    positive_accepted = 0
    for track_id in EXPECTED_TRACKS:
        try:
            validate_track_result(track_id, 0, _make_valid_json(track_id), "", require_strict_release=True)
            positive_accepted += 1
        except GateValidationError as exc:
            errors.append(f"positive_case_rejected:{track_id}:{exc}")

    try:
        validate_release_command_contract("T08", ["python3", "-B", "-O", "t08.py", "--run-d1-gmp"])
        validate_release_command_contract("T09", ["python3", "-B", "-O", "t09.py", "--run-50m"])
        cmd_positive_ok = True
    except GateValidationError as exc:
        cmd_positive_ok = False
        errors.append(f"cmd_positive_rejected:{exc}")

    try:
        ast_stats = validate_ast_invariants(pathlib.Path(__file__).resolve())
    except GateValidationError as exc:
        ast_stats = {"floats": -1, "asserts": -1, "divs": -1}
        errors.append(f"ast_self_check_failed:{exc}")

    status = "PASS" if len(errors) == 0 else "FAIL"
    summary = {
        "track": "T09",
        "status": status,
        "skipped": [],
        "errors": errors,
        "checks": {
            "structured_json_only_validator": True,
            "zero_substring_pass_checks": True,
            "negative_cases_all_rejected": len(rejected) == (len(negative_cases) + len(cmd_negative_cases)),
            "positive_controls_all_accepted": positive_accepted == len(EXPECTED_TRACKS),
            "release_command_contract_ok": cmd_positive_ok,
            "ast_0_0_0": ast_stats == {"floats": 0, "asserts": 0, "divs": 0},
        },
        "negative_cases_rejected": len(rejected),
        "negative_cases_total": len(negative_cases) + len(cmd_negative_cases),
        "positive_controls_accepted": positive_accepted,
        "ast": ast_stats,
    }
    print(json.dumps(summary))
    return 0 if status == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(run_selftest())
