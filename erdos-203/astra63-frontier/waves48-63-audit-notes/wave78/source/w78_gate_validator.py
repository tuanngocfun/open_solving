#!/usr/bin/env python3
"""Wave 78 Shared Production JSON Gate Validator Module.

Single source of truth imported by both w78_t09_gate_selftest.py and
run_w78_unified_gate.py — zero duplicate validator logic.

AST invariants: 0 float literals, 0 assert statements, 0 ast.Div nodes.
Zero substring PASS checks. Parses stdout ONLY (stderr ignored for acceptance).
"""
import ast
import json
import pathlib

REQUIRED_KEYS = ("track", "status", "skipped", "errors", "checks")
EXPECTED_TRACKS = ("T01", "T02", "T03", "T04", "T05", "T06", "T07", "T08", "T09")
DEFAULT_REQUIRED_RELEASE_FLAGS = {
    "T06": ("--run-d1-gmp",),
    "T08": ("--run-50m",),
}


class GateValidationError(Exception):
    """Raised whenever a track result or release contract violates fail-closed JSON rules."""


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


def validate_track_result(
    expected_track,
    returncode,
    stdout_text,
    stderr_text,
    require_empty_skipped=True,
):
    """Strictly validate one track execution using structured JSON on stdout ONLY.

    Requirements:
    - returncode is an int (not bool) and == 0
    - stdout contains EXACTLY ONE JSON object line, with no duplicate keys
    - stderr_text is intentionally ignored for acceptance
    - ZERO substring PASS checks
    - all REQUIRED_KEYS present: ("track", "status", "skipped", "errors", "checks")
    - exact track == expected_track (str)
    - exact status == "PASS" (str)
    - skipped is a list (and len == 0 when require_empty_skipped is True)
    - errors is a list and len == 0
    - checks is a non-empty dict where every key is a non-empty str and every value is strictly True
    """
    if not isinstance(expected_track, str) or not expected_track:
        raise GateValidationError("invalid_expected_track")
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
    if require_empty_skipped and len(skipped) != 0:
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


def validate_release_mode_contract(
    executed_tracks,
    skipped,
    expected_tracks,
    cmd_map,
    required_flags_map=None,
):
    """Reject any release label if skipped is non-empty, tracks mismatch, or live flags are missing."""
    if not isinstance(skipped, list):
        raise GateValidationError("release_skipped_not_list")
    if len(skipped) != 0:
        raise GateValidationError(f"release_skipped_nonempty:{skipped!r}")

    if not isinstance(executed_tracks, (list, tuple, set)):
        raise GateValidationError("executed_tracks_not_collection")
    if not isinstance(expected_tracks, (list, tuple, set)):
        raise GateValidationError("expected_tracks_not_collection")

    executed_set = set(executed_tracks)
    expected_set = set(expected_tracks)
    if executed_set != expected_set:
        missing = sorted(expected_set - executed_set)
        extra = sorted(executed_set - expected_set)
        raise GateValidationError(f"release_tracks_mismatch:missing={missing},extra={extra}")

    if not isinstance(cmd_map, dict):
        raise GateValidationError("cmd_map_not_dict")

    flags_map = DEFAULT_REQUIRED_RELEASE_FLAGS if required_flags_map is None else required_flags_map
    if not isinstance(flags_map, dict):
        raise GateValidationError("required_flags_map_not_dict")

    for track_id in sorted(expected_set):
        cmd_tokens = cmd_map.get(track_id)
        if not isinstance(cmd_tokens, (list, tuple)) or len(cmd_tokens) == 0:
            raise GateValidationError(f"missing_cmd_for_track:{track_id}")
        req_flags = flags_map.get(track_id, ())
        for flag in req_flags:
            if flag not in cmd_tokens:
                raise GateValidationError(f"missing_required_release_flag:{track_id}:{flag}")

    return True


def validate_ast_invariants(py_path):
    """Verify LF line endings and AST 0/0/0 (0 floats, 0 asserts, 0 ast.Div)."""
    path = pathlib.Path(py_path)
    raw = path.read_bytes()
    if b"\r\n" in raw or b"\r" in raw:
        raise GateValidationError(f"cr_line_ending_detected:{path.name}")
    tree = ast.parse(raw.decode("utf-8"), filename=str(path))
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
        raise GateValidationError(f"ast_violation:{path.name}:floats={floats},asserts={asserts},divs={divs}")
    return {"floats": floats, "asserts": asserts, "divs": divs}
