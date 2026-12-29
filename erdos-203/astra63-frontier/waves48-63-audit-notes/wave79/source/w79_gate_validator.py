#!/usr/bin/env python3
"""Wave 79 Hardened Single Shared Production JSON Gate Validator Module.

Resolves Council HOLD #3. Single source of truth imported directly by BOTH
w79_t08_gate_selftest.py and run_w79_unified_gate.py -- zero duplicate code.

Enforces:
- All Wave 78 structural rules (stdout-only single JSON object line, no
  duplicate keys, returncode == 0, status == "PASS", skipped == [],
  errors == [], non-empty checks dict with every value strictly True,
  zero substring PASS checks, AST 0/0/0 + LF-only line endings).
- Mandatory per-track semantic contracts (TRACK_CONTRACTS) for T01..T09:
  required checks, exact integer floors/bounds (bool rejected), exact bools.
- Strict release-mode command contract (validate_release_mode_contract):
  no duplicate track IDs, exact script basename per track (EXPECTED_SCRIPTS),
  mandatory -B and -O flags in every command, and exact contiguous CLI flag
  matching for any required per-track CLI flags.

AST invariants: 0 float literals, 0 assert statements, 0 ast.Div nodes.
"""
import ast
import json
import pathlib

REQUIRED_KEYS = ("track", "status", "skipped", "errors", "checks")
EXPECTED_TRACKS = ("T01", "T02", "T03", "T04", "T05", "T06", "T07", "T08", "T09")

EXPECTED_SCRIPTS = {
    "T01": "w79_t01_h3_61_subbranch_b_and_centering.py",
    "T02": "w79_t02_q17_224_covers_and_mod289_lift.py",
    "T03": "w79_t03_fast_m2_1234_and_ap_rigidity.py",
    "T04": "w79_t04_projection_containment_and_2orbits.py",
    "T05": "w79_t05_m6_k771_and_tail_audit.py",
    "T06": "w79_t06_s19_all85_public_gmp_verify.py",
    "T07": "w79_t07_pure_python_45_factor_and_90_certs.py",
    "T08": "w79_t08_gate_selftest.py",
    "T09": "w79_t09_council_scope_and_provenance.py",
}

DEFAULT_REQUIRED_RELEASE_FLAGS = {}

TRACK_CONTRACTS = {
    "T01": {
        "required_checks": (
            "ast_0_0_0",
            "all_61_centered_subbranch_b_eliminated",
            "all_61_centering_obstruction_audited",
        ),
        "int_floors": {
            "shapes_checked": (61, 61),
            "centered_eliminated": (61, 61),
        },
        "exact_bools": {},
    },
    "T02": {
        "required_checks": (
            "ast_0_0_0",
            "both_q17_v2zero_eliminated",
            "q17_224_covers_reproduced",
            "mod289_lift_tested_all_224",
        ),
        "int_floors": {
            "q17_covers_verified": (224, 224),
            "mod289_strict_lifts_checked": (224, 224),
        },
        "exact_bools": {},
    },
    "T03": {
        "required_checks": (
            "ast_0_0_0",
            "zero_w2_all_22_zero_covers",
            "all_1234_covers_and_22_digests_matched",
            "ap_slope_rigidity_verified",
        ),
        "int_floors": {
            "m2_keys_zero_w2_checked": (22, 22),
            "covers_verified": (1234, 1234),
            "digest_matches": (22, 22),
        },
        "exact_bools": {},
    },
    "T04": {
        "required_checks": (
            "ast_0_0_0",
            "q13_1400_containment_verified",
            "q17_q19_42_orbits_audited",
            "b1_b5_status_open",
        ),
        "int_floors": {
            "q13_cases_checked": (1400, None),
            "q17_q19_orbits_checked": (42, 42),
        },
        "exact_bools": {
            "b1_b5_all_open": True,
        },
    },
    "T05": {
        "required_checks": (
            "ast_0_0_0",
            "m6_k771_verified_exact",
            "capacity_1024_6144_verified",
        ),
        "int_floors": {
            "m6_abstract_bound": (771, None),
            "capacity_rows_verified": (6144, 6144),
        },
        "exact_bools": {},
    },
    "T06": {
        "required_checks": (
            "ast_0_0_0",
            "all_85_public_s19_strictly_lt_1",
            "worst_194447_194796_matched",
            "no_private_queue_accessed",
        ),
        "int_floors": {
            "periods_closed": (85, 85),
        },
        "exact_bools": {
            "private_w62_688_accessed": False,
        },
    },
    "T07": {
        "required_checks": (
            "ast_0_0_0",
            "all_45_factored_pure_python",
            "all_90_primes_certified",
            "malformed_12_of_12_rejected",
        ),
        "int_floors": {
            "residuals_factored_from_scratch": (45, 45),
            "primes_certified": (90, 90),
            "malformed_certs_rejected": (12, None),
        },
        "exact_bools": {
            "pari_gp_used": False,
        },
    },
    "T08": {
        "required_checks": (
            "ast_0_0_0",
            "all_negative_mocks_rejected",
            "all_positive_controls_accepted",
            "semantic_zero_count_spoof_rejected",
        ),
        "int_floors": {
            "neg_tests_rejected": (45, None),
        },
        "exact_bools": {},
    },
    "T09": {
        "required_checks": (
            "ast_0_0_0",
            "prior_222_pins_unchanged",
            "w78_review_manifest_verified",
            "zero_private_queue_leaks",
        ),
        "int_floors": {
            "prior_pins_unchanged": (222, 222),
            "private_queue_leaks": (0, 0),
        },
        "exact_bools": {},
    },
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


def _contains_contiguous_tokens(cmd_tokens, seq):
    seq_len = len(seq)
    if seq_len == 0:
        return True
    tok_len = len(cmd_tokens)
    if seq_len > tok_len:
        return False
    for idx in range(tok_len - seq_len + 1):
        matched = True
        for offset in range(seq_len):
            if cmd_tokens[idx + offset] != seq[offset]:
                matched = False
                break
        if matched:
            return True
    return False


def _validate_semantic_contract(expected_track, record):
    contract = TRACK_CONTRACTS.get(expected_track)
    if contract is None:
        raise GateValidationError(f"unknown_track_contract:{expected_track}")

    checks = record["checks"]
    for req_check in contract["required_checks"]:
        if req_check not in checks:
            raise GateValidationError(f"missing_required_check:{expected_track}:{req_check}")
        if checks[req_check] is not True:
            raise GateValidationError(f"required_check_not_true:{expected_track}:{req_check}={checks[req_check]!r}")

    for field, bounds in contract["int_floors"].items():
        if field not in record:
            raise GateValidationError(f"missing_required_metric:{expected_track}:{field}")
        val = record[field]
        if not isinstance(val, int) or isinstance(val, bool):
            raise GateValidationError(f"metric_not_strict_int:{expected_track}:{field}={val!r}")
        min_val, max_val = bounds
        if val < min_val:
            raise GateValidationError(f"metric_below_floor:{expected_track}:{field}={val}<{min_val}")
        if max_val is not None and val > max_val:
            raise GateValidationError(f"metric_above_ceiling:{expected_track}:{field}={val}>{max_val}")

    for field, expected_bool in contract["exact_bools"].items():
        if field not in record:
            raise GateValidationError(f"missing_required_bool:{expected_track}:{field}")
        val = record[field]
        if not isinstance(val, bool) or val is not expected_bool:
            raise GateValidationError(
                f"bool_contract_mismatch:{expected_track}:{field}:expected={expected_bool!r},got={val!r}"
            )


def validate_track_result(
    expected_track,
    returncode,
    stdout_text,
    stderr_text,
    require_empty_skipped=True,
    require_semantic_contract=True,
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
    - when require_semantic_contract is True, TRACK_CONTRACTS[expected_track] is enforced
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

    if require_semantic_contract:
        _validate_semantic_contract(expected_track, record)

    return record


def validate_release_mode_contract(
    executed_tracks,
    skipped,
    expected_tracks,
    cmd_map,
    required_flags_map=None,
    expected_scripts_map=None,
):
    """Reject any release label on skipped items, duplicate/missing tracks, or bad commands.

    Checks:
    - skipped is an empty list
    - executed_tracks and expected_tracks contain no duplicates and match exactly
    - every track command is a non-empty list/tuple of strings
    - every track command includes -B and -O flags
    - every track command runs the exact expected script basename
    - any required per-track CLI flags match as contiguous tokens (pairs stay adjacent)
    """
    if not isinstance(skipped, list):
        raise GateValidationError("release_skipped_not_list")
    if len(skipped) != 0:
        raise GateValidationError(f"release_skipped_nonempty:{skipped!r}")

    if not isinstance(executed_tracks, (list, tuple, set)):
        raise GateValidationError("executed_tracks_not_collection")
    if not isinstance(expected_tracks, (list, tuple, set)):
        raise GateValidationError("expected_tracks_not_collection")

    executed_list = list(executed_tracks)
    expected_list = list(expected_tracks)
    if len(executed_list) != len(set(executed_list)):
        raise GateValidationError(f"duplicate_executed_tracks:{executed_list!r}")
    if len(expected_list) != len(set(expected_list)):
        raise GateValidationError(f"duplicate_expected_tracks:{expected_list!r}")

    executed_set = set(executed_list)
    expected_set = set(expected_list)
    if executed_set != expected_set:
        missing = sorted(expected_set - executed_set)
        extra = sorted(executed_set - expected_set)
        raise GateValidationError(f"release_tracks_mismatch:missing={missing},extra={extra}")

    if not isinstance(cmd_map, dict):
        raise GateValidationError("cmd_map_not_dict")

    flags_map = DEFAULT_REQUIRED_RELEASE_FLAGS if required_flags_map is None else required_flags_map
    if not isinstance(flags_map, dict):
        raise GateValidationError("required_flags_map_not_dict")

    scripts_map = EXPECTED_SCRIPTS if expected_scripts_map is None else expected_scripts_map
    if not isinstance(scripts_map, dict):
        raise GateValidationError("expected_scripts_map_not_dict")

    for track_id in sorted(expected_set):
        cmd_tokens = cmd_map.get(track_id)
        if not isinstance(cmd_tokens, (list, tuple)) or len(cmd_tokens) == 0:
            raise GateValidationError(f"missing_cmd_for_track:{track_id}")
        for tok in cmd_tokens:
            if not isinstance(tok, str) or not tok:
                raise GateValidationError(f"invalid_cmd_token:{track_id}:{tok!r}")

        expected_script = scripts_map.get(track_id)
        if not isinstance(expected_script, str) or not expected_script:
            raise GateValidationError(f"missing_expected_script_for_track:{track_id}")

        script_index = -1
        for idx, tok in enumerate(cmd_tokens):
            if pathlib.PurePosixPath(tok).name == expected_script:
                script_index = idx
                break
        if script_index < 0:
            raise GateValidationError(f"wrong_or_missing_script:{track_id}:expected={expected_script}")

        py_flags = cmd_tokens[:script_index]
        if "-B" not in py_flags:
            raise GateValidationError(f"missing_python_B_flag:{track_id}")
        if "-O" not in py_flags:
            raise GateValidationError(f"missing_python_O_flag:{track_id}")

        req_flags = flags_map.get(track_id, ())
        if not isinstance(req_flags, (list, tuple)):
            raise GateValidationError(f"invalid_required_flags_spec:{track_id}")
        if len(req_flags) > 0:
            if not _contains_contiguous_tokens(cmd_tokens[script_index + 1:], tuple(req_flags)):
                raise GateValidationError(
                    f"missing_required_release_flags_sequence:{track_id}:{list(req_flags)!r}"
                )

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
        raise GateValidationError(
            f"ast_violation:{path.name}:floats={floats},asserts={asserts},divs={divs}"
        )
    return {"floats": floats, "asserts": asserts, "divs": divs}
