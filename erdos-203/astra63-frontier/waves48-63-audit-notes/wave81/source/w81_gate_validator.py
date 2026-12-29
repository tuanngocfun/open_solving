#!/usr/bin/env python3
"""Wave 81 Hardened Single Shared Production JSON Gate Validator Module.

Single source of truth imported directly by w81_t08_gate_selftest.py,
run_w81_unified_gate.py, AND external_preflight_w81.py -- zero duplicate code.

Closes ALL 9 Wave 80 Council report-consistency and outer-dispatch gaps:
- All Wave 78/79/80 structural rules (stdout-only single JSON object line, no
  duplicate keys, returncode == 0, status == "PASS", skipped == [],
  errors == [], non-empty checks dict with every value strictly True,
  zero substring PASS checks, AST 0/0/0 + LF-only line endings).
- Exact versioned per-track semantic contracts (TRACK_CONTRACTS) for T01..T09:
  locking all claimed integral census counts, bounds, exact bools, exact string
  outcome predicates, AND cross-field sum/equality invariants.
- Required T08 `neg_tests_total >= 90` and `neg_tests_rejected == neg_tests_total`.
- Strict release-mode command contract (validate_release_mode_contract):
  no duplicate track IDs, exact script basename per track (EXPECTED_SCRIPTS),
  mandatory -B and -O flags in every command, and exact contiguous CLI flag
  matching for any required per-track CLI flags.
- Strict outer-dispatch validator (validate_outer_dispatch_result):
  revalidates EVERY nested track record via full validate_track_result(...,
  require_empty_skipped=True, require_semantic_contract=True) and reconciles
  total_tracks == 9, passed_tracks == 9, failed_tracks == 0,
  executed_tracks == list(EXPECTED_TRACKS), and pins_verified == expected_pins.

AST invariants: 0 float literals, 0 assert statements, 0 ast.Div nodes.
"""
import ast
import json
import pathlib

REQUIRED_KEYS = ("track", "status", "skipped", "errors", "checks")
EXPECTED_TRACKS = ("T01", "T02", "T03", "T04", "T05", "T06", "T07", "T08", "T09")
EXPECTED_GATE_LABEL = "W81_UNIFIED_GATE_RELEASE_ALL_TRACKS"
EXPECTED_PREFLIGHT_NEG_TESTS = 17

EXPECTED_SCRIPTS = {
    "T01": "w81_t01_w4_56strata_exact_resultant_closure.py",
    "T02": "w81_t02_w4_7strata_and_w5w6_attack.py",
    "T03": "w81_t03_patched_v2zero_v3nonzero_closure.py",
    "T04": "w81_t04_m2_cubic_77bit_and_kernel_scope.py",
    "T05": "w81_t05_ap_2040_and_q17_audit.py",
    "T06": "w81_t06_m6_w64_1412_and_audit.py",
    "T07": "w81_t07_s19_exact_and_provenance.py",
    "T08": "w81_t08_gate_selftest.py",
    "T09": "w81_t09_scope_certs_and_w80_manifest.py",
}

DEFAULT_REQUIRED_RELEASE_FLAGS = {}

TRACK_CONTRACTS = {
    "T01": {
        "required_checks": (
            "ast_0_0_0",
            "all_56_strata_resultants_computed",
            "q_le_307_reconciled",
        ),
        "int_floors": {
            "inconsistent_strata_total": (56, 56),
            "strata_resultants_computed": (56, 56),
            "strata_completely_factored": (0, None),
            "exceptional_proper_primes_total": (0, None),
            "w4_consistent_exceptions_total": (0, None),
            "max_resultant_gcd_bits": (1, None),
        },
        "exact_bools": {},
        "exact_strings": {},
    },
    "T02": {
        "required_checks": (
            "ast_0_0_0",
            "all_7_strata_analyzed",
            "all_409_cases_tested",
        ),
        "int_floors": {
            "w4_consistent_strata_total": (7, 7),
            "strata_eliminated_at_w5_w6": (0, None),
            "strata_remaining_after_w6": (0, None),
            "q_le_307_w4_consistent_total": (409, 409),
            "q_le_307_eliminated_at_w5_w6": (0, None),
            "q_le_307_remaining_after_w6": (0, None),
        },
        "exact_bools": {},
        "exact_strings": {},
    },
    "T03": {
        "required_checks": (
            "ast_0_0_0",
            "all_61_m3_over_k0_classified",
            "reciprocal_weights_6_8_9_enforced",
            "zero_v2zero_v3nonzero_survivors",
        ),
        "int_floors": {
            "shapes_audited": (61, 61),
            "generic_m3_rank_drops_eliminated": (5, 5),
            "finite_proper_prime_roots_eliminated": (112, 112),
            "v2zero_v3nonzero_survivors": (0, 0),
            "distinct_residual_primes_certified": (92, 92),
        },
        "exact_bools": {
            "reciprocal_weights_6_8_9_enforced": True,
        },
        "exact_strings": {},
    },
    "T04": {
        "required_checks": (
            "ast_0_0_0",
            "ode_centering_verified",
            "cubic_resultant_77bit_verified",
            "exact_75_keys_matched",
            "kernel_scope_verified",
        ),
        "int_floors": {
            "canonical_shapes_checked": (61, 61),
            "non_centered_exceptions": (0, 0),
            "max_cubic_resultant_bits": (77, 77),
            "distinct_resultant_primes": (56, 56),
            "exhaustive_proper_prime_rank_drop_keys": (75, 75),
            "generic_m_neg1_rank_drop_shapes": (4, 4),
            "missing_vs_w76_keys": (0, 0),
        },
        "exact_bools": {
            "kernel_scope_edge_examples_verified": True,
        },
        "exact_strings": {},
    },
    "T05": {
        "required_checks": (
            "ast_0_0_0",
            "ap_2040_zero_covers_verified",
            "q17_224_and_23slot_verified",
            "b1_b5_status_open",
        ),
        "int_floors": {
            "ap_base_cases_verified": (28, 28),
            "ap_singleton_configs_tested": (2040, 2040),
            "ap_singleton_necessary_consistent": (92, 92),
            "ap_singleton_full_covers": (0, 0),
            "q17_orbits_verified": (20, 20),
            "q17_covers_verified": (224, 224),
            "mod289_strict_consistent": (0, 0),
            "strict_drop_below_fixed_lb_orbits": (8, 8),
            "mixed_23slot_pairs_covered": (99, 99),
        },
        "exact_bools": {
            "b1_b5_all_open": True,
        },
        "exact_strings": {},
    },
    "T06": {
        "required_checks": (
            "ast_0_0_0",
            "m6_w32_1035_1046_verified",
            "m6_w64_primitive_1412_verified",
            "capacity_1024_6144_verified",
        ),
        "int_floors": {
            "m6_w32_unfiltered_bound": (1035, 1035),
            "m6_w32_primitive_bound": (1046, 1046),
            "m6_w64_unfiltered_bound": (1372, None),
            "m6_w64_primitive_bound": (1412, None),
            "capacity_rows_verified": (6144, 6144),
        },
        "exact_bools": {},
        "exact_strings": {
            "w64_1411_deficit": "16741/16789500",
        },
    },
    "T07": {
        "required_checks": (
            "ast_0_0_0",
            "all_85_prime_power_products_verified",
            "sum_of_exponents_6328_verified",
            "worst_194447_194796_matched",
            "no_private_queue_accessed",
            "issue_3_provenance_boundary_explicit",
        ),
        "int_floors": {
            "periods_closed": (85, 85),
            "prime_occurrences": (6081, 6081),
            "distinct_primes": (2633, 2633),
            "sum_of_exponents": (6328, 6328),
            "worst_period": (10713780, 10713780),
            "public_distinct_ids": (1126, 1126),
            "public_ge100_ids": (557, 557),
        },
        "exact_bools": {
            "private_w62_688_accessed": False,
        },
        "exact_strings": {
            "worst_qtot": "194447/194796",
            "issue_3": "OPEN",
        },
    },
    "T08": {
        "required_checks": (
            "ast_0_0_0",
            "all_negative_mocks_rejected",
            "all_positive_controls_accepted",
            "all_9_council_consistency_gaps_closed",
            "outer_dispatch_nested_revalidation_verified",
        ),
        "int_floors": {
            "neg_tests_total": (90, None),
            "neg_tests_rejected": (90, None),
        },
        "exact_bools": {},
        "exact_strings": {},
    },
    "T09": {
        "required_checks": (
            "ast_0_0_0",
            "prior_375_pins_unchanged",
            "w80_review_manifest_verified",
            "strict_cert_schema_verified",
            "zero_private_queue_leaks",
        ),
        "int_floors": {
            "prior_pins_unchanged": (375, 375),
            "w80_review_manifest_verified": (74, 74),
            "primes_certified": (90, 90),
            "pocklington_nodes": (100, 100),
            "negative_schema_tests_rejected": (24, 24),
            "private_queue_leaks": (0, 0),
        },
        "exact_bools": {},
        "exact_strings": {},
    },
}


class GateValidationError(Exception):
    """Raised whenever a track result, release contract, or dispatch summary fails validation."""


def _is_strict_int(val):
    return isinstance(val, int) and not isinstance(val, bool)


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
        if not _is_strict_int(val):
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

    for field, expected_str in contract["exact_strings"].items():
        if field not in record:
            raise GateValidationError(f"missing_required_string:{expected_track}:{field}")
        val = record[field]
        if not isinstance(val, str) or val != expected_str:
            raise GateValidationError(
                f"string_contract_mismatch:{expected_track}:{field}:expected={expected_str!r},got={val!r}"
            )

    # Cross-field sum invariants for T02.
    if expected_track == "T02":
        strata_sum = record["strata_eliminated_at_w5_w6"] + record["strata_remaining_after_w6"]
        if strata_sum != 7:
            raise GateValidationError(
                f"t02_strata_sum_mismatch:elim+rem={strata_sum},expected=7"
            )
        q_sum = record["q_le_307_eliminated_at_w5_w6"] + record["q_le_307_remaining_after_w6"]
        if q_sum != 409:
            raise GateValidationError(
                f"t02_q_le_307_sum_mismatch:elim+rem={q_sum},expected=409"
            )

    # Cross-field equality guard for T08 (neg_tests_total is REQUIRED via int_floors).
    if expected_track == "T08":
        if record["neg_tests_rejected"] != record["neg_tests_total"]:
            raise GateValidationError(
                f"t08_neg_total_mismatch:rejected={record['neg_tests_rejected']},total={record['neg_tests_total']}"
            )


def validate_track_result(
    expected_track,
    returncode,
    stdout_text,
    stderr_text,
    require_empty_skipped=True,
    require_semantic_contract=True,
):
    """Strictly validate one track execution using structured JSON on stdout ONLY."""
    if not isinstance(expected_track, str) or not expected_track:
        raise GateValidationError("invalid_expected_track")
    if not _is_strict_int(returncode):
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
    """Reject any release label on skipped items, duplicate/missing tracks, or bad commands."""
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


def validate_outer_dispatch_result(dispatch_obj, expected_head, expected_pins):
    """Strictly validate the outer preflight+dispatch summary dictionary.

    Enforces:
    - preflight == "PASS"
    - head == expected_head
    - pins_verified == expected_pins (strict int)
    - neg_tests.rejected == neg_tests.total == 17 (strict ints)
    - unified_gate.status == "PASS"
    - unified_gate.gate_label == "W81_UNIFIED_GATE_RELEASE_ALL_TRACKS"
    - unified_gate.skipped == []
    - unified_gate.errors == []
    - unified_gate.executed_tracks == list(EXPECTED_TRACKS)
    - unified_gate.total_tracks == 9, passed_tracks == 9, failed_tracks == 0
    - unified_gate.ast_all_0_0_0 is True
    - unified_gate.semantic_contracts_enforced is True
    - unified_gate.tracks contains exactly EXPECTED_TRACKS, and EVERY nested
      track record passes full validate_track_result(..., require_empty_skipped=True,
      require_semantic_contract=True).
    """
    if not isinstance(dispatch_obj, dict):
        raise GateValidationError("outer_dispatch_not_dict")
    if not isinstance(expected_head, str) or not expected_head:
        raise GateValidationError("invalid_expected_head")
    if not _is_strict_int(expected_pins) or expected_pins < 0:
        raise GateValidationError("invalid_expected_pins")

    preflight_status = dispatch_obj.get("preflight")
    if not isinstance(preflight_status, str) or preflight_status != "PASS":
        raise GateValidationError(f"outer_preflight_not_pass:{preflight_status!r}")

    head = dispatch_obj.get("head")
    if not isinstance(head, str) or head != expected_head:
        raise GateValidationError(f"outer_head_mismatch:expected={expected_head!r},got={head!r}")

    pins_verified = dispatch_obj.get("pins_verified")
    if not _is_strict_int(pins_verified) or pins_verified != expected_pins:
        raise GateValidationError(
            f"outer_pins_mismatch:expected={expected_pins},got={pins_verified!r}"
        )

    neg_tests = dispatch_obj.get("neg_tests")
    if not isinstance(neg_tests, dict):
        raise GateValidationError("outer_neg_tests_not_dict")
    neg_rejected = neg_tests.get("rejected")
    neg_total = neg_tests.get("total")
    if not _is_strict_int(neg_rejected) or not _is_strict_int(neg_total):
        raise GateValidationError(
            f"outer_neg_tests_not_strict_int:rejected={neg_rejected!r},total={neg_total!r}"
        )
    if neg_rejected != EXPECTED_PREFLIGHT_NEG_TESTS or neg_total != EXPECTED_PREFLIGHT_NEG_TESTS:
        raise GateValidationError(
            f"outer_neg_tests_mismatch:rejected={neg_rejected},total={neg_total},expected={EXPECTED_PREFLIGHT_NEG_TESTS}"
        )

    ug = dispatch_obj.get("unified_gate")
    if not isinstance(ug, dict):
        raise GateValidationError("outer_unified_gate_not_dict")

    ug_status = ug.get("status")
    if not isinstance(ug_status, str) or ug_status != "PASS":
        raise GateValidationError(f"outer_ug_status_not_pass:{ug_status!r}")

    ug_label = ug.get("gate_label")
    if not isinstance(ug_label, str) or ug_label != EXPECTED_GATE_LABEL:
        raise GateValidationError(
            f"outer_ug_label_mismatch:expected={EXPECTED_GATE_LABEL!r},got={ug_label!r}"
        )

    ug_skipped = ug.get("skipped")
    if not isinstance(ug_skipped, list) or len(ug_skipped) != 0:
        raise GateValidationError(f"outer_ug_skipped_nonempty:{ug_skipped!r}")

    ug_errors = ug.get("errors")
    if not isinstance(ug_errors, list) or len(ug_errors) != 0:
        raise GateValidationError(f"outer_ug_errors_nonempty:{ug_errors!r}")

    ug_exec = ug.get("executed_tracks")
    expected_exec = list(EXPECTED_TRACKS)
    if not isinstance(ug_exec, list) or ug_exec != expected_exec:
        raise GateValidationError(
            f"outer_ug_executed_tracks_mismatch:expected={expected_exec!r},got={ug_exec!r}"
        )

    expected_count = len(EXPECTED_TRACKS)
    ug_total_tracks = ug.get("total_tracks")
    if not _is_strict_int(ug_total_tracks) or ug_total_tracks != expected_count:
        raise GateValidationError(
            f"outer_ug_total_tracks_mismatch:expected={expected_count},got={ug_total_tracks!r}"
        )
    ug_passed_tracks = ug.get("passed_tracks")
    if not _is_strict_int(ug_passed_tracks) or ug_passed_tracks != expected_count:
        raise GateValidationError(
            f"outer_ug_passed_tracks_mismatch:expected={expected_count},got={ug_passed_tracks!r}"
        )
    ug_failed_tracks = ug.get("failed_tracks")
    if not _is_strict_int(ug_failed_tracks) or ug_failed_tracks != 0:
        raise GateValidationError(
            f"outer_ug_failed_tracks_mismatch:expected=0,got={ug_failed_tracks!r}"
        )

    ug_ast = ug.get("ast_all_0_0_0")
    if ug_ast is not True:
        raise GateValidationError(f"outer_ug_ast_not_true:{ug_ast!r}")

    ug_sem = ug.get("semantic_contracts_enforced")
    if ug_sem is not True:
        raise GateValidationError(f"outer_ug_semantic_contracts_not_true:{ug_sem!r}")

    ug_tracks = ug.get("tracks")
    if not isinstance(ug_tracks, dict):
        raise GateValidationError("outer_ug_tracks_not_dict")
    if set(ug_tracks.keys()) != set(EXPECTED_TRACKS):
        missing = sorted(set(EXPECTED_TRACKS) - set(ug_tracks.keys()))
        extra = sorted(set(ug_tracks.keys()) - set(EXPECTED_TRACKS))
        raise GateValidationError(f"outer_ug_tracks_keys_mismatch:missing={missing},extra={extra}")

    for track_id in EXPECTED_TRACKS:
        entry = ug_tracks[track_id]
        if not isinstance(entry, dict):
            raise GateValidationError(f"outer_ug_track_entry_not_dict:{track_id}")
        validate_track_result(
            track_id,
            0,
            json.dumps(entry),
            "",
            require_empty_skipped=True,
            require_semantic_contract=True,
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
