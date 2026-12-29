#!/usr/bin/env python3
"""Wave 82 Unified Gate Validator (AST 0/0/0, fail-closed, 577 transitive pins).

Closes all 9 Wave 80 schema gaps AND all 5 Wave 81 Council report-consistency gaps:
- T01 zero-override rejections (strata_completely_factored, bezout_identities_verified,
  w4_consistent_exceptions_total, exceptional_proper_primes_total) + exact partition sums
  (42+76=118, 110+8=118, 74+2+2=78, 4+4+0=8).
- T05 zero-override rejection (tie_fixed_lb_orbits > 0, exact 8+9+3=20 orbit partition).
- Nested unified_gate["repo_head"] == dispatch_obj["head"] == expected_head reconciliation.
- Strict boolean True enforcement on every entry in every track's "checks" dict.
- Exact 577 transitive SHA-256 pin verification at PR #2 HEAD 914d2112fdab9a8c60398037a4931aeabf639b46.
"""
from __future__ import annotations

import ast
import json
from pathlib import Path

EXPECTED_TRACKS = ("T01", "T02", "T03", "T04", "T05", "T06", "T07", "T08", "T09")
EXPECTED_GATE_LABEL = "W82_UNIFIED_GATE_RELEASE_ALL_TRACKS"
EXPECTED_PREFLIGHT_NEG_TESTS = 17
DEFAULT_EXPECTED_PINS = 577
EXPECTED_HEAD_DEFAULT = "914d2112fdab9a8c60398037a4931aeabf639b46"
DEFAULT_BRANCH_HEAD = "b4437020f3761252f5f7538008176fa3496f2009"

EXPECTED_SCRIPTS = {
    "T01": "w82_t01_78roots_and_8exceptions_closure.py",
    "T02": "w82_t02_cover_8_11_13_4_crt_bridge.py",
    "T03": "w82_t03_ge100_overlap_pilot.py",
    "T04": "w82_t04_m6_genuine_capacity_and_w128.py",
    "T05": "w82_t05_ap_two_residue_and_q17_audit.py",
    "T06": "w82_t06_m3_m2_canonical_audit.py",
    "T07": "w82_t07_s19_ge100_provenance.py",
    "T08": "w82_t08_gate_selftest.py",
    "T09": "w82_t09_scope_certs_and_w81_manifest.py",
}

TRACK_ALIASES = {
    "T01": ("T01", "W82-T01", "W82_T01"),
    "T02": ("T02", "W82-T02", "W82_T02"),
    "T03": ("T03", "W82-T03", "W82_T03"),
    "T04": ("T04", "W82-T04", "W82_T04"),
    "T05": ("T05", "W82-T05", "W82_T05"),
    "T06": ("T06", "W82-T06", "W82_T06"),
    "T07": ("T07", "W82-T07", "W82_T07"),
    "T08": ("T08", "W82-T08", "W82_T08"),
    "T09": ("T09", "W82-T09", "W82_T09"),
}


class GateValidationError(ValueError):
    """Fail-closed validation error for Wave 82 gate & dispatch contracts."""


def _is_strict_int(val) -> bool:
    return isinstance(val, int) and not isinstance(val, bool)


def _is_strict_true(val) -> bool:
    return isinstance(val, bool) and val is True


def _is_strict_false(val) -> bool:
    return isinstance(val, bool) and val is False


def _no_duplicate_keys_hook(pairs):
    obj = {}
    for k, v in pairs:
        if k in obj:
            raise GateValidationError(f"duplicate_json_key:{k}")
        obj[k] = v
    return obj


def _parse_single_json_object(text: str) -> dict:
    if not isinstance(text, str) or not text.strip():
        raise GateValidationError("empty_json_payload")
    try:
        obj = json.loads(
            text,
            object_pairs_hook=_no_duplicate_keys_hook,
            parse_constant=lambda c: (_ for _ in ()).throw(
                GateValidationError(f"forbidden_json_constant:{c}")
            ),
        )
    except GateValidationError:
        raise
    except Exception as exc:
        raise GateValidationError(f"invalid_json:{exc}") from exc
    if not isinstance(obj, dict):
        raise GateValidationError("json_root_not_object")
    return obj


def _req_int_eq(obj: dict, key: str, expected: int, ctx: str) -> None:
    if key not in obj:
        raise GateValidationError(f"missing_int:{ctx}:{key}")
    val = obj[key]
    if not _is_strict_int(val):
        raise GateValidationError(f"not_strict_int:{ctx}:{key}={val!r}")
    if val != expected:
        raise GateValidationError(f"int_mismatch:{ctx}:{key}:expected={expected},got={val}")


def _req_int_ge(obj: dict, key: str, floor: int, ctx: str) -> int:
    if key not in obj:
        raise GateValidationError(f"missing_int:{ctx}:{key}")
    val = obj[key]
    if not _is_strict_int(val):
        raise GateValidationError(f"not_strict_int:{ctx}:{key}={val!r}")
    if val < floor:
        raise GateValidationError(f"int_below_floor:{ctx}:{key}={val}<{floor}")
    return val


def _req_str_eq(obj: dict, key: str, expected: str, ctx: str) -> None:
    if key not in obj:
        raise GateValidationError(f"missing_str:{ctx}:{key}")
    val = obj[key]
    if not isinstance(val, str) or val != expected:
        raise GateValidationError(f"str_mismatch:{ctx}:{key}:expected={expected!r},got={val!r}")


def _req_bool_eq(obj: dict, key: str, expected: bool, ctx: str) -> None:
    if key not in obj:
        raise GateValidationError(f"missing_bool:{ctx}:{key}")
    val = obj[key]
    if not isinstance(val, bool) or val is not expected:
        raise GateValidationError(f"bool_mismatch:{ctx}:{key}:expected={expected!r},got={val!r}")


def _req_dict(obj: dict, key: str, ctx: str) -> dict:
    if key not in obj or not isinstance(obj[key], dict):
        raise GateValidationError(f"missing_or_bad_dict:{ctx}:{key}")
    return obj[key]


def _validate_w82_semantic_contract(expected_track: str, record: dict, expected_pins: int) -> None:
    if expected_track == "T01":
        # Closes W81 Council gaps 1..4 (no zero overrides allowed) + exact W82 partitions.
        _req_int_eq(record, "strata_completely_factored", 56, "T01")
        _req_int_eq(record, "bezout_identities_verified", 116, "T01")
        _req_int_eq(record, "max_bezout_cgcd_bits", 302, "T01")
        _req_int_eq(record, "max_resultant_gcd_bits", 785, "T01")
        _req_int_eq(record, "exceptional_proper_primes_total", 201, "T01")
        _req_int_eq(record, "exceptional_proper_primes_unique", 106, "T01")
        _req_int_eq(record, "w4_consistent_exceptions_total", 118, "T01")
        _req_int_eq(record, "w4_consistent_exceptions_q_le_307", 42, "T01")
        _req_int_eq(record, "w4_consistent_exceptions_q_gt_307", 76, "T01")
        if (
            record["w4_consistent_exceptions_q_le_307"]
            + record["w4_consistent_exceptions_q_gt_307"]
            != record["w4_consistent_exceptions_total"]
        ):
            raise GateValidationError("t01_w4_partition_mismatch")
        _req_int_eq(record, "w4_w6_eliminated_total", 110, "T01")
        _req_int_eq(record, "w4_w6_eliminated_q_gt_307", 76, "T01")
        _req_int_eq(record, "w4_w6_remaining_total", 8, "T01")
        if (
            record["w4_w6_eliminated_total"] + record["w4_w6_remaining_total"]
            != record["w4_consistent_exceptions_total"]
        ):
            raise GateValidationError("t01_w4_w6_partition_mismatch")
        dedup = _req_dict(record, "dedup_8_vs_176", "T01")
        _req_int_eq(dedup, "remaining_w4_w6", 8, "T01.dedup")
        _req_int_eq(dedup, "w5_w6_survivors_q_le_307", 176, "T01.dedup")
        _req_int_eq(dedup, "overlap_count", 8, "T01.dedup")
        _req_int_eq(dedup, "only_in_rem8_count", 0, "T01.dedup")
        _req_int_eq(dedup, "union_unique_count", 176, "T01.dedup")
        p78 = _req_dict(record, "specialization_78_partition", "T01")
        _req_int_eq(p78, "total", 78, "T01.p78")
        _req_int_eq(p78, "proven_inconsistent_count", 74, "T01.p78")
        _req_int_eq(p78, "genuine_local_cover_count", 2, "T01.p78")
        _req_int_eq(p78, "undecided_count", 2, "T01.p78")
        if (
            p78["proven_inconsistent_count"]
            + p78["genuine_local_cover_count"]
            + p78["undecided_count"]
            != p78["total"]
        ):
            raise GateValidationError("t01_p78_sum_mismatch")
        p8 = _req_dict(record, "exceptions_8_partition", "T01")
        _req_int_eq(p8, "total", 8, "T01.p8")
        _req_int_eq(p8, "proven_inconsistent_count", 4, "T01.p8")
        _req_int_eq(p8, "genuine_local_cover_count", 4, "T01.p8")
        _req_int_eq(p8, "undecided_count", 0, "T01.p8")
        if (
            p8["proven_inconsistent_count"]
            + p8["genuine_local_cover_count"]
            + p8["undecided_count"]
            != p8["total"]
        ):
            raise GateValidationError("t01_p8_sum_mismatch")

    elif expected_track == "T02":
        ic = _req_dict(record, "integer_cover", "T02")
        _req_int_eq(ic, "M2_gcd", 163592, "T02.ic")
        _req_int_eq(ic, "prime_powers_verified", 60, "T02.ic")
        fr = _req_dict(record, "forcing_rectangles", "T02")
        _req_int_eq(fr, "total_count", 22, "T02.fr")
        _req_bool_eq(fr, "all_D_diag", True, "T02.fr")
        _req_int_eq(fr, "unique_min_hitting_set_size", 4, "T02.fr")
        q2 = _req_dict(record, "q2_nonsingleton_lifting", "T02")
        _req_bool_eq(q2, "c_only_3d_affine_kernel_verified", True, "T02.q2")
        _req_int_eq(q2, "drop_1_2_3_output_labels_consistent_q17", 0, "T02.q2")
        _req_int_eq(q2, "forced_D_total_lifts", 16, "T02.q2")
        _req_int_eq(q2, "forced_D_extra_slots_min", 12, "T02.q2")
        _req_int_eq(q2, "total_output_slots_with_singleton_ABC_and_nonzero_t", 29, "T02.q2")
        scope = record.get("scope_statement")
        if not isinstance(scope, str) or "NOT a global" not in scope:
            raise GateValidationError("t02_missing_scope_statement")

    elif expected_track == "T03":
        _req_str_eq(
            record,
            "census_sha256",
            "fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d",
            "T03",
        )
        _req_int_eq(record, "prime_occurrences", 49240, "T03")
        _req_int_eq(record, "distinct_joint_orders", 10157, "T03")
        _req_int_eq(record, "total_distinct_public_ids", 1126, "T03")
        inv = _req_dict(record, "public_data_inventory", "T03")
        _req_bool_eq(inv, "private_queues_touched", False, "T03.inv")
        pilots = _req_dict(record, "overlap_pilots", "T03")
        if sorted(pilots.keys()) != ["s17_ge100", "s18_ge100", "s19_ge100"]:
            raise GateValidationError(f"t03_pilots_keys_mismatch:{sorted(pilots.keys())}")

    elif expected_track == "T04":
        aw = _req_dict(record, "abstract_width64", "T04")
        _req_int_eq(aw, "bound_k_min", 1412, "T04.aw")
        _req_bool_eq(aw, "is_exact_abstract_optimum", True, "T04.aw")
        _req_bool_eq(aw, "all_four_witness_tail_orders_zero_capacity", True, "T04.aw")
        gc = _req_dict(record, "genuine_capacity_width64", "T04")
        _req_bool_eq(gc, "strictly_improves_above_1412", True, "T04.gc")
        sa = _req_dict(gc, "step_a_eliminate_4_witness_tail_orders", "T04.gc")
        _req_int_eq(sa, "k_min", 1424, "T04.gc.step_a")
        _req_int_eq(sa, "gain_over_abstract_1412", 12, "T04.gc.step_a")
        sb = _req_dict(gc, "step_b_eliminate_all_zero_cap_123_130", "T04.gc")
        _req_int_eq(sb, "k_min", 1503, "T04.gc.step_b")
        _req_int_eq(sb, "gain_over_abstract_1412", 91, "T04.gc.step_b")
        w128 = _req_dict(record, "width128", "T04")
        _req_int_eq(w128, "cofactor_k_min", 2135, "T04.w128")
        _req_int_eq(w128, "gain_over_trivial", 3, "T04.w128")

    elif expected_track == "T05":
        # Closes W81 Council gap 5 (tie_fixed_lb_orbits > 0 and exact 8+9+3=20).
        _req_int_eq(record, "ap_base_cases_verified", 28, "T05")
        _req_int_eq(record, "ap_singleton_configs_tested", 2040, "T05")
        _req_int_eq(record, "ap_singleton_necessary_consistent", 92, "T05")
        _req_int_eq(record, "ap_singleton_full_covers", 0, "T05")
        _req_int_eq(record, "q17_covers_verified", 224, "T05")
        _req_int_eq(record, "q17_orbits_verified", 20, "T05")
        _req_int_eq(record, "strict_drop_below_fixed_lb_orbits", 8, "T05")
        _req_int_eq(record, "tie_fixed_lb_orbits", 9, "T05")
        _req_int_eq(record, "above_fixed_lb_upper_only_orbits", 3, "T05")
        if (
            record["strict_drop_below_fixed_lb_orbits"]
            + record["tie_fixed_lb_orbits"]
            + record["above_fixed_lb_upper_only_orbits"]
            != record["q17_orbits_verified"]
        ):
            raise GateValidationError("t05_orbit_partition_mismatch")
        _req_int_eq(record, "ap_two_residue_configs_tested", 15564, "T05")
        _req_int_eq(record, "ap_two_residue_necessary_consistent", 1102, "T05")
        _req_int_eq(record, "ap_two_residue_full_covers", 18, "T05")
        _req_int_eq(record, "analytic_22slot_instances_verified", 164, "T05")
        _req_bool_eq(record, "b1_b5_all_open", True, "T05")

    elif expected_track == "T06":
        _req_str_eq(record, "repo_head", EXPECTED_HEAD_DEFAULT, "T06")
        cts = _req_dict(record, "counts", "T06")
        _req_int_eq(cts, "t03_survivors", 0, "T06.counts")
        _req_int_eq(cts, "t03_distinct_primes", 92, "T06.counts")
        _req_int_eq(cts, "t03_cert_nodes", 117, "T06.counts")
        _req_int_eq(cts, "t04_exhaustive_keys", 75, "T06.counts")
        _req_int_eq(cts, "t04_generic_rank2_shapes", 4, "T06.counts")
        _req_int_eq(cts, "t04_max_cubic_resultant_bits", 77, "T06.counts")
        _req_int_eq(cts, "rank3_strata", 63, "T06.counts")
        _req_int_eq(cts, "rank3_w4_eliminated", 56, "T06.counts")
        _req_int_eq(cts, "rank3_w5_to_w8_eliminated", 6, "T06.counts")
        _req_int_eq(cts, "rank3_generically_eliminated", 62, "T06.counts")
        _req_int_eq(cts, "rank3_generic_survivors", 1, "T06.counts")
        if cts["rank3_w4_eliminated"] + cts["rank3_w5_to_w8_eliminated"] != cts["rank3_generically_eliminated"]:
            raise GateValidationError("t06_rank3_elim_sum_mismatch")
        if cts["rank3_generically_eliminated"] + cts["rank3_generic_survivors"] != cts["rank3_strata"]:
            raise GateValidationError("t06_rank3_total_mismatch")
        icw = _req_dict(record, "integer_cover_witness", "T06")
        _req_int_eq(icw, "pairs_checked", 88, "T06.icw")
        _req_int_eq(icw, "missed_pairs", 0, "T06.icw")

    elif expected_track == "T07":
        _req_str_eq(record, "default_branch_head", DEFAULT_BRANCH_HEAD, "T07")
        _req_str_eq(record, "pr_2_status", "HOLD", "T07")
        _req_str_eq(record, "issue_3_status", "OPEN", "T07")
        _req_str_eq(record, "issue_4_status", "OPEN", "T07")
        _req_str_eq(record, "erdos_203_status", "OPEN", "T07")
        _req_bool_eq(record, "private_w62_688_accessed", False, "T07")
        _req_bool_eq(record, "no_private_queue_published", True, "T07")
        s19 = _req_dict(record, "s19_exact_closure", "T07")
        _req_int_eq(s19, "periods_closed", 85, "T07.s19")
        _req_int_eq(s19, "periods_total", 85, "T07.s19")
        _req_int_eq(s19, "known_prime_occurrences", 6045, "T07.s19")
        _req_int_eq(s19, "residual_prime_occurrences", 36, "T07.s19")
        _req_int_eq(s19, "prime_occurrences", 6081, "T07.s19")
        if s19["known_prime_occurrences"] + s19["residual_prime_occurrences"] != s19["prime_occurrences"]:
            raise GateValidationError("t07_prime_occ_sum_mismatch")
        ge = _req_dict(record, "ge100_census", "T07")
        _req_int_eq(ge, "total_targets", 557, "T07.ge100")
        _req_int_eq(ge, "known_mass_ge1", 557, "T07.ge100")
        _req_int_eq(ge, "prime_occurrences", 49240, "T07.ge100")
        _req_int_eq(ge, "distinct_joint_orders", 10157, "T07.ge100")

    elif expected_track == "T08":
        nt = _req_int_ge(record, "neg_tests_total", 120, "T08")
        nr = _req_int_ge(record, "neg_tests_rejected", 120, "T08")
        if nr != nt:
            raise GateValidationError(f"t08_neg_total_mismatch:rejected={nr},total={nt}")
        _req_int_ge(record, "w81_council_gap_negatives", 5, "T08")
        _req_int_eq(record, "expected_pins", expected_pins, "T08")
        _req_bool_eq(record, "outer_dispatch_positive_accepted", True, "T08")

    elif expected_track == "T09":
        _req_str_eq(record, "repo_head", EXPECTED_HEAD_DEFAULT, "T09")
        _req_int_eq(record, "primes_certified", 90, "T09")
        _req_int_eq(record, "pocklington_nodes", 100, "T09")
        _req_int_ge(record, "negative_schema_tests_rejected", 24, "T09")
        sm = _req_dict(record, "wave81_source_manifest", "T09")
        _req_int_eq(sm, "verified", 14, "T09.sm")
        _req_int_eq(sm, "mismatches", 0, "T09.sm")
        rm = _req_dict(record, "wave81_review_manifest", "T09")
        _req_int_eq(rm, "verified", 111, "T09.rm")
        _req_int_eq(rm, "total_files_incl_manifest", 112, "T09.rm")
        _req_int_eq(rm, "mismatches", 0, "T09.rm")
    else:
        raise GateValidationError(f"unknown_track:{expected_track}")


def validate_track_record(
    expected_track: str,
    record: dict,
    *,
    require_empty_skipped: bool = True,
    require_semantic_contract: bool = True,
    expected_pins: int = DEFAULT_EXPECTED_PINS,
) -> dict:
    if expected_track not in EXPECTED_TRACKS:
        raise GateValidationError(f"invalid_expected_track:{expected_track}")
    if not isinstance(record, dict):
        raise GateValidationError("record_not_dict")
    status = record.get("status")
    if status != "PASS":
        raise GateValidationError(f"status_not_pass:{status!r}")
    track_val = record.get("track")
    if track_val not in TRACK_ALIASES[expected_track]:
        raise GateValidationError(
            f"track_id_mismatch:expected={expected_track},got={track_val!r}"
        )
    checks = record.get("checks")
    if not isinstance(checks, dict) or len(checks) == 0:
        raise GateValidationError("checks_missing_or_empty")
    for ck, cv in checks.items():
        if not isinstance(ck, str) or not ck:
            raise GateValidationError(f"invalid_check_key:{ck!r}")
        if not _is_strict_true(cv):
            raise GateValidationError(f"check_not_strict_true:{ck}={cv!r}")
    if "errors" in record:
        errs = record["errors"]
        if not isinstance(errs, list) or len(errs) != 0:
            raise GateValidationError(f"errors_nonempty:{errs!r}")
    if require_empty_skipped and "skipped" in record:
        sk = record["skipped"]
        if not isinstance(sk, list) or len(sk) != 0:
            raise GateValidationError(f"skipped_nonempty:{sk!r}")
    if require_semantic_contract:
        _validate_w82_semantic_contract(expected_track, record, expected_pins)
    return record


def validate_track_result(
    expected_track: str,
    returncode: int,
    payload_text: str,
    stderr_text: str,
    *,
    require_empty_skipped: bool = True,
    require_semantic_contract: bool = True,
    allow_stderr: bool = False,
    expected_pins: int = DEFAULT_EXPECTED_PINS,
) -> dict:
    if not _is_strict_int(returncode) or returncode != 0:
        raise GateValidationError(f"nonzero_exit:{returncode!r}")
    if not allow_stderr and isinstance(stderr_text, str) and stderr_text.strip():
        raise GateValidationError(f"unexpected_stderr:{stderr_text.strip()[:120]}")
    record = _parse_single_json_object(payload_text)
    return validate_track_record(
        expected_track,
        record,
        require_empty_skipped=require_empty_skipped,
        require_semantic_contract=require_semantic_contract,
        expected_pins=expected_pins,
    )


def validate_outer_dispatch_result(
    dispatch_obj: dict,
    expected_head: str = EXPECTED_HEAD_DEFAULT,
    expected_pins: int = DEFAULT_EXPECTED_PINS,
) -> dict:
    if not isinstance(dispatch_obj, dict):
        raise GateValidationError("outer_not_dict")
    _req_str_eq(dispatch_obj, "status", "PASS", "outer")
    _req_str_eq(dispatch_obj, "head", expected_head, "outer")
    _req_int_eq(dispatch_obj, "pins_verified", expected_pins, "outer")
    if "pins_total" in dispatch_obj:
        _req_int_eq(dispatch_obj, "pins_total", expected_pins, "outer")
    _req_bool_eq(dispatch_obj, "ast_all_0_0_0", True, "outer")
    _req_bool_eq(dispatch_obj, "semantic_contracts_enforced", True, "outer")
    neg_rejected = _req_int_ge(dispatch_obj, "neg_tests_rejected", EXPECTED_PREFLIGHT_NEG_TESTS, "outer")
    neg_total = _req_int_ge(dispatch_obj, "neg_tests_total", EXPECTED_PREFLIGHT_NEG_TESTS, "outer")
    if neg_rejected != neg_total:
        raise GateValidationError(f"outer_neg_mismatch:{neg_rejected}!={neg_total}")
    ug = _req_dict(dispatch_obj, "unified_gate", "outer")
    _req_str_eq(ug, "status", "PASS", "outer.ug")
    _req_str_eq(ug, "gate_label", EXPECTED_GATE_LABEL, "outer.ug")
    # Reconcile nested unified_gate["repo_head"] == dispatch_obj["head"] == expected_head.
    _req_str_eq(ug, "repo_head", expected_head, "outer.ug")
    if ug["repo_head"] != dispatch_obj["head"]:
        raise GateValidationError("outer_ug_head_mismatch")
    exec_tracks = ug.get("executed_tracks")
    if exec_tracks != list(EXPECTED_TRACKS):
        raise GateValidationError(f"outer_ug_executed_tracks_mismatch:{exec_tracks!r}")
    _req_int_eq(ug, "tracks_passed", len(EXPECTED_TRACKS), "outer.ug")
    _req_int_eq(ug, "tracks_total", len(EXPECTED_TRACKS), "outer.ug")
    ug_tracks = _req_dict(ug, "tracks", "outer.ug")
    if set(ug_tracks.keys()) != set(EXPECTED_TRACKS):
        raise GateValidationError(f"outer_ug_tracks_keys_mismatch:{sorted(ug_tracks.keys())}")
    for tid in EXPECTED_TRACKS:
        validate_track_record(
            tid,
            ug_tracks[tid],
            require_empty_skipped=True,
            require_semantic_contract=True,
            expected_pins=expected_pins,
        )
    return dispatch_obj


def validate_ast_invariants(py_path: Path) -> dict:
    raw = py_path.read_bytes()
    crlf = raw.count(b"\r\n")
    bare_cr = raw.count(b"\r") - crlf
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
    return {
        "floats": floats,
        "asserts": asserts,
        "divs": divs,
        "crlf": crlf,
        "bare_cr": bare_cr,
    }
