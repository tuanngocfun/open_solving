#!/usr/bin/env python3
"""Wave 83 Unified Gate Validator (AST 0/0/0, fail-closed, 664 transitive pins).

Closes every interface limitation noted in wave82/review/gate/GATE_REVIEW.md:
- Detail-level reconciliation for T01 (non-empty 3 pilot + 10 batch10 full-GCD records,
  disjointness, exact Fraction < 1 bounds, 13+544=557), T02 (strict q=17 60/14/14 74/16
  vs q>=19 60/16/12 76/22 separation, unimodular proof & 90/90 sharpness), T04 (74/4/0 &
  4/4/0 explicit witness lists, separated ledgers, W81 gaps 1..4), T05 (M6 2136 + AP +
  W81 gap 5 tie_fixed_lb_orbits=9), T07 (distinct_prime_order_pairs=10157 &
  distinct_order_values_e=9169, separated historical gaps 85 & 678).
- Outer dispatch requires unified_gate["errors"] == [], unified_gate["total_checks_passed"]
  matching exact sum of per-track checks, and nested repo_head == head == expected_head.
"""
from __future__ import annotations

import ast
import json
from fractions import Fraction
from pathlib import Path

EXPECTED_TRACKS = ("T01", "T02", "T03", "T04", "T05", "T06", "T07", "T08", "T09")
EXPECTED_GATE_LABEL = "W83_UNIFIED_GATE_RELEASE_ALL_TRACKS"
EXPECTED_PREFLIGHT_NEG_TESTS = 17
DEFAULT_EXPECTED_PINS = 664
EXPECTED_HEAD_DEFAULT = "035e23d5e6073bad03737d4460c7500e370c69a0"
DEFAULT_BRANCH_HEAD = "b4437020f3761252f5f7538008176fa3496f2009"

EXPECTED_SCRIPTS = {
    "T01": "w83_t01_ge100_batch10_full_gcd.py",
    "T02": "w83_t02_cover_q17_fix_and_unimodular.py",
    "T03": "w83_t03_arithmetic_prime_crt_bridge.py",
    "T04": "w83_t04_78roots_74_4_0_and_rank2_witnesses.py",
    "T05": "w83_t05_m6_2136_and_ap_regression.py",
    "T06": "w83_t06_canonical_m3_m2_regression.py",
    "T07": "w83_t07_provenance_and_issue3_audit.py",
    "T08": "w83_t08_gate_selftest.py",
    "T09": "w83_t09_certs_and_w82_manifest.py",
}

TRACK_ALIASES = {
    "T01": ("T01", "W83-T01", "W83_T01"),
    "T02": ("T02", "W83-T02", "W83_T02"),
    "T03": ("T03", "W83-T03", "W83_T03"),
    "T04": ("T04", "W83-T04", "W83_T04"),
    "T05": ("T05", "W83-T05", "W83_T05"),
    "T06": ("T06", "W83-T06", "W83_T06"),
    "T07": ("T07", "W83-T07", "W83_T07"),
    "T08": ("T08", "W83-T08", "W83_T08"),
    "T09": ("T09", "W83-T09", "W83_T09"),
}


class GateValidationError(ValueError):
    """Fail-closed validation error for Wave 83 gate & dispatch contracts."""


def _is_strict_int(val) -> bool:
    return isinstance(val, int) and not isinstance(val, bool)


def _is_strict_true(val) -> bool:
    return isinstance(val, bool) and val is True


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


def _req_list(obj: dict, key: str, ctx: str) -> list:
    if key not in obj or not isinstance(obj[key], list):
        raise GateValidationError(f"missing_or_bad_list:{ctx}:{key}")
    return obj[key]


def _parse_frac_field(val, ctx: str) -> Fraction:
    if isinstance(val, str) and val.strip():
        try:
            return Fraction(val)
        except Exception as exc:
            raise GateValidationError(f"bad_fraction:{ctx}:{val!r}") from exc
    if isinstance(val, dict) and "fraction" in val and isinstance(val["fraction"], str):
        try:
            return Fraction(val["fraction"])
        except Exception as exc:
            raise GateValidationError(f"bad_fraction_dict:{ctx}:{val!r}") from exc
    raise GateValidationError(f"missing_fraction:{ctx}")


def _validate_w83_semantic_contract(
    expected_track: str,
    record: dict,
    expected_head: str,
    expected_pins: int,
) -> None:
    if expected_track == "T01":
        _req_str_eq(
            record,
            "census_sha256",
            "fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d",
            "T01",
        )
        _req_int_eq(record, "public_ge100_total", 557, "T01")
        _req_int_eq(record, "remaining_after_w82_pilots", 554, "T01")
        _req_int_eq(record, "remaining_positive_known_margin_count", 306, "T01")
        pilots = _req_list(record, "w82_pilot_reverification", "T01")
        if len(pilots) != 3:
            raise GateValidationError(f"t01_pilots_len_mismatch:{len(pilots)}")
        pilot_ids = set()
        for idx, prow in enumerate(pilots):
            if not isinstance(prow, dict) or len(prow) == 0:
                raise GateValidationError(f"t01_empty_pilot_record:{idx}")
            lid = prow.get("L")
            if not _is_strict_int(lid):
                raise GateValidationError(f"t01_pilot_bad_L:{idx}")
            pilot_ids.add(lid)
            _req_bool_eq(prow, "excluded_strictly_below_1", True, f"T01.pilot[{idx}]")
            fval = _parse_frac_field(prow.get("full_net_upper_bound"), f"T01.pilot[{idx}].full_net")
            if not (fval < 1):
                raise GateValidationError(f"t01_pilot_not_below_1:{lid}:{fval}")
        if pilot_ids != {10057320, 10515600, 10932480}:
            raise GateValidationError(f"t01_pilot_ids_mismatch:{sorted(pilot_ids)}")
        b10 = _req_list(record, "batch10_results", "T01")
        if len(b10) != 10:
            raise GateValidationError(f"t01_batch10_len_mismatch:{len(b10)}")
        b10_ids = set()
        for idx, brow in enumerate(b10):
            if not isinstance(brow, dict) or len(brow) == 0:
                raise GateValidationError(f"t01_empty_batch10_record:{idx}")
            lid = brow.get("L")
            if not _is_strict_int(lid) or lid in pilot_ids or lid in b10_ids:
                raise GateValidationError(f"t01_batch10_dup_or_pilot_L:{lid}")
            b10_ids.add(lid)
            gsha = brow.get("gcd_sha256")
            if not isinstance(gsha, str) or len(gsha) != 64:
                raise GateValidationError(f"t01_batch10_bad_gcd_sha256:{lid}")
            mp = brow.get("matched_pairs")
            if not isinstance(mp, list) or len(mp) == 0:
                raise GateValidationError(f"t01_batch10_empty_matched_pairs:{lid}")
            _req_bool_eq(brow, "excluded_strictly_below_1", True, f"T01.b10[{idx}]")
            _req_bool_eq(brow, "has_unfactored_residual", False, f"T01.b10[{idx}]")
            fval = _parse_frac_field(brow.get("full_net_upper_bound"), f"T01.b10[{idx}].full_net")
            if not (fval < 1):
                raise GateValidationError(f"t01_batch10_not_below_1:{lid}:{fval}")
        bsum = _req_dict(record, "batch10_summary", "T01")
        _req_int_eq(bsum, "attempted", 10, "T01.bsum")
        _req_int_eq(bsum, "newly_excluded_strictly_below_1", 10, "T01.bsum")
        _req_int_eq(bsum, "failed_count", 0, "T01.bsum")
        _req_int_eq(bsum, "unfactored_residual_count", 0, "T01.bsum")
        _req_int_eq(bsum, "cumulative_public_ge100_excluded", 13, "T01.bsum")
        _req_int_eq(bsum, "remaining_open_public_ge100", 544, "T01.bsum")
        if bsum["cumulative_public_ge100_excluded"] + bsum["remaining_open_public_ge100"] != 557:
            raise GateValidationError("t01_cumulative_sum_mismatch")

    elif expected_track == "T02":
        mc = _req_dict(record, "modular_classification", "T02")
        # Strict q=17 60/14/14 -> 74/16 separation (blocks Wave 82 q=17 76/22 bug).
        q17 = _req_dict(mc, "17", "T02.mc")
        _req_int_eq(q17, "c_only", 60, "T02.mc.17")
        _req_int_eq(q17, "d_only", 14, "T02.mc.17")
        _req_int_eq(q17, "both", 14, "T02.mc.17")
        if q17["c_only"] + q17["d_only"] + q17["both"] != 88:
            raise GateValidationError("t02_q17_pair_sum_mismatch")
        _req_int_eq(q17, "mandatory_equations", 74, "T02.mc.17")
        _req_int_eq(q17, "forcing_rectangles", 16, "T02.mc.17")
        _req_int_eq(q17, "coeff_rank", 33, "T02.mc.17")
        _req_bool_eq(q17, "consistent_nonzero_tilt", False, "T02.mc.17")
        for qk in ("19", "23", "29"):
            qrow = _req_dict(mc, qk, "T02.mc")
            _req_int_eq(qrow, "c_only", 60, f"T02.mc.{qk}")
            _req_int_eq(qrow, "d_only", 16, f"T02.mc.{qk}")
            _req_int_eq(qrow, "both", 12, f"T02.mc.{qk}")
            _req_int_eq(qrow, "mandatory_equations", 76, f"T02.mc.{qk}")
            _req_int_eq(qrow, "forcing_rectangles", 22, f"T02.mc.{qk}")
            _req_bool_eq(qrow, "consistent_nonzero_tilt", False, f"T02.mc.{qk}")
        up = _req_dict(record, "unimodular_proof", "T02")
        _req_int_eq(up, "num_c_only_equations", 60, "T02.up")
        _req_int_eq(up, "num_abc_variables", 32, "T02.up")
        _req_int_eq(up, "num_unit_pivots", 29, "T02.up")
        _req_int_eq(up, "num_residual_rows_nonzero", 0, "T02.up")
        _req_int_eq(up, "affine_determinant", -1, "T02.up")
        _req_int_eq(up, "direct_29x29_minor_det", 1, "T02.up")
        _req_int_eq(up, "d_required_count", 16, "T02.up")
        _req_int_eq(up, "total_output_slots_required", 29, "T02.up")
        s90 = _req_dict(record, "sharpness_90", "T02")
        _req_int_eq(s90, "instances_verified", 90, "T02.s90")
        _req_int_eq(s90, "instances_failed", 0, "T02.s90")
        _req_int_eq(s90, "output_slots_per_instance", 29, "T02.s90")

    elif expected_track == "T03":
        inv = _req_dict(record, "inventory", "T03")
        _req_int_eq(inv, "distinct_finite_cover_keys", 8, "T03.inv")
        crt = _req_list(record, "crt_boundary", "T03")
        if len(crt) != 6:
            raise GateValidationError(f"t03_crt_boundary_len_mismatch:{len(crt)}")
        for idx, pair_row in enumerate(crt):
            if not isinstance(pair_row, dict) or len(pair_row) == 0:
                raise GateValidationError(f"t03_empty_crt_row:{idx}")
        pb = _req_dict(record, "prime_label_joint_order_bridge", "T03")
        if len(pb) == 0:
            raise GateValidationError("t03_empty_prime_bridge")

    elif expected_track == "T04":
        # Closes W81 Council gaps 1..4 + full 74/4/0 & 4/4/0 detail reconciliation.
        _req_int_eq(record, "strata_completely_factored", 56, "T04")
        _req_int_eq(record, "bezout_identities_verified", 116, "T04")
        _req_int_eq(record, "max_bezout_cgcd_bits", 302, "T04")
        _req_int_eq(record, "max_resultant_gcd_bits", 785, "T04")
        _req_int_eq(record, "exceptional_proper_primes_total", 201, "T04")
        _req_int_eq(record, "exceptional_proper_primes_unique", 106, "T04")
        _req_int_eq(record, "w4_consistent_exceptions_total", 118, "T04")
        _req_int_eq(record, "w4_consistent_exceptions_q_le_307", 42, "T04")
        _req_int_eq(record, "w4_consistent_exceptions_q_gt_307", 76, "T04")
        if (
            record["w4_consistent_exceptions_q_le_307"]
            + record["w4_consistent_exceptions_q_gt_307"]
            != record["w4_consistent_exceptions_total"]
        ):
            raise GateValidationError("t04_w4_partition_mismatch")
        _req_bool_eq(record, "ledgers_explicitly_separated", True, "T04")
        _req_bool_eq(record, "naive_sum_forbidden", True, "T04")
        p78 = _req_dict(record, "specialization_78_partition", "T04")
        _req_int_eq(p78, "total", 78, "T04.p78")
        _req_int_eq(p78, "proven_inconsistent_count", 74, "T04.p78")
        _req_int_eq(p78, "genuine_local_cover_count", 4, "T04.p78")
        _req_int_eq(p78, "undecided_count", 0, "T04.p78")
        if (
            p78["proven_inconsistent_count"]
            + p78["genuine_local_cover_count"]
            + p78["undecided_count"]
            != p78["total"]
        ):
            raise GateValidationError("t04_p78_sum_mismatch")
        p78_covers = _req_list(p78, "genuine_local_cover", "T04.p78")
        if len(p78_covers) != 4:
            raise GateValidationError(f"t04_p78_covers_len_mismatch:{len(p78_covers)}")
        p78_elim = _req_list(p78, "proven_inconsistent", "T04.p78")
        if len(p78_elim) != 74:
            raise GateValidationError(f"t04_p78_elim_len_mismatch:{len(p78_elim)}")
        p8 = _req_dict(record, "exceptions_8_partition", "T04")
        _req_int_eq(p8, "total", 8, "T04.p8")
        _req_int_eq(p8, "proven_inconsistent_count", 4, "T04.p8")
        _req_int_eq(p8, "genuine_local_cover_count", 4, "T04.p8")
        _req_int_eq(p8, "undecided_count", 0, "T04.p8")
        p8_covers = _req_list(p8, "genuine_local_cover", "T04.p8")
        if len(p8_covers) != 4:
            raise GateValidationError(f"t04_p8_covers_len_mismatch:{len(p8_covers)}")
        p8_elim = _req_list(p8, "proven_inconsistent", "T04.p8")
        if len(p8_elim) != 4:
            raise GateValidationError(f"t04_p8_elim_len_mismatch:{len(p8_elim)}")

    elif expected_track == "T05":
        m6 = _req_dict(record, "m6_bounds", "T05")
        _req_int_eq(m6, "capacity_table_rows", 6144, "T05.m6")
        _req_int_eq(m6, "q13_fresh_capacity_matches", 128, "T05.m6")
        w64 = _req_dict(m6, "width_64_models", "T05.m6")
        w128 = _req_dict(m6, "width_128_models", "T05.m6")
        if len(w64) < 3 or len(w128) < 3:
            raise GateValidationError("t05_m6_models_incomplete")
        # Closes W81 Council gap 5 (tie_fixed_lb_orbits == 9 > 0 and 8+9+3 == 20).
        q17a = _req_dict(record, "q17_audit", "T05")
        _req_int_eq(q17a, "covers_verified", 224, "T05.q17")
        _req_int_eq(q17a, "orbits_verified", 20, "T05.q17")
        _req_int_eq(q17a, "strict_drops", 8, "T05.q17")
        _req_int_eq(q17a, "tie_fixed_lb_orbits", 9, "T05.q17")
        _req_int_eq(q17a, "upper_only", 3, "T05.q17")
        if q17a["strict_drops"] + q17a["tie_fixed_lb_orbits"] + q17a["upper_only"] != q17a["orbits_verified"]:
            raise GateValidationError("t05_orbit_partition_mismatch")
        ap1 = _req_dict(record, "ap_single_residue", "T05")
        _req_int_eq(ap1, "configs_tested", 2040, "T05.ap1")
        _req_int_eq(ap1, "necessary_consistent", 92, "T05.ap1")
        _req_int_eq(ap1, "full_covers", 0, "T05.ap1")
        ap2 = _req_dict(record, "ap_two_residue_extension", "T05")
        _req_int_eq(ap2, "configs_tested", 15564, "T05.ap2")
        _req_int_eq(ap2, "necessary_consistent", 1102, "T05.ap2")
        _req_int_eq(ap2, "full_covers", 18, "T05.ap2")
        _req_bool_eq(record, "b1_b5_all_open", True, "T05")

    elif expected_track == "T06":
        _req_str_eq(record, "repo_head", expected_head, "T06")
        cts = _req_dict(record, "counts", "T06")
        _req_int_eq(cts, "t03_survivors", 0, "T06.counts")
        _req_int_eq(cts, "t03_distinct_primes", 92, "T06.counts")
        _req_int_eq(cts, "t03_cert_nodes", 117, "T06.counts")
        _req_int_eq(cts, "t04_exhaustive_keys", 75, "T06.counts")
        _req_int_eq(cts, "t04_generic_rank2_shapes", 4, "T06.counts")
        _req_int_eq(cts, "t04_max_cubic_resultant_bits", 77, "T06.counts")
        _req_int_eq(cts, "rank3_strata", 63, "T06.counts")
        _req_int_eq(cts, "rank3_generically_eliminated", 62, "T06.counts")
        _req_int_eq(cts, "rank3_generic_survivors", 1, "T06.counts")
        if cts["rank3_generically_eliminated"] + cts["rank3_generic_survivors"] != cts["rank3_strata"]:
            raise GateValidationError("t06_rank3_sum_mismatch")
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
        _req_int_eq(record, "historical_s19_originals_missing", 85, "T07")
        _req_int_eq(record, "historical_s18_delta_rows_unresolved", 678, "T07")
        _req_int_eq(record, "public_ge100_remaining_outside_w82_pilot", 554, "T07")
        s19 = _req_dict(record, "s19_exact_closure", "T07")
        _req_int_eq(s19, "periods_closed", 85, "T07.s19")
        _req_int_eq(s19, "known_prime_occurrences", 6045, "T07.s19")
        _req_int_eq(s19, "residual_prime_occurrences", 36, "T07.s19")
        _req_int_eq(s19, "prime_occurrences", 6081, "T07.s19")
        if s19["known_prime_occurrences"] + s19["residual_prime_occurrences"] != s19["prime_occurrences"]:
            raise GateValidationError("t07_prime_occ_sum_mismatch")
        ge = _req_dict(record, "ge100_census", "T07")
        _req_int_eq(ge, "total_targets", 557, "T07.ge100")
        _req_int_eq(ge, "known_mass_ge1", 557, "T07.ge100")
        _req_int_eq(ge, "prime_occurrences", 49240, "T07.ge100")
        _req_int_eq(ge, "distinct_prime_order_pairs", 10157, "T07.ge100")
        _req_int_eq(ge, "distinct_order_values_e", 9169, "T07.ge100")

    elif expected_track == "T08":
        nt = _req_int_ge(record, "neg_tests_total", 145, "T08")
        nr = _req_int_ge(record, "neg_tests_rejected", 145, "T08")
        if nr != nt:
            raise GateValidationError(f"t08_neg_total_mismatch:rejected={nr},total={nt}")
        _req_int_ge(record, "w81_council_gap_negatives", 5, "T08")
        _req_int_eq(record, "expected_pins", expected_pins, "T08")
        _req_bool_eq(record, "outer_dispatch_positive_accepted", True, "T08")

    elif expected_track == "T09":
        _req_str_eq(record, "repo_head", expected_head, "T09")
        _req_int_eq(record, "primes_certified", 90, "T09")
        _req_int_eq(record, "pocklington_nodes", 100, "T09")
        _req_int_ge(record, "negative_schema_tests_rejected", 24, "T09")
        sm = _req_dict(record, "wave82_source_manifest", "T09")
        _req_int_eq(sm, "verified", 14, "T09.sm")
        _req_int_eq(sm, "mismatches", 0, "T09.sm")
        rm = _req_dict(record, "wave82_review_manifest", "T09")
        _req_int_eq(rm, "verified", 71, "T09.rm")
        _req_int_eq(rm, "total_files_incl_manifest", 72, "T09.rm")
        _req_int_eq(rm, "mismatches", 0, "T09.rm")
    else:
        raise GateValidationError(f"unknown_track:{expected_track}")


def validate_track_record(
    expected_track: str,
    record: dict,
    *,
    require_empty_skipped: bool = True,
    require_semantic_contract: bool = True,
    expected_head: str = EXPECTED_HEAD_DEFAULT,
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
        _validate_w83_semantic_contract(expected_track, record, expected_head, expected_pins)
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
    expected_head: str = EXPECTED_HEAD_DEFAULT,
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
        expected_head=expected_head,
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
    if "errors" in dispatch_obj:
        derrs = dispatch_obj["errors"]
        if not isinstance(derrs, list) or len(derrs) != 0:
            raise GateValidationError(f"outer_errors_nonempty:{derrs!r}")
    ug = _req_dict(dispatch_obj, "unified_gate", "outer")
    _req_str_eq(ug, "status", "PASS", "outer.ug")
    _req_str_eq(ug, "gate_label", EXPECTED_GATE_LABEL, "outer.ug")
    _req_str_eq(ug, "repo_head", expected_head, "outer.ug")
    if ug["repo_head"] != dispatch_obj["head"]:
        raise GateValidationError("outer_ug_head_mismatch")
    ug_errs = _req_list(ug, "errors", "outer.ug")
    if len(ug_errs) != 0:
        raise GateValidationError(f"outer_ug_errors_nonempty:{ug_errs!r}")
    exec_tracks = ug.get("executed_tracks")
    if exec_tracks != list(EXPECTED_TRACKS):
        raise GateValidationError(f"outer_ug_executed_tracks_mismatch:{exec_tracks!r}")
    _req_int_eq(ug, "tracks_passed", len(EXPECTED_TRACKS), "outer.ug")
    _req_int_eq(ug, "tracks_total", len(EXPECTED_TRACKS), "outer.ug")
    ug_tracks = _req_dict(ug, "tracks", "outer.ug")
    if set(ug_tracks.keys()) != set(EXPECTED_TRACKS):
        raise GateValidationError(f"outer_ug_tracks_keys_mismatch:{sorted(ug_tracks.keys())}")
    expected_checks_sum = 0
    for tid in EXPECTED_TRACKS:
        rec = validate_track_record(
            tid,
            ug_tracks[tid],
            require_empty_skipped=True,
            require_semantic_contract=True,
            expected_head=expected_head,
            expected_pins=expected_pins,
        )
        expected_checks_sum += len(rec["checks"])
    _req_int_eq(ug, "total_checks_passed", expected_checks_sum, "outer.ug")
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
