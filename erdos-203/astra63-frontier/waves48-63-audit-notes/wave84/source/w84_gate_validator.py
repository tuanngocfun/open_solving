#!/usr/bin/env python3
"""Wave 84 Unified Gate Validator (AST 0/0/0, fail-closed, 766 transitive pins).

Implements Wave 83 Council recommendations (wave83/review/council/GATE_PEER.md &
NEXT_PRIORITIES.md):
- Non-RELEASE audit gate label ("W84_UNIFIED_GATE_AUDIT_ALL_TRACKS") so execution
  success is never conflated with a mathematical release verdict.
- Fail-closed T01 validation: exact 13 prior + 10 W84 batch10 records, zero overlap,
  zero uncertified MR probable primes, exact Fraction < 1 on BOTH exact_bound and
  conservative_ap_bound, 23 + 534 == 557, and 248-target exact MW matching screen.
- T02 exact K=500 (15997/18001/22028/28029) and K=1000 (31926/35941/43990/55985)
  per-direction sum reconciliation + q-nondividing uniform fiber law.
- T03 q=17 wrap fix (60/14/14, 74/16), >=22 necessary corollary, integer elapsed_ms,
  and 4-pair two-moduli CRT census.
- T04 AP all-large-prime theorem (1012 certs + 4 families), q=17 4,330 C-only
  membership closure, and M6 2,136 regression.
- T05/T06/T07/T08/T09 full detail & cross-track ID-join reconciliation.
"""
from __future__ import annotations

import ast
import json
from fractions import Fraction
from pathlib import Path

EXPECTED_TRACKS = ("T01", "T02", "T03", "T04", "T05", "T06", "T07", "T08", "T09")
EXPECTED_GATE_LABEL = "W84_UNIFIED_GATE_AUDIT_ALL_TRACKS"
EXPECTED_PREFLIGHT_NEG_TESTS = 17
DEFAULT_EXPECTED_PINS = 766
EXPECTED_HEAD_DEFAULT = "9bc26314f58b79f950fc30ef8277b8be8708ad64"
DEFAULT_BRANCH_HEAD = "b4437020f3761252f5f7538008176fa3496f2009"

EXPECTED_SCRIPTS = {
    "T01": "w84_t01_ge100_batch10_failclosed.py",
    "T02": "w84_t02_arithmetic_bridge_k_and_nondiv.py",
    "T03": "w84_t03_two_moduli_crt_compatibility.py",
    "T04": "w84_t04_ap_allprime_and_q17_membership.py",
    "T05": "w84_t05_roots_74_4_0_and_canonical_m3_m2.py",
    "T06": "w84_t06_provenance_issue3_and_w83_manifests.py",
    "T07": "w84_t07_certs_schema_and_governance.py",
    "T08": "w84_t08_gate_selftest.py",
    "T09": "w84_t09_cross_track_reconciler.py",
}

EXPECTED_W84_BATCH10_IDS = (
    10879920,
    10068480,
    10044000,
    10728900,
    10350000,
    10838880,
    10174500,
    10532160,
    10592400,
    10627200,
)

EXPECTED_K500_TOTALS = {"17": 15997, "19": 18001, "23": 22028, "29": 28029}
EXPECTED_K1000_TOTALS = {"17": 31926, "19": 35941, "23": 43990, "29": 55985}
EXPECTED_K1000_GAINS = {"17": 15929, "19": 17940, "23": 21962, "29": 27956}


class GateValidationError(ValueError):
    """Fail-closed Wave 84 gate validation error."""


def _req_dict(obj: dict, key: str, ctx: str) -> dict:
    val = obj.get(key)
    if not isinstance(val, dict):
        raise GateValidationError(f"{ctx}:missing_or_non_dict:{key}")
    return val


def _req_list(obj: dict, key: str, ctx: str) -> list:
    val = obj.get(key)
    if not isinstance(val, list):
        raise GateValidationError(f"{ctx}:missing_or_non_list:{key}")
    return val


def _req_int_eq(obj: dict, key: str, expected: int, ctx: str) -> int:
    val = obj.get(key)
    if type(val) is not int or val != expected:
        raise GateValidationError(f"{ctx}:int_mismatch:{key}:expected={expected},got={val!r}")
    return val


def _req_int_ge(obj: dict, key: str, minimum: int, ctx: str) -> int:
    val = obj.get(key)
    if type(val) is not int or val < minimum:
        raise GateValidationError(f"{ctx}:int_below_min:{key}:min={minimum},got={val!r}")
    return val


def _req_bool_eq(obj: dict, key: str, expected: bool, ctx: str) -> bool:
    val = obj.get(key)
    if type(val) is not bool or val is not expected:
        raise GateValidationError(f"{ctx}:bool_mismatch:{key}:expected={expected},got={val!r}")
    return val


def _req_str_eq(obj: dict, key: str, expected: str, ctx: str) -> str:
    val = obj.get(key)
    if not isinstance(val, str) or val != expected:
        raise GateValidationError(f"{ctx}:str_mismatch:{key}:expected={expected!r},got={val!r}")
    return val


def _parse_frac_lt_one(val: object, label: str) -> Fraction:
    if not isinstance(val, str) or "/" not in val:
        raise GateValidationError(f"{label}:bad_fraction_str:{val!r}")
    parts = val.split("/")
    if len(parts) != 2:
        raise GateValidationError(f"{label}:bad_fraction_parts:{val!r}")
    try:
        num = int(parts[0])
        den = int(parts[1])
    except ValueError as exc:
        raise GateValidationError(f"{label}:non_int_fraction:{val!r}") from exc
    if den <= 0 or num <= 0 or num >= den:
        raise GateValidationError(f"{label}:bound_not_in_open_0_1:{val!r}")
    return Fraction(num, den)


def _validate_t01(rec: dict) -> None:
    ctx = "T01"
    _req_int_eq(rec, "public_ge100_total", 557, ctx)
    _req_str_eq(rec, "census_sha256", "fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d", ctx)
    prior = _req_list(rec, "prior_13_reverification", ctx)
    if len(prior) != 13:
        raise GateValidationError(f"{ctx}:prior_13_len:{len(prior)}")
    prior_ids = set()
    for idx, item in enumerate(prior):
        if not isinstance(item, dict):
            raise GateValidationError(f"{ctx}:prior_item_not_dict:{idx}")
        pid = item.get("id")
        if type(pid) is not int or pid in prior_ids:
            raise GateValidationError(f"{ctx}:prior_bad_or_dup_id:{pid!r}")
        prior_ids.add(pid)
        _req_bool_eq(item, "excluded", True, f"{ctx}.prior[{idx}]")
        _parse_frac_lt_one(item.get("exact_bound"), f"{ctx}.prior[{idx}].exact_bound")
        _parse_frac_lt_one(item.get("conservative_ap_bound"), f"{ctx}.prior[{idx}].ap_bound")

    batch = _req_list(rec, "w84_batch10_results", ctx)
    if len(batch) != 10:
        raise GateValidationError(f"{ctx}:batch10_len:{len(batch)}")
    batch_ids = []
    seen_batch = set()
    for idx, item in enumerate(batch):
        if not isinstance(item, dict):
            raise GateValidationError(f"{ctx}:batch_item_not_dict:{idx}")
        bid = item.get("id")
        if type(bid) is not int or bid in seen_batch or bid in prior_ids:
            raise GateValidationError(f"{ctx}:batch_bad_or_overlap_id:{bid!r}")
        seen_batch.add(bid)
        batch_ids.append(bid)
        _req_bool_eq(item, "excluded", True, f"{ctx}.batch[{idx}]")
        rstat = item.get("residual_status")
        if rstat not in ("trivial_one", "certified_prime_factored", "uncertified_ap_capped"):
            raise GateValidationError(f"{ctx}.batch[{idx}]:bad_residual_status:{rstat!r}")
        _parse_frac_lt_one(item.get("conservative_ap_bound"), f"{ctx}.batch[{idx}].ap_bound")
        if rstat != "uncertified_ap_capped":
            _parse_frac_lt_one(item.get("exact_bound"), f"{ctx}.batch[{idx}].exact_bound")
    if tuple(batch_ids) != EXPECTED_W84_BATCH10_IDS:
        raise GateValidationError(f"{ctx}:batch10_ids_mismatch:{batch_ids}")

    summ = _req_dict(rec, "w84_batch10_summary", ctx)
    _req_int_eq(summ, "attempted", 10, f"{ctx}.summary")
    _req_int_eq(summ, "newly_excluded_count", 10, f"{ctx}.summary")
    _req_int_eq(summ, "excluded_under_pure_ap_cap", 10, f"{ctx}.summary")
    _req_int_eq(summ, "cumulative_public_ge100_excluded", 23, f"{ctx}.summary")
    _req_int_eq(summ, "remaining_open_public_ge100", 534, f"{ctx}.summary")
    _req_int_eq(summ, "uncertified_ap_capped_count", 0, f"{ctx}.summary")
    if summ["cumulative_public_ge100_excluded"] + summ["remaining_open_public_ge100"] != 557:
        raise GateValidationError(f"{ctx}:cumulative_plus_open_ne_557")

    mw = _req_dict(rec, "max_weight_matching_screen_248", ctx)
    _req_int_eq(mw, "screened_count", 248, f"{ctx}.mw248")
    _req_int_eq(mw, "flipped_to_positive_known_margin", 2, f"{ctx}.mw248")
    flipped = _req_list(mw, "flipped_targets", f"{ctx}.mw248")
    if len(flipped) != 2:
        raise GateValidationError(f"{ctx}.mw248:flipped_len:{len(flipped)}")

    gov = _req_dict(rec, "governance", ctx)
    _req_str_eq(gov, "pr_2", "HOLD", f"{ctx}.gov")
    _req_str_eq(gov, "erdos_203_status", "OPEN", f"{ctx}.gov")


def _validate_t02(rec: dict) -> None:
    ctx = "T02"
    k500 = _req_dict(rec, "cutoff_k500", ctx)
    k1000 = _req_dict(rec, "cutoff_k1000", ctx)
    gains = _req_dict(rec, "marginal_gain_k1000_over_k500", ctx)
    for q_str, exp500 in EXPECTED_K500_TOTALS.items():
        d500 = _req_dict(k500, q_str, f"{ctx}.k500")
        d1000 = _req_dict(k1000, q_str, f"{ctx}.k1000")
        dgain = _req_dict(gains, q_str, f"{ctx}.gain")
        t500 = _req_int_eq(d500, "minimum_prime_count", exp500, f"{ctx}.k500.{q_str}")
        t1000 = _req_int_eq(d1000, "minimum_prime_count", EXPECTED_K1000_TOTALS[q_str], f"{ctx}.k1000.{q_str}")
        tgain = _req_int_eq(dgain, "total_gain", EXPECTED_K1000_GAINS[q_str], f"{ctx}.gain.{q_str}")
        if t1000 - t500 != tgain:
            raise GateValidationError(f"{ctx}:gain_arithmetic_mismatch:{q_str}")
        by_dir_1000 = _req_dict(d1000, "directions", f"{ctx}.k1000.{q_str}")
        dir_sum = 0
        for dkey in ("0", "inf", "1", "-1"):
            dentry = _req_dict(by_dir_1000, dkey, f"{ctx}.k1000.{q_str}.dirs")
            val = _req_int_ge(dentry, "minimum_prime_count", 1, f"{ctx}.k1000.{q_str}.{dkey}")
            dir_sum += val
        if dir_sum != t1000:
            raise GateValidationError(f"{ctx}.k1000.{q_str}:dir_sum_ne_total:{dir_sum}!={t1000}")

    nondiv = _req_dict(rec, "nondiv_uniform_fiber_law", ctx)
    by_q = _req_dict(nondiv, "by_q", f"{ctx}.nondiv")
    for q_str in ("17", "19", "23", "29"):
        qd = _req_dict(by_q, q_str, f"{ctx}.nondiv.by_q")
        _req_int_eq(qd, "attenuation_factor_q", int(q_str), f"{ctx}.nondiv.{q_str}")


def _validate_t03(rec: dict) -> None:
    ctx = "T03"
    _req_int_ge(rec, "elapsed_ms", 0, ctx)
    if "runtime_seconds" in rec:
        raise GateValidationError(f"{ctx}:legacy_runtime_seconds_present")
    pa = _req_dict(rec, "part_a_local_lifting_regression", ctx)
    mc = _req_dict(pa, "modular_classification", f"{ctx}.part_a")
    q17 = _req_dict(mc, "17", f"{ctx}.mc")
    _req_int_eq(q17, "c_only", 60, f"{ctx}.mc.17")
    _req_int_eq(q17, "d_only", 14, f"{ctx}.mc.17")
    _req_int_eq(q17, "both", 14, f"{ctx}.mc.17")
    _req_int_eq(q17, "mandatory_equations", 74, f"{ctx}.mc.17")
    _req_int_eq(q17, "forcing_rectangles", 16, f"{ctx}.mc.17")
    for q_str in ("19", "23", "29"):
        qd = _req_dict(mc, q_str, f"{ctx}.mc")
        _req_int_eq(qd, "mandatory_equations", 76, f"{ctx}.mc.{q_str}")
        _req_int_eq(qd, "forcing_rectangles", 22, f"{ctx}.mc.{q_str}")
    m22 = _req_dict(pa, "multiplicity_22_corollary", f"{ctx}.part_a")
    _req_int_eq(m22, "necessary_minimum_output_slots", 22, f"{ctx}.m22")
    _req_bool_eq(m22, "attainment_claimed", False, f"{ctx}.m22")

    pb = _req_dict(rec, "part_b_two_moduli_crt_census", ctx)
    pairs = _req_dict(pb, "pairs", f"{ctx}.part_b")
    expected_pairs = {"13,17": 88, "17,19": 57, "17,23": 44, "19,23": 44}
    for pk, exp_cnt in expected_pairs.items():
        pd = _req_dict(pairs, pk, f"{ctx}.pairs")
        _req_int_eq(pd, "primes_with_q1q2_div_ep", exp_cnt, f"{ctx}.pairs.{pk}")


def _validate_t04(rec: dict) -> None:
    ctx = "T04"
    ap = _req_dict(rec, "ap_all_large_prime", ctx)
    _req_int_eq(ap, "active_configurations", 1016, f"{ctx}.ap")
    _req_int_eq(ap, "contradictions", 1012, f"{ctx}.ap")
    _req_int_eq(ap, "cover_families", 4, f"{ctx}.ap")
    _req_int_eq(ap, "cover_samples_verified", 240, f"{ctx}.ap")
    q17m = _req_dict(rec, "q17_membership", ctx)
    _req_int_eq(q17m, "covers", 224, f"{ctx}.q17m")
    _req_int_eq(q17m, "cert_terms", 4330, f"{ctx}.q17m")
    _req_int_eq(q17m, "mandatory_c_only_verified", 4330, f"{ctx}.q17m")
    _req_int_eq(q17m, "bad_count", 0, f"{ctx}.q17m")
    reg = _req_dict(rec, "w83_t05_regression", ctx)
    _req_str_eq(reg, "w83_t05_status", "PASS", f"{ctx}.reg")
    w128 = _req_dict(reg, "w128_K_min", f"{ctx}.reg")
    _req_int_eq(w128, "council_multi_atom_cofactor", 2136, f"{ctx}.reg.w128")
    _req_str_eq(w128, "deficit_at_2135", "38921423/13676562900", f"{ctx}.reg.w128")


def _validate_t05(rec: dict) -> None:
    ctx = "T05"
    w4 = _req_dict(rec, "w4_bezout", ctx)
    _req_int_eq(w4, "strata_completely_factored", 56, f"{ctx}.w4")
    _req_int_eq(w4, "bezout_identities_verified", 116, f"{ctx}.w4")
    _req_int_eq(w4, "max_resultant_gcd_bits", 785, f"{ctx}.w4")
    _req_int_eq(w4, "max_bezout_cgcd_bits", 302, f"{ctx}.w4")
    ls = _req_dict(rec, "ledgers_separated", ctx)
    s78 = _req_dict(ls, "specialization_78_partition", f"{ctx}.ls")
    _req_int_eq(s78, "proven_inconsistent_count", 74, f"{ctx}.s78")
    _req_int_eq(s78, "genuine_local_cover_count", 4, f"{ctx}.s78")
    _req_int_eq(s78, "undecided_count", 0, f"{ctx}.s78")
    e8 = _req_dict(ls, "exceptions_8_partition", f"{ctx}.ls")
    _req_int_eq(e8, "proven_inconsistent_count", 4, f"{ctx}.e8")
    _req_int_eq(e8, "genuine_local_cover_count", 4, f"{ctx}.e8")
    _req_int_eq(e8, "undecided_count", 0, f"{ctx}.e8")


def _validate_t06(rec: dict) -> None:
    ctx = "T06"
    s19 = _req_dict(rec, "s19_exact_closure", ctx)
    _req_int_eq(s19, "periods_closed", 85, f"{ctx}.s19")
    _req_int_eq(s19, "distinct_primes", 2633, f"{ctx}.s19")
    ge = _req_dict(rec, "ge100_census", ctx)
    _req_int_eq(ge, "rows_verified", 557, f"{ctx}.ge100")
    _req_int_eq(ge, "total_occurrences", 49240, f"{ctx}.ge100")
    _req_int_eq(ge, "distinct_prime_order_pairs", 10157, f"{ctx}.ge100")
    _req_int_eq(ge, "distinct_order_values_e", 9169, f"{ctx}.ge100")
    hist = _req_dict(rec, "historical_provenance_separated", ctx)
    _req_int_eq(hist, "historical_s19_originals_missing", 85, f"{ctx}.hist")
    _req_int_eq(hist, "historical_s18_delta_rows_unresolved", 678, f"{ctx}.hist")
    gpq = _req_dict(rec, "git_private_queue_scan", ctx)
    _req_int_eq(gpq, "private_queue_hits", 0, f"{ctx}.git")
    w83s = _req_dict(rec, "wave83_source_manifest", ctx)
    _req_int_eq(w83s, "verified", 14, f"{ctx}.w83s")
    w83r = _req_dict(rec, "wave83_review_manifest", ctx)
    _req_int_eq(w83r, "verified", 86, f"{ctx}.w83r")


def _validate_t07(rec: dict, expected_head: str) -> None:
    ctx = "T07"
    cs = _req_dict(rec, "cert_schema", ctx)
    _req_int_eq(cs, "primes_certified", 90, f"{ctx}.cs")
    _req_int_eq(cs, "pocklington_nodes", 100, f"{ctx}.cs")
    _req_int_eq(cs, "negative_schema_tests_rejected", 24, f"{ctx}.cs")
    gov = _req_dict(rec, "governance", ctx)
    _req_str_eq(gov, "pr_2", "HOLD", f"{ctx}.gov")
    _req_str_eq(gov, "issue_3", "OPEN", f"{ctx}.gov")
    _req_str_eq(gov, "issue_4", "OPEN", f"{ctx}.gov")
    _req_str_eq(gov, "erdos_203", "OPEN", f"{ctx}.gov")
    _req_str_eq(gov, "default_branch_head", DEFAULT_BRANCH_HEAD, f"{ctx}.gov")
    _req_str_eq(gov, "pr_2_head", expected_head, f"{ctx}.gov")
    _req_bool_eq(gov, "private_w62_688_accessed", False, f"{ctx}.gov")


def _validate_t08(rec: dict, expected_head: str, expected_pins: int) -> None:
    ctx = "T08"
    _req_str_eq(rec, "expected_head", expected_head, ctx)
    _req_str_eq(rec, "repo_head_observed", expected_head, ctx)
    _req_int_eq(rec, "expected_pins", expected_pins, ctx)
    _req_int_eq(rec, "positive_controls_accepted", 9, ctx)
    _req_bool_eq(rec, "outer_dispatch_positive_accepted", True, ctx)
    _req_int_eq(rec, "repo_pycache_count", 0, ctx)
    neg_tot = _req_int_ge(rec, "neg_tests_total", 160, ctx)
    neg_rej = _req_int_eq(rec, "neg_tests_rejected", neg_tot, ctx)
    if neg_rej != neg_tot:
        raise GateValidationError(f"{ctx}:neg_mismatch")


def _validate_t09(rec: dict, expected_head: str, expected_pins: int) -> None:
    ctx = "T09"
    _req_str_eq(rec, "repo_head", expected_head, ctx)
    _req_int_eq(rec, "expected_pins", expected_pins, ctx)
    _req_int_eq(rec, "repo_pycache_count", 0, ctx)
    _req_int_eq(rec, "w84_scripts_audited", 11, ctx)
    _req_bool_eq(rec, "all_w84_scripts_ast_0_0_0", True, ctx)
    _req_int_eq(rec, "ge100_public_total", 557, ctx)
    _req_int_eq(rec, "ge100_cumulative_excluded", 23, ctx)
    _req_int_eq(rec, "ge100_remaining_open", 534, ctx)


def validate_track_record(
    track_id: str,
    rec: dict,
    *,
    require_empty_skipped: bool = True,
    require_semantic_contract: bool = True,
    expected_head: str = EXPECTED_HEAD_DEFAULT,
    expected_pins: int = DEFAULT_EXPECTED_PINS,
) -> dict:
    if track_id not in EXPECTED_TRACKS:
        raise GateValidationError(f"unknown_track:{track_id}")
    if not isinstance(rec, dict):
        raise GateValidationError(f"{track_id}:record_not_dict")
    _req_str_eq(rec, "status", "PASS", track_id)
    _req_str_eq(rec, "track", track_id, track_id)
    errs = _req_list(rec, "errors", track_id)
    if len(errs) != 0:
        raise GateValidationError(f"{track_id}:nonempty_errors:{errs!r}")
    if require_empty_skipped:
        sk = _req_list(rec, "skipped", track_id)
        if len(sk) != 0:
            raise GateValidationError(f"{track_id}:nonempty_skipped:{sk!r}")
    checks = _req_dict(rec, "checks", track_id)
    if len(checks) == 0:
        raise GateValidationError(f"{track_id}:empty_checks")
    for ck, cv in checks.items():
        if cv is not True:
            raise GateValidationError(f"{track_id}:check_failed:{ck}={cv!r}")
    if require_semantic_contract:
        if track_id == "T01":
            _validate_t01(rec)
        elif track_id == "T02":
            _validate_t02(rec)
        elif track_id == "T03":
            _validate_t03(rec)
        elif track_id == "T04":
            _validate_t04(rec)
        elif track_id == "T05":
            _validate_t05(rec)
        elif track_id == "T06":
            _validate_t06(rec)
        elif track_id == "T07":
            _validate_t07(rec, expected_head)
        elif track_id == "T08":
            _validate_t08(rec, expected_head, expected_pins)
        elif track_id == "T09":
            _validate_t09(rec, expected_head, expected_pins)
    return rec


def validate_cross_track_consistency(tracks: dict) -> dict:
    t01 = _req_dict(tracks, "T01", "xtrack")
    t06 = _req_dict(tracks, "T06", "xtrack")
    t09 = _req_dict(tracks, "T09", "xtrack")
    if t01["public_ge100_total"] != t06["ge100_census"]["rows_verified"]:
        raise GateValidationError("xtrack:ge100_total_mismatch_t01_t06")
    if t01["w84_batch10_summary"]["cumulative_public_ge100_excluded"] != t09["ge100_cumulative_excluded"]:
        raise GateValidationError("xtrack:ge100_excluded_mismatch_t01_t09")
    if t01["w84_batch10_summary"]["remaining_open_public_ge100"] != t09["ge100_remaining_open"]:
        raise GateValidationError("xtrack:ge100_open_mismatch_t01_t09")
    return {
        "ge100_total_reconciled": 557,
        "ge100_excluded_reconciled": 23,
        "ge100_open_reconciled": 534,
    }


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
    derrs = _req_list(dispatch_obj, "errors", "outer")
    if len(derrs) != 0:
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
    if ug.get("executed_tracks") != list(EXPECTED_TRACKS):
        raise GateValidationError(f"outer_ug_executed_tracks_mismatch:{ug.get('executed_tracks')!r}")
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
    validate_cross_track_consistency(ug_tracks)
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
