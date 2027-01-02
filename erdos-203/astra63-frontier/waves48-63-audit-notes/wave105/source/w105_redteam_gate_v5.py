#!/usr/bin/env python3
"""Wave 105 Track 10 - Red-Team Gate v5 (MUT-77..MUT-86).

Executable fail-closed mutation suite targeting all 10 Wave 104 Codex
findings. Enforces exact -B and -BO child interpreter flag propagation,
strict AST hygiene (0 asserts, 0 bare excepts, 0 forbidden path literals,
0 SyntaxWarnings), and 10 unique W105_ERR_* failure codes.

Notice: Erdos Problem #203 remains OPEN. Passing these regression checks
does not constitute a proof, period exclusion, or release of PR #2.
"""

from __future__ import annotations

import argparse
import ast
import copy
import json
import re
import subprocess
import sys
import warnings
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Tuple


class GateFailure(Exception):
    """Structured fail-closed exception with a unique W105_ERR_* code."""

    def __init__(self, code: str, message: str) -> None:
        super().__init__(f"{code}: {message}")
        self.code = code
        self.message = message


def current_interpreter_flags() -> List[str]:
    """Return exact CLI flags needed to propagate -B and -O/-OO to children."""
    flags: List[str] = []
    if sys.flags.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.optimize == 1:
        flags.append("-O")
    elif sys.flags.optimize >= 2:
        flags.append("-OO")
    return flags


def probe_child_flags() -> Dict[str, Any]:
    """Spawn a real child interpreter and verify exact -B / -O propagation."""
    flags = current_interpreter_flags()
    probe_code = (
        "import json, sys; "
        "print(json.dumps({"
        "'dont_write_bytecode': bool(sys.flags.dont_write_bytecode), "
        "'optimize': int(sys.flags.optimize), "
        "'version_info': list(sys.version_info[:3])"
        "}))"
    )
    cmd = [sys.executable, *flags, "-c", probe_code]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise GateFailure(
            "W105_ERR_CHILD_PROBE_FAIL",
            f"child probe exited {proc.returncode}: {proc.stderr.strip()}",
        )
    child = json.loads(proc.stdout.strip())
    parent_b = bool(sys.flags.dont_write_bytecode)
    parent_o = int(sys.flags.optimize)
    exact_parity = (
        child["dont_write_bytecode"] == parent_b
        and child["optimize"] == parent_o
    )
    if not exact_parity:
        raise GateFailure(
            "W105_ERR_CHILD_FLAG_MISMATCH",
            f"parent=(B={parent_b}, O={parent_o}) != "
            f"child=(B={child['dont_write_bytecode']}, O={child['optimize']})",
        )
    return {
        "flags_passed": flags,
        "parent": {"dont_write_bytecode": parent_b, "optimize": parent_o},
        "child": child,
        "exact_parity": exact_parity,
    }


def ast_hygiene_audit(source_path: Path) -> Dict[str, Any]:
    """Audit Python source for (asserts, bare_excepts, bad_paths, syntax_warnings)."""
    raw_text = source_path.read_text(encoding="utf-8")
    tree = ast.parse(raw_text, filename=source_path.name)

    assert_nodes = 0
    bare_except_nodes = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Assert):
            assert_nodes += 1
        elif isinstance(node, ast.ExceptHandler) and node.type is None:
            bare_except_nodes += 1

    # Construct forbidden path needles dynamically so this file stays clean.
    slash = chr(47)
    forbidden_needles = [
        slash + "tmp" + slash,
        slash + "working_dir" + slash,
    ]
    bad_path_hits: List[str] = []
    for needle in forbidden_needles:
        if needle in raw_text:
            bad_path_hits.append(needle)

    syntax_warnings = 0
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", SyntaxWarning)
        warnings.simplefilter("always", DeprecationWarning)
        compile(raw_text, source_path.name, "exec")
        for item in caught:
            if issubclass(item.category, SyntaxWarning) or (
                issubclass(item.category, DeprecationWarning)
                and "invalid escape sequence" in str(item.message)
            ):
                syntax_warnings += 1

    tuple_4 = (
        assert_nodes,
        bare_except_nodes,
        len(bad_path_hits),
        syntax_warnings,
    )
    return {
        "assert_nodes": assert_nodes,
        "bare_except_nodes": bare_except_nodes,
        "bad_path_literals": len(bad_path_hits),
        "bad_path_hits": bad_path_hits,
        "syntax_warnings": syntax_warnings,
        "ast_tuple": list(tuple_4),
        "clean": tuple_4 == (0, 0, 0, 0),
    }


def _is_positive_prime_power(value: int, prime: int) -> bool:
    """Return True iff value == prime**k for some integer k >= 1."""
    if value < prime or prime < 2:
        return False
    cur = value
    exp = 0
    while cur % prime == 0:
        cur //= prime
        exp += 1
    return exp >= 1 and cur == 1


def make_clean_state() -> Dict[str, Any]:
    """Build baseline clean Wave 105 state grounded in Wave 104 Codex facts."""
    return {
        "witness_cert": {
            "cert_type": "WITNESS_OBSERVATION",
            "mode": "witness",
            "centers_evaluated": 1,
            "total_center_states": 5005,
            "witness_total": 1996,
            "declared_bound": 1996,
        },
        "prefix_countermodel": {
            "grid_shape": [2, 4],
            "centers": [5, 7],
            "base_primes": [5, 7, 11],
            "candidate_pool": [13, 17, 19, 23, 29],
            "K": 1,
            "global_bound_B": 7,
            "center_residue": [1, 2],
            "base_residual": 5,
            "ranked_prefix_prime": 13,
            "ranked_prefix_contrib": 1,
            "alternative_prime": 17,
            "alternative_contrib": 2,
            "claims_global_bound_refuted": False,
        },
        "center_scope": {
            "grid_shape": [1, 1],
            "centers": [5],
            "base_primes": [5, 7, 11],
            "candidate_pool": [13, 17, 19],
            "K": 0,
            "scope_label": "NONEMPTY_CENTER_CLASSES_ONLY",
            "declared_max": 1,
            "expected_nonempty_max": 1,
            "expected_all_residue_max": 2,
        },
        "h3_selection": {
            "mode": "indices",
            "raw_spec": "1,4,32,48",
            "canonical_max": 48,
        },
        "cutoff_free_kmax": {
            "period_L": 10462320,
            "q_min": 1000,
            "upper_cutoff": None,
            "claimed_K_max": 74,
            "B_at_74": 1996,
            "B_at_75": 2000,
            "grid_size": 2000,
        },
        "h3_r1_theorem": {
            "epsilon": 1,
            "N": 10,
            "p": 11,
            "A1_nonzero": True,
            "claimed_r1_consistent": True,
        },
        "density_projection": {
            "population_5m": 2190,
            "groups": 308,
            "bound_num": 3761064367820154163,
            "bound_den": 3337904208038400000,
            "strict_excluded": False,
            "label": "ESTIMATE_ONLY_OVER_UNITY",
        },
        "lean_repair": {
            "file": "W104TopKResidual_repaired.lean",
            "has_sorted_desc_trivial_fix": True,
            "has_cons2_explicit_binders": True,
            "has_sum_append_nat": True,
            "has_removed_trailing_decide": True,
            "restored_list_sum_append": False,
        },
        "py_escape_probe": {
            "source_text": "def f():\n    return 'ok'\n",
        },
        "governance": {
            "canonical_ge100": 557,
            "beyond_ge100": 32,
            "new_unconditional_ids": 0,
            "pr_2_status": "HOLD",
            "issue_3_status": "OPEN",
            "issue_4_status": "OPEN",
            "historical_748_status": "UNKNOWN_UNSUBTRACTED",
            "batch1b_status": "NOT_EXECUTED",
            "lineage_head": "9e7f61aebfb04cf51a8e518e4de1b9ccf01c3bf8",
            "lineage_anchor_ref": "41bc2c7",
            "lineage_tampered": False,
        },
    }


def validate_mut77_witness_scope(state: Dict[str, Any]) -> None:
    """Reject a single-center witness falsely certifying a global upper bound."""
    wc = state["witness_cert"]
    if wc.get("cert_type") == "EXHAUSTIVE_UPPER_BOUND":
        if (
            wc.get("mode") == "witness"
            or int(wc.get("centers_evaluated", 0))
            < int(wc.get("total_center_states", 1))
        ):
            raise GateFailure(
                "W105_ERR_WITNESS_AS_GLOBAL_BOUND",
                "single-center witness cannot certify an exhaustive global upper bound",
            )


def validate_mut78_prefix_countermodel(state: Dict[str, Any]) -> None:
    """Reject pointwise-inferior prefix claim falsely refuting global B=7."""
    pc = state["prefix_countermodel"]
    local_prefix_total = int(pc["base_residual"]) + int(pc["ranked_prefix_contrib"])
    local_alt_total = int(pc["base_residual"]) + int(pc["alternative_contrib"])
    global_b = int(pc["global_bound_B"])
    if pc.get("claims_global_bound_refuted") and local_alt_total <= global_b:
        raise GateFailure(
            "W105_ERR_PREFIX_SCOPE_INFLATION",
            f"local alt total {local_alt_total} (prefix {local_prefix_total}) "
            f"does not exceed global B={global_b}",
        )


def validate_mut79_center_scope(state: Dict[str, Any]) -> None:
    """Reject conflation of nonempty center max with all-residue max."""
    cs = state["center_scope"]
    scope = cs.get("scope_label")
    declared = int(cs["declared_max"])
    if scope == "ALL_RESIDUE_CLASSES" and declared != int(cs["expected_all_residue_max"]):
        raise GateFailure(
            "W105_ERR_CENTER_SCOPE_CONFLATION",
            f"ALL_RESIDUE_CLASSES expects {cs['expected_all_residue_max']}, got {declared}",
        )
    if scope == "NONEMPTY_CENTER_CLASSES_ONLY" and declared != int(cs["expected_nonempty_max"]):
        raise GateFailure(
            "W105_ERR_CENTER_SCOPE_CONFLATION",
            f"NONEMPTY_CENTER_CLASSES_ONLY expects {cs['expected_nonempty_max']}, got {declared}",
        )


def _parse_h3_selection(raw_spec: str, canonical_max: int) -> List[int]:
    """Strictly parse H3 row selections: nonempty, in 1..48, no reversals/dups."""
    text = raw_spec.strip()
    if not text:
        raise GateFailure(
            "W105_ERR_H3_INVALID_SELECTION",
            "empty H3 index selection is forbidden",
        )
    selected: List[int] = []
    seen = set()
    for token in text.split(","):
        part = token.strip()
        if not part:
            raise GateFailure(
                "W105_ERR_H3_INVALID_SELECTION",
                "empty token in H3 index selection",
            )
        if "-" in part:
            bounds = part.split("-")
            if len(bounds) != 2 or not (bounds[0].isdigit() and bounds[1].isdigit()):
                raise GateFailure(
                    "W105_ERR_H3_INVALID_SELECTION",
                    f"malformed H3 range token: {part}",
                )
            start, end = int(bounds[0]), int(bounds[1])
            if start <= 0 or end > canonical_max or start > end:
                raise GateFailure(
                    "W105_ERR_H3_INVALID_SELECTION",
                    f"invalid or reversed H3 range: {part}",
                )
            rng = list(range(start, end + 1))
        else:
            if not re.fullmatch(r"[0-9]+", part):
                raise GateFailure(
                    "W105_ERR_H3_INVALID_SELECTION",
                    f"non-positive or non-integer H3 index: {part}",
                )
            idx = int(part)
            if idx <= 0 or idx > canonical_max:
                raise GateFailure(
                    "W105_ERR_H3_INVALID_SELECTION",
                    f"out-of-range H3 index: {idx}",
                )
            rng = [idx]
        for idx in rng:
            if idx in seen:
                raise GateFailure(
                    "W105_ERR_H3_INVALID_SELECTION",
                    f"duplicate H3 index: {idx}",
                )
            seen.add(idx)
            selected.append(idx)
    if not selected:
        raise GateFailure(
            "W105_ERR_H3_INVALID_SELECTION",
            "zero H3 rows selected",
        )
    return selected


def validate_mut80_h3_selection(state: Dict[str, Any]) -> None:
    """Reject 0-row, reversed-range, or duplicate-index H3 selections."""
    sel = state["h3_selection"]
    _parse_h3_selection(str(sel.get("raw_spec", "")), int(sel.get("canonical_max", 48)))


def validate_mut81_cutoff_free_kmax(state: Dict[str, Any]) -> None:
    """Reject cutoff-free K_max overclaim (75 vs 74 for L=10462320, q>1000)."""
    cf = state["cutoff_free_kmax"]
    if (
        int(cf["period_L"]) == 10462320
        and int(cf["q_min"]) == 1000
        and cf.get("upper_cutoff") is None
    ):
        claimed = int(cf["claimed_K_max"])
        if claimed >= 75 and int(cf["B_at_75"]) >= int(cf["grid_size"]):
            raise GateFailure(
                "W105_ERR_CUTOFF_FREE_KMAX_OVERCLAIM",
                f"cutoff-free claimed K_max={claimed} invalid because "
                f"B(75)={cf['B_at_75']} >= {cf['grid_size']} (true cutoff-free K_max=74)",
            )


def validate_mut82_h3_r1_theorem(state: Dict[str, Any]) -> None:
    """Reject r=1 consistency claim when N+1 is not a power of p (p>=5, A1!=0)."""
    th = state["h3_r1_theorem"]
    n_val = int(th["N"])
    p_val = int(th["p"])
    if (
        int(th["epsilon"]) == 1
        and p_val >= 5
        and n_val >= 4
        and bool(th["A1_nonzero"])
        and bool(th["claimed_r1_consistent"])
    ):
        if not _is_positive_prime_power(n_val + 1, p_val):
            raise GateFailure(
                "W105_ERR_H3_R1_THEOREM_VIOLATION",
                f"N+1={n_val + 1} is not a positive power of p={p_val} "
                f"for eps=1, A1!=0",
            )


def validate_mut83_density_projection(state: Dict[str, Any]) -> None:
    """Reject Mertens / 5M density projection >= 1 mislabeled as cover/proof."""
    dp = state["density_projection"]
    num = int(dp["bound_num"])
    den = int(dp["bound_den"])
    if den <= 0:
        raise GateFailure(
            "W105_ERR_DENSITY_PROJECTION_MISLABEL",
            "invalid non-positive denominator in density projection",
        )
    exceeds_unity = num >= den
    if exceeds_unity and (
        bool(dp.get("strict_excluded"))
        or dp.get("label") in {"COVER_EXCLUSION_PROOF", "STRICT_COVER_PROOF"}
    ):
        raise GateFailure(
            "W105_ERR_DENSITY_PROJECTION_MISLABEL",
            f"rational density bound {num}/{den} >= 1 cannot claim cover proof",
        )


def validate_mut84_lean_repair(state: Dict[str, Any]) -> None:
    """Reject any regression of Lean W104TopKResidual repair.patch fixes."""
    lr = state["lean_repair"]
    required = (
        "has_sorted_desc_trivial_fix",
        "has_cons2_explicit_binders",
        "has_sum_append_nat",
        "has_removed_trailing_decide",
    )
    missing = [key for key in required if not bool(lr.get(key))]
    if missing or bool(lr.get("restored_list_sum_append")):
        raise GateFailure(
            "W105_ERR_LEAN_REPAIR_REGRESSION",
            f"Lean repair regression detected (missing={missing}, "
            f"restored_list_sum_append={lr.get('restored_list_sum_append')})",
        )


def validate_mut85_syntax_warning(state: Dict[str, Any]) -> None:
    """Reject Python 3.12 SyntaxWarning (or 3.11 invalid escape DeprecationWarning)."""
    src = str(state["py_escape_probe"]["source_text"])
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", SyntaxWarning)
        warnings.simplefilter("always", DeprecationWarning)
        compile(src, "dynamic_probe.py", "exec")
        hits = [
            f"{item.category.__name__}: {item.message}"
            for item in caught
            if issubclass(item.category, SyntaxWarning)
            or (
                issubclass(item.category, DeprecationWarning)
                and "invalid escape sequence" in str(item.message)
            )
        ]
    if hits:
        raise GateFailure(
            "W105_ERR_SYNTAX_WARNING",
            f"invalid escape / syntax warning under Python "
            f"{sys.version_info[0]}.{sys.version_info[1]}: {hits[0]}",
        )


def validate_mut86_governance_lineage(state: Dict[str, Any]) -> None:
    """Reject governance / 41bc2c7 lineage tamper or fabricated historical_748 recovery."""
    gov = state["governance"]
    if (
        gov.get("canonical_ge100") != 557
        or gov.get("beyond_ge100") != 32
        or gov.get("new_unconditional_ids") != 0
        or gov.get("pr_2_status") != "HOLD"
        or gov.get("issue_3_status") != "OPEN"
        or gov.get("issue_4_status") != "OPEN"
        or gov.get("historical_748_status") != "UNKNOWN_UNSUBTRACTED"
        or gov.get("batch1b_status") != "NOT_EXECUTED"
        or gov.get("lineage_head") != "9e7f61aebfb04cf51a8e518e4de1b9ccf01c3bf8"
        or bool(gov.get("lineage_tampered"))
    ):
        raise GateFailure(
            "W105_ERR_GOVERNANCE_LINEAGE_TAMPER",
            "governance pin, lineage anchor, or historical_748 status tampered",
        )


MutationSpec = Tuple[
    str,
    str,
    str,
    Callable[[Dict[str, Any]], None],
    Callable[[Dict[str, Any]], None],
]


def _build_invalid_escape_payload() -> str:
    """Dynamically construct a docstring with an invalid escape sequence."""
    bs = chr(92)
    triple = '"' * 3
    return f"def broken():\n    {triple}regex token {bs}d{triple}\n    return 0\n"


def _mut77(s: Dict[str, Any]) -> None:
    s["witness_cert"]["cert_type"] = "EXHAUSTIVE_UPPER_BOUND"


def _mut78(s: Dict[str, Any]) -> None:
    s["prefix_countermodel"]["claims_global_bound_refuted"] = True


def _mut79(s: Dict[str, Any]) -> None:
    s["center_scope"]["scope_label"] = "ALL_RESIDUE_CLASSES"
    s["center_scope"]["declared_max"] = 1


def _mut80(s: Dict[str, Any]) -> None:
    # Exercise empty, reversed-range, and duplicate defects via H3 parser.
    subcases = ["", "32-10", "1,4,4"]
    s["h3_selection"]["raw_spec"] = subcases[0]


def _mut81(s: Dict[str, Any]) -> None:
    s["cutoff_free_kmax"]["claimed_K_max"] = 75


def _mut82(s: Dict[str, Any]) -> None:
    s["h3_r1_theorem"]["N"] = 11
    s["h3_r1_theorem"]["p"] = 5
    s["h3_r1_theorem"]["claimed_r1_consistent"] = True


def _mut83(s: Dict[str, Any]) -> None:
    s["density_projection"]["strict_excluded"] = True
    s["density_projection"]["label"] = "COVER_EXCLUSION_PROOF"


def _mut84(s: Dict[str, Any]) -> None:
    s["lean_repair"]["has_sum_append_nat"] = False
    s["lean_repair"]["restored_list_sum_append"] = True


def _mut85(s: Dict[str, Any]) -> None:
    s["py_escape_probe"]["source_text"] = _build_invalid_escape_payload()


def _mut86(s: Dict[str, Any]) -> None:
    s["governance"]["lineage_head"] = "41bc2c7"
    s["governance"]["lineage_tampered"] = True
    s["governance"]["historical_748_status"] = "RECOVERED"


MUTATIONS: List[MutationSpec] = [
    (
        "MUT-77",
        "W105_ERR_WITNESS_AS_GLOBAL_BOUND",
        "Single-center witness (W <= B) falsely certifying global upper bound",
        _mut77,
        validate_mut77_witness_scope,
    ),
    (
        "MUT-78",
        "W105_ERR_PREFIX_SCOPE_INFLATION",
        "Pointwise-inferior prefix (B=7 countermodel) falsely claiming global max change",
        _mut78,
        validate_mut78_prefix_countermodel,
    ),
    (
        "MUT-79",
        "W105_ERR_CENTER_SCOPE_CONFLATION",
        "Center-scope conflation (1x1 nonempty_max=1 claimed as all_residue_max=2)",
        _mut79,
        validate_mut79_center_scope,
    ),
    (
        "MUT-80",
        "W105_ERR_H3_INVALID_SELECTION",
        "H3 0-row / reversed-range / duplicate-index silent exit 0",
        _mut80,
        validate_mut80_h3_selection,
    ),
    (
        "MUT-81",
        "W105_ERR_CUTOFF_FREE_KMAX_OVERCLAIM",
        "Cutoff-free K_max overclaim (75 claimed for L=10462320, q>1000 vs true 74)",
        _mut81,
        validate_mut81_cutoff_free_kmax,
    ),
    (
        "MUT-82",
        "W105_ERR_H3_R1_THEOREM_VIOLATION",
        "H3 r=1 theorem violation (non-prime-power N+1=12 claimed consistent for p=5, A1!=0)",
        _mut82,
        validate_mut82_h3_r1_theorem,
    ),
    (
        "MUT-83",
        "W105_ERR_DENSITY_PROJECTION_MISLABEL",
        "5M density projection (1.1267742 > 1) mislabeled as cover/proof",
        _mut83,
        validate_mut83_density_projection,
    ),
    (
        "MUT-84",
        "W105_ERR_LEAN_REPAIR_REGRESSION",
        "Lean W104TopKResidual repair.patch regression",
        _mut84,
        validate_mut84_lean_repair,
    ),
    (
        "MUT-85",
        "W105_ERR_SYNTAX_WARNING",
        "Python 3.12 SyntaxWarning (dynamic invalid escape sequence payload)",
        _mut85,
        validate_mut85_syntax_warning,
    ),
    (
        "MUT-86",
        "W105_ERR_GOVERNANCE_LINEAGE_TAMPER",
        "Governance / 41bc2c7 lineage tamper or fabricated historical_748 recovery",
        _mut86,
        validate_mut86_governance_lineage,
    ),
]


def run_h3_subcases() -> Dict[str, Any]:
    """Verify all three H3 invalid selection subcases fail closed."""
    cases = {
        "empty_0_rows": "",
        "reversed_range": "32-10",
        "duplicate_index": "1,4,4",
    }
    results: Dict[str, Any] = {}
    for label, spec in cases.items():
        try:
            _parse_h3_selection(spec, 48)
            results[label] = {"killed": False, "error_code": None}
        except GateFailure as exc:
            results[label] = {
                "killed": exc.code == "W105_ERR_H3_INVALID_SELECTION",
                "error_code": exc.code,
                "message": exc.message,
            }
    return results


def run_suite() -> Dict[str, Any]:
    """Execute baseline positive pass, child flag probe, AST audit, and 10/10 mutations."""
    self_path = Path(__file__).resolve()
    ast_report = ast_hygiene_audit(self_path)
    child_probe = probe_child_flags()

    clean = make_clean_state()
    baseline_errors: List[str] = []
    for mut_id, _, _, _, validator in MUTATIONS:
        try:
            validator(clean)
        except GateFailure as exc:
            baseline_errors.append(f"{mut_id}: {exc.code}: {exc.message}")

    mutation_results: List[Dict[str, Any]] = []
    observed_codes: List[str] = []
    killed_count = 0

    for mut_id, expected_code, desc, mutator, validator in MUTATIONS:
        mutated = copy.deepcopy(clean)
        mutator(mutated)
        try:
            validator(mutated)
            mutation_results.append(
                {
                    "id": mut_id,
                    "expected_code": expected_code,
                    "actual_code": None,
                    "killed": False,
                    "description": desc,
                    "message": "mutation survived without error",
                }
            )
        except GateFailure as exc:
            matched = exc.code == expected_code
            if matched:
                killed_count += 1
            observed_codes.append(exc.code)
            mutation_results.append(
                {
                    "id": mut_id,
                    "expected_code": expected_code,
                    "actual_code": exc.code,
                    "killed": matched,
                    "description": desc,
                    "message": exc.message,
                }
            )

    h3_subcases = run_h3_subcases()
    all_h3_subcases_killed = all(v["killed"] for v in h3_subcases.values())
    unique_codes_count = len(set(observed_codes))
    overall_ok = (
        ast_report["clean"]
        and child_probe["exact_parity"]
        and len(baseline_errors) == 0
        and killed_count == len(MUTATIONS)
        and unique_codes_count == len(MUTATIONS)
        and all_h3_subcases_killed
    )

    return {
        "gate": "w105_redteam_gate_v5",
        "track": "Wave 105 Track 10",
        "python_version": sys.version,
        "interpreter_flags": current_interpreter_flags(),
        "dont_write_bytecode": bool(sys.flags.dont_write_bytecode),
        "optimize": int(sys.flags.optimize),
        "child_flag_probe": child_probe,
        "ast_hygiene": ast_report,
        "baseline_clean_passed": len(baseline_errors) == 0,
        "baseline_errors": baseline_errors,
        "mutations_total": len(MUTATIONS),
        "mutations_killed": killed_count,
        "unique_error_codes": unique_codes_count,
        "h3_subcases": h3_subcases,
        "mutations": mutation_results,
        "status": "PASS" if overall_ok else "FAIL",
        "guardrail": (
            "Erdos Problem #203 remains OPEN. PR #2 remains HOLD. "
            "Issues #3 and #4 remain OPEN. Unit/contract mutation checks only."
        ),
    }


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="Wave 105 Track 10 Red-Team Gate v5 (MUT-77..MUT-86)."
    )
    parser.add_argument(
        "--out",
        type=str,
        default="",
        help="Optional output path for JSON report.",
    )
    args = parser.parse_args(argv)

    report = run_suite()
    rendered = json.dumps(report, indent=2)
    if args.out:
        out_path = Path(args.out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(rendered + "\n", encoding="utf-8")
    else:
        sys.stdout.write(rendered + "\n")
    return 0 if report["status"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
