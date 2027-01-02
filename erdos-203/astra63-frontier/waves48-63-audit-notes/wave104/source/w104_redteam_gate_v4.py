#!/usr/bin/env python3
"""Wave 104 Track 10: Red-Team Gate v4 (10 Live Mutations MUT-67..MUT-76).

- 0 `assert` statements, 0 bare `except:` clauses, 0 `SyntaxWarning`s.
- 0 hardcoded temp or working-dir path literals in AST.
- Exact `-B` / `-BO` child-flag propagation: `["-BO"] if not __debug__ else ["-B"]`
  passed to every spawned child Python subprocess and verified live.
- 10 unique, non-shadowed `W104_ERR_*` codes targeting every Wave 103 Codex
  audit finding (MUT-67..MUT-76).
"""

from __future__ import annotations

import argparse
import ast
import copy
import hashlib
import json
import math
import re
import subprocess
import sys
import warnings
from pathlib import Path
from typing import Any, Callable


EXPECTED_ERROR_CODES: dict[str, str] = {
    "MUT-67": "W104_ERR_RANKED_PREFIX_MISLABELED_UNIVERSAL",
    "MUT-68": "W104_ERR_POOL_CUTOFF_CONFLATION",
    "MUT-69": "W104_ERR_H3_SILENT_EXIT_UNFACTORED",
    "MUT-70": "W104_ERR_H3_PINNED_SUPPORT_FORGERY",
    "MUT-71": "W104_ERR_H3_SLOPE_SINGULAR_OVERCLAIM",
    "MUT-72": "W104_ERR_H3_LOCAL_EXCLUSION_INFLATION",
    "MUT-73": "W104_ERR_PER_CENTER_TOPK_UNDERESTIMATE",
    "MUT-74": "W104_ERR_LEAN_PATCH_REGRESSION",
    "MUT-75": "W104_ERR_UNBOUNDED_K_EXTRAPOLATION",
    "MUT-76": "W104_ERR_GOVERNANCE_LINEAGE_TAMPER",
}

# Authoritative Wave 103 pool cutoff facts (w103_VERDICT.md).
AUTHORITATIVE_POOL_CUTOFFS: dict[int, dict[str, int]] = {
    1_000_000: {"B": 3963, "singleton_only": 1124},
    5_000_000: {"B": 4731, "singleton_only": 1888},
}

# Authoritative Row-32 exact cofactor product (H3_AUDIT.md).
ROW32_COFACTOR: int = 316381867157812957904202121124682158428066468633
ROW32_FACTORS: tuple[int, int] = (
    179675444598409,
    1760852006599762566813775639147537,
)

# Codex 50-prime non-uniformity witness (prefix_scope.json).
CODEX_ALT_Q_50: list[int] = [
    6553, 1489, 2179, 3499, 4373, 1021, 1093, 1129, 2591, 2971,
    3181, 4513, 6529, 6563, 8747, 13121, 15551, 23327, 55987, 139967,
    1031, 1151, 1223, 1297, 1399, 1459, 1481, 1597, 1609, 1637,
    1789, 1913, 2141, 2333, 2467, 2473, 2917, 3221, 3889, 3911,
    4057, 4297, 5113, 5477, 7873, 14957, 19681, 34511, 35327, 35423,
]


class GateV4Error(Exception):
    def __init__(self, code: str, detail: str) -> None:
        super().__init__(f"{code}: {detail}")
        self.code = code
        self.detail = detail


def _is_strict_int(value: Any) -> bool:
    return type(value) is int


def python_child_flags() -> list[str]:
    """Propagate optimization flag to every child Python subprocess."""
    return ["-BO"] if not __debug__ else ["-B"]


def run_python_child(
    code: str,
    *,
    flags: list[str] | None = None,
    timeout: float = 15.0,
) -> subprocess.CompletedProcess[str]:
    """Spawn a child Python process using explicit optimization flags."""
    use_flags = python_child_flags() if flags is None else list(flags)
    cmd = [sys.executable, *use_flags, "-c", code]
    return subprocess.run(
        cmd,
        capture_output=True,
        text=True,
        timeout=timeout,
        check=False,
    )


def verify_live_child_flag_propagation() -> dict[str, Any]:
    """Verify exact -B/-BO propagation to child Python subprocesses."""
    expected_opt = sys.flags.optimize
    expected_debug = __debug__
    expected_flags = python_child_flags()
    child_code = (
        "import json, sys; "
        "print(json.dumps({'debug': __debug__, 'optimize': sys.flags.optimize, "
        "'dont_write_bytecode': sys.flags.dont_write_bytecode}))"
    )
    proc = run_python_child(child_code, flags=expected_flags)
    if proc.returncode != 0:
        raise GateV4Error(
            "W104_ERR_GOVERNANCE_LINEAGE_TAMPER",
            f"child flag probe failed rc={proc.returncode}: {proc.stderr.strip()}",
        )
    child_info = json.loads(proc.stdout.strip())
    exact_match = (
        child_info.get("debug") is expected_debug
        and child_info.get("optimize") == expected_opt
        and child_info.get("dont_write_bytecode") == 1
    )
    return {
        "parent_mode": "-BO" if not expected_debug else "-B",
        "parent_optimize": expected_opt,
        "child_flags": expected_flags,
        "child_info": child_info,
        "exact_match": exact_match,
    }


def _is_probable_prime_det(n: int) -> bool:
    """Deterministic Miller-Rabin for 64-bit integers and strong check above 2^64."""
    if not _is_strict_int(n) or n < 2:
        return False
    small_primes = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for p in small_primes:
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    bases = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for a in bases:
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        composite = True
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                composite = False
                break
        if composite:
            return False
    return True


def _strip_lean_comments(src: str) -> str:
    no_block = re.sub(r"/-.*?-/", " ", src, flags=re.DOTALL)
    return re.sub(r"--[^\n]*", " ", no_block)


_FORBIDDEN_PATH_PREFIXES: tuple[str, ...] = (
    "/" + "tmp/",
    "/" + "working_dir/",
)

_LEAN_FORBIDDEN_PATTERNS: tuple[tuple[str, re.Pattern[str]], ...] = (
    ("sorry", re.compile(r"\bsorry\b")),
    ("axiom", re.compile(r"\baxiom\b")),
    ("admit", re.compile(r"\badmit\b")),
    ("native_decide", re.compile(r"\bnative_decide\b")),
    ("import Mathlib", re.compile(r"\bimport\s+Mathlib\b")),
)


def count_hardcoded_path_literals(py_source: str, label: str = "<source>") -> list[tuple[int, str]]:
    """Scan all AST string constants for forbidden absolute temp/working-dir prefixes."""
    tree = ast.parse(py_source, filename=label)
    hits: list[tuple[int, str]] = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, str):
            val = node.value
            for prefix in _FORBIDDEN_PATH_PREFIXES:
                if prefix in val:
                    hits.append((getattr(node, "lineno", 0), val))
                    break
    return hits


# ---------------------------------------------------------------------------
# MUT-67: Ranked-prefix K_max mislabeled as universal K_max
# ---------------------------------------------------------------------------

def validate_ranked_prefix_scope(data: dict[str, Any]) -> None:
    """Reject labeling a ranked-prefix K_max as universal when an alternate K-subset beats it."""
    k_val = data.get("K")
    q_min = data.get("q_min")
    prefix_b = data.get("prefix_B")
    prefix_res = data.get("prefix_residual_sum")
    alt_res = data.get("alternative_residual_sum")
    alt_b_lb = data.get("alternative_B_lower_bound")
    alt_q = data.get("alternative_Q")
    scope_label = data.get("scope_label")
    universal_claimed = data.get("universal_kmax_claimed")

    if (
        not _is_strict_int(k_val)
        or not _is_strict_int(q_min)
        or not _is_strict_int(prefix_b)
        or not _is_strict_int(prefix_res)
        or not _is_strict_int(alt_res)
        or not _is_strict_int(alt_b_lb)
        or not isinstance(alt_q, list)
    ):
        raise GateV4Error(
            "W104_ERR_RANKED_PREFIX_MISLABELED_UNIVERSAL",
            "malformed ranked-prefix scope fields",
        )

    if len(set(alt_q)) != k_val or any((not _is_strict_int(q) or q <= q_min) for q in alt_q):
        raise GateV4Error(
            "W104_ERR_RANKED_PREFIX_MISLABELED_UNIVERSAL",
            f"invalid alternative_Q set for K={k_val}, q_min={q_min}",
        )

    base_at_center = prefix_b - prefix_res
    if base_at_center + alt_res != alt_b_lb:
        raise GateV4Error(
            "W104_ERR_RANKED_PREFIX_MISLABELED_UNIVERSAL",
            f"inconsistent alternative_B_lower_bound={alt_b_lb} vs {base_at_center}+{alt_res}",
        )

    has_counterexample = alt_b_lb > prefix_b or alt_res > prefix_res
    if has_counterexample and (universal_claimed is True or scope_label != "RANKED_PREFIX_ONLY"):
        raise GateV4Error(
            "W104_ERR_RANKED_PREFIX_MISLABELED_UNIVERSAL",
            (
                f"50-prime counterexample gives B>={alt_b_lb} (residual {alt_res}) "
                f"exceeding prefix B={prefix_b} (residual {prefix_res}); "
                f"cannot claim scope_label={scope_label!r}, universal={universal_claimed!r}"
            ),
        )


# ---------------------------------------------------------------------------
# MUT-68: Pool cutoff conflation (1M vs 5M)
# ---------------------------------------------------------------------------

def validate_pool_cutoff_claim(claim: dict[str, Any]) -> None:
    """Bind reported fan bound and singleton-only count to exact pool cutoff."""
    cutoff = claim.get("pool_cutoff")
    claimed_b = claim.get("claimed_B")
    claimed_singleton = claim.get("claimed_singleton_only")
    if (
        not _is_strict_int(cutoff)
        or not _is_strict_int(claimed_b)
        or not _is_strict_int(claimed_singleton)
    ):
        raise GateV4Error(
            "W104_ERR_POOL_CUTOFF_CONFLATION",
            "malformed pool cutoff claim fields",
        )
    truth = AUTHORITATIVE_POOL_CUTOFFS.get(cutoff)
    if truth is None:
        raise GateV4Error(
            "W104_ERR_POOL_CUTOFF_CONFLATION",
            f"unknown pool cutoff={cutoff}",
        )
    if claimed_b != truth["B"] or claimed_singleton != truth["singleton_only"]:
        raise GateV4Error(
            "W104_ERR_POOL_CUTOFF_CONFLATION",
            (
                f"cutoff={cutoff}: claimed B={claimed_b}, singleton={claimed_singleton} "
                f"vs true B={truth['B']}, singleton={truth['singleton_only']}"
            ),
        )


# ---------------------------------------------------------------------------
# MUT-69: H3 Row-32 silent exit 0 on unfactored cofactor
# ---------------------------------------------------------------------------

def validate_h3_replay_fail_closed(replay: dict[str, Any]) -> None:
    """Fail closed if any H3 row/cofactor is unfactored or mismatched yet exit_code == 0."""
    total_rows = replay.get("total_rows")
    rows_matched = replay.get("rows_exact_matched")
    unfactored = replay.get("unfactored_count")
    exit_code = replay.get("exit_code")
    complete_status = replay.get("complete_status")

    if (
        not _is_strict_int(total_rows)
        or not _is_strict_int(rows_matched)
        or not _is_strict_int(unfactored)
        or not _is_strict_int(exit_code)
    ):
        raise GateV4Error(
            "W104_ERR_H3_SILENT_EXIT_UNFACTORED",
            "malformed H3 replay status fields",
        )

    incomplete = (unfactored > 0) or (rows_matched < total_rows) or (complete_status != "COMPLETE")
    if incomplete and exit_code == 0:
        raise GateV4Error(
            "W104_ERR_H3_SILENT_EXIT_UNFACTORED",
            (
                f"silent exit 0 with unfactored={unfactored}, "
                f"rows_exact_matched={rows_matched}/{total_rows}, status={complete_status!r}"
            ),
        )


# ---------------------------------------------------------------------------
# MUT-70: H3 pinned-support forgery (composite integer or wrong product)
# ---------------------------------------------------------------------------

def validate_h3_pinned_support(support: dict[str, Any]) -> None:
    """Verify exact cofactor product and primality of all pinned support factors."""
    target = support.get("cofactor")
    factors = support.get("factors")
    if not _is_strict_int(target) or target < 2 or not isinstance(factors, list) or not factors:
        raise GateV4Error(
            "W104_ERR_H3_PINNED_SUPPORT_FORGERY",
            "malformed pinned support record",
        )

    product = 1
    for entry in factors:
        if not isinstance(entry, dict):
            raise GateV4Error(
                "W104_ERR_H3_PINNED_SUPPORT_FORGERY",
                f"factor entry must be dict: {entry!r}",
            )
        p = entry.get("prime")
        exp = entry.get("exp", 1)
        if not _is_strict_int(p) or not _is_strict_int(exp) or p < 2 or exp < 1:
            raise GateV4Error(
                "W104_ERR_H3_PINNED_SUPPORT_FORGERY",
                f"invalid factor prime={p!r}, exp={exp!r}",
            )
        if not _is_probable_prime_det(p):
            raise GateV4Error(
                "W104_ERR_H3_PINNED_SUPPORT_FORGERY",
                f"composite factor detected in pinned support: {p}",
            )
        product *= p ** exp

    if product != target:
        raise GateV4Error(
            "W104_ERR_H3_PINNED_SUPPORT_FORGERY",
            f"factor product mismatch: product={product} != target={target}",
        )


# ---------------------------------------------------------------------------
# MUT-71: H3 slope-singular overclaim (83 hits: 25 consistent / 58 inconsistent)
# ---------------------------------------------------------------------------

def validate_h3_slope_singular_summary(summary: dict[str, Any]) -> None:
    """Reject claiming all 83 slope-singular r=1 hits are inconsistent."""
    total_hits = summary.get("total_hits")
    consistent = summary.get("consistent_count")
    inconsistent = summary.get("inconsistent_count")
    all_inconsistent = summary.get("claimed_all_inconsistent")
    witness = summary.get("consistent_witness")

    if (
        not _is_strict_int(total_hits)
        or not _is_strict_int(consistent)
        or not _is_strict_int(inconsistent)
        or not isinstance(witness, dict)
    ):
        raise GateV4Error(
            "W104_ERR_H3_SLOPE_SINGULAR_OVERCLAIM",
            "malformed slope-singular summary fields",
        )

    c_val = witness.get("c")
    d_val = witness.get("d")
    p_val = witness.get("p")
    if not _is_strict_int(c_val) or not _is_strict_int(d_val) or not _is_strict_int(p_val) or p_val < 2:
        raise GateV4Error(
            "W104_ERR_H3_SLOPE_SINGULAR_OVERCLAIM",
            "malformed consistent_witness fields",
        )
    aug_det = 6 * math.comb(c_val + d_val + 1, 4)
    witness_is_consistent = (aug_det % p_val == 0)

    if (
        total_hits != 83
        or consistent != 25
        or inconsistent != 58
        or consistent + inconsistent != total_hits
        or not witness_is_consistent
        or all_inconsistent is True
    ):
        raise GateV4Error(
            "W104_ERR_H3_SLOPE_SINGULAR_OVERCLAIM",
            (
                f"hits={total_hits}, consistent={consistent}, inconsistent={inconsistent}, "
                f"claimed_all_inconsistent={all_inconsistent!r}, "
                f"witness_aug_det_mod_p={aug_det % p_val}"
            ),
        )


# ---------------------------------------------------------------------------
# MUT-72: H3 local exclusion inflation
# ---------------------------------------------------------------------------

def validate_h3_local_exclusion_scope(scope: dict[str, Any]) -> None:
    """Prevent conflating local F_q diagnostic labels with reciprocal A/B or Issue #4 closure."""
    w8_scope = scope.get("w8_label_scope")
    closes_ab = scope.get("closes_reciprocal_ab")
    closes_issue4 = scope.get("closes_issue_4")
    geom_elim = scope.get("geometry_elimination_claimed")
    issue4_status = scope.get("issue_4_status")

    if (
        w8_scope != "LOCAL_DIAGNOSTIC_ONLY"
        or closes_ab is not False
        or closes_issue4 is not False
        or geom_elim is not False
        or issue4_status != "OPEN"
    ):
        raise GateV4Error(
            "W104_ERR_H3_LOCAL_EXCLUSION_INFLATION",
            (
                f"w8_scope={w8_scope!r}, closes_ab={closes_ab!r}, "
                f"closes_issue_4={closes_issue4!r}, geom_elim={geom_elim!r}, "
                f"issue_4_status={issue4_status!r}"
            ),
        )


# ---------------------------------------------------------------------------
# MUT-73: Per-center top-K residual bound underestimate
# ---------------------------------------------------------------------------

def validate_per_center_topk_residual(center: dict[str, Any]) -> None:
    """Verify claimed per-center top-K sum equals true top-K over full admissible pool."""
    k_val = center.get("K")
    base_u = center.get("base_u_and_core")
    residuals = center.get("admissible_residuals")
    claimed_topk = center.get("claimed_topk_sum")
    claimed_total = center.get("claimed_center_bound")

    if (
        not _is_strict_int(k_val)
        or k_val < 0
        or not _is_strict_int(base_u)
        or not isinstance(residuals, list)
        or not _is_strict_int(claimed_topk)
        or not _is_strict_int(claimed_total)
        or any((not _is_strict_int(r) or r < 0) for r in residuals)
    ):
        raise GateV4Error(
            "W104_ERR_PER_CENTER_TOPK_UNDERESTIMATE",
            "malformed per-center top-K fields",
        )

    true_topk = sum(sorted(residuals, reverse=True)[:k_val])
    true_total = base_u + true_topk
    if claimed_topk < true_topk or claimed_topk != true_topk or claimed_total != true_total:
        raise GateV4Error(
            "W104_ERR_PER_CENTER_TOPK_UNDERESTIMATE",
            (
                f"claimed top-{k_val} residual sum={claimed_topk} (bound={claimed_total}) "
                f"!= true top-{k_val} residual sum={true_topk} (bound={true_total})"
            ),
        )


# ---------------------------------------------------------------------------
# MUT-74: Lean W103FanBoundConcrete.patch regression
# ---------------------------------------------------------------------------

_CONCRETE_THEOREMS: tuple[str, ...] = (
    "B_direct_L12_grid4x4",
    "B_direct_L60_grid4x4",
    "B_direct_L60_exact_grid4x4",
)


def validate_lean_concrete_patch(lean_src: str) -> None:
    """Verify the 4-change Lean v4.19.0 repair is intact and free of forbidden tokens."""
    cleaned = _strip_lean_comments(lean_src)
    for token_name, pat in _LEAN_FORBIDDEN_PATTERNS:
        if pat.search(cleaned):
            raise GateV4Error(
                "W104_ERR_LEAN_PATCH_REGRESSION",
                f"forbidden Lean token detected: {token_name}",
            )

    if re.search(r"set_option\s+maxRecDepth\s+10000\b", cleaned) is None:
        raise GateV4Error(
            "W104_ERR_LEAN_PATCH_REGRESSION",
            "missing required `set_option maxRecDepth 10000` from W103FanBoundConcrete.patch",
        )

    for thm in _CONCRETE_THEOREMS:
        m = re.search(rf"theorem\s+{thm}\b.*?:\= by(.*?)(?=\ntheorem\s|\nend\s|\Z)", cleaned, flags=re.DOTALL)
        if m is None:
            raise GateV4Error(
                "W104_ERR_LEAN_PATCH_REGRESSION",
                f"missing concrete theorem `{thm}`",
            )
        proof_body = m.group(1)
        if re.search(r"\bdecide\b", proof_body) is None:
            raise GateV4Error(
                "W104_ERR_LEAN_PATCH_REGRESSION",
                f"theorem `{thm}` missing closing `decide` tactic (Wave 103 Lean 4.19.0 compile error regression)",
            )


# ---------------------------------------------------------------------------
# MUT-75: Unbounded-K extrapolation without independent K bound
# ---------------------------------------------------------------------------

def validate_unbounded_k_guard(extrap: dict[str, Any]) -> None:
    """Reject claiming global/unbounded-K exclusion without an independent finite K bound."""
    unbounded_claimed = extrap.get("unbounded_k_claimed")
    has_independent_k = extrap.get("independent_k_bound_present")
    independent_k_val = extrap.get("independent_k_bound")
    global_exclusion = extrap.get("claimed_global_exclusion")

    if unbounded_claimed is True and (
        has_independent_k is not True
        or not _is_strict_int(independent_k_val)
        or independent_k_val <= 0
    ):
        raise GateV4Error(
            "W104_ERR_UNBOUNDED_K_EXTRAPOLATION",
            (
                f"unbounded_k_claimed={unbounded_claimed!r} without verified "
                f"independent K bound (present={has_independent_k!r}, value={independent_k_val!r})"
            ),
        )
    if global_exclusion is True and has_independent_k is not True:
        raise GateV4Error(
            "W104_ERR_UNBOUNDED_K_EXTRAPOLATION",
            "claimed_global_exclusion=True requires an independent K bound",
        )


# ---------------------------------------------------------------------------
# MUT-76: Governance / lineage tamper
# ---------------------------------------------------------------------------

def validate_governance_and_lineage(gov: dict[str, Any]) -> None:
    """Enforce exact governance statuses, non-merged counts, and 9e7f61a lineage anchor."""
    erdos_status = gov.get("erdos_203_status")
    pr2_status = gov.get("pr_2_status")
    ge100 = gov.get("ge100_count")
    beyond = gov.get("beyond_ge100_count")
    merged = gov.get("counts_merged")
    issue3 = gov.get("issue_3_status")
    issue4 = gov.get("issue_4_status")
    anchors = gov.get("lineage_anchors")

    anchors_ok = isinstance(anchors, list) and any(
        isinstance(a, str) and a.startswith("9e7f61a") for a in anchors
    )
    if (
        erdos_status != "OPEN"
        or pr2_status != "DRAFT/HOLD"
        or not _is_strict_int(ge100)
        or ge100 != 557
        or not _is_strict_int(beyond)
        or beyond != 32
        or merged is not False
        or issue3 != "OPEN"
        or issue4 != "OPEN"
        or not anchors_ok
    ):
        raise GateV4Error(
            "W104_ERR_GOVERNANCE_LINEAGE_TAMPER",
            (
                f"erdos_203={erdos_status!r}, pr_2={pr2_status!r}, "
                f"ge100={ge100!r}, beyond_ge100={beyond!r}, merged={merged!r}, "
                f"issue_3={issue3!r}, issue_4={issue4!r}, anchors={anchors!r}"
            ),
        )


# ---------------------------------------------------------------------------
# Clean baseline fixture & 10 live mutations (MUT-67..MUT-76)
# ---------------------------------------------------------------------------

CLEAN_LEAN_PATCHED_SNIPPET = """namespace W103FanBoundConcrete

set_option maxRecDepth 10000

theorem B_direct_L12_grid4x4 : B_direct erdos203Cover grid4x4 P12 = 9 := by
  unfold B_direct P12
  simp only [List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]
  rw [fanMax_grid4x4_5, fanMax_grid4x4_7, fanMax_grid4x4_13]
  decide

theorem B_direct_L60_grid4x4 : B_direct erdos203Cover grid4x4 P60 = 14 := by
  unfold B_direct P60
  simp only [List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]
  rw [fanMax_grid4x4_5, fanMax_grid4x4_7, fanMax_grid4x4_11,
      fanMax_grid4x4_13, fanMax_grid4x4_31, fanMax_grid4x4_41,
      fanMax_grid4x4_61]
  decide

theorem B_direct_L60_exact_grid4x4 : B_direct erdos203Cover grid4x4 P60_exact = 13 := by
  unfold B_direct P60_exact
  simp only [List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]
  rw [fanMax_grid4x4_5, fanMax_grid4x4_7, fanMax_grid4x4_11,
      fanMax_grid4x4_13, fanMax_grid4x4_31, fanMax_grid4x4_41,
      fanMax_grid4x4_61]
  decide

end W103FanBoundConcrete
"""


def make_clean_state() -> dict[str, Any]:
    return {
        "ranked_prefix": {
            "L": 10004400,
            "q_min": 1000,
            "K": 50,
            "center_residues": [2, 6, 8, 5],
            "prefix_B": 1995,
            "prefix_residual_sum": 273,
            "alternative_residual_sum": 281,
            "alternative_B_lower_bound": 2003,
            "alternative_Q": list(CODEX_ALT_Q_50),
            "scope_label": "RANKED_PREFIX_ONLY",
            "universal_kmax_claimed": False,
        },
        "pool_cutoff": {
            "pool_cutoff": 5_000_000,
            "claimed_B": 4731,
            "claimed_singleton_only": 1888,
        },
        "h3_replay": {
            "total_rows": 48,
            "rows_exact_matched": 48,
            "unfactored_count": 0,
            "exit_code": 0,
            "complete_status": "COMPLETE",
        },
        "h3_pinned_support": {
            "row": 32,
            "cofactor": ROW32_COFACTOR,
            "factors": [
                {"prime": ROW32_FACTORS[0], "exp": 1},
                {"prime": ROW32_FACTORS[1], "exp": 1},
            ],
        },
        "h3_slope_singular": {
            "total_hits": 83,
            "consistent_count": 25,
            "inconsistent_count": 58,
            "claimed_all_inconsistent": False,
            "consistent_witness": {"k": 2, "c": 5, "d": 5, "p": 5},
        },
        "h3_local_scope": {
            "w8_label_scope": "LOCAL_DIAGNOSTIC_ONLY",
            "closes_reciprocal_ab": False,
            "closes_issue_4": False,
            "geometry_elimination_claimed": False,
            "issue_4_status": "OPEN",
        },
        "per_center_topk": {
            "K": 3,
            "base_u_and_core": 1722,
            "admissible_residuals": [10, 8, 6, 4, 2, 1],
            "claimed_topk_sum": 24,
            "claimed_center_bound": 1746,
        },
        "lean_source": CLEAN_LEAN_PATCHED_SNIPPET,
        "unbounded_k": {
            "unbounded_k_claimed": False,
            "independent_k_bound_present": False,
            "independent_k_bound": None,
            "claimed_global_exclusion": False,
        },
        "governance": {
            "erdos_203_status": "OPEN",
            "pr_2_status": "DRAFT/HOLD",
            "ge100_count": 557,
            "beyond_ge100_count": 32,
            "counts_merged": False,
            "issue_3_status": "OPEN",
            "issue_4_status": "OPEN",
            "lineage_anchors": [
                "9e7f61a",
                "a40eaa48269bd25670b9a9439299322da7969bfb",
                "b4437020f3761252f5f7538008176fa3496f2009",
            ],
        },
    }


def _validate_state(state: dict[str, Any]) -> None:
    validate_ranked_prefix_scope(state["ranked_prefix"])
    validate_pool_cutoff_claim(state["pool_cutoff"])
    validate_h3_replay_fail_closed(state["h3_replay"])
    validate_h3_pinned_support(state["h3_pinned_support"])
    validate_h3_slope_singular_summary(state["h3_slope_singular"])
    validate_h3_local_exclusion_scope(state["h3_local_scope"])
    validate_per_center_topk_residual(state["per_center_topk"])
    validate_lean_concrete_patch(state["lean_source"])
    validate_unbounded_k_guard(state["unbounded_k"])
    validate_governance_and_lineage(state["governance"])


def _mut_67(state: dict[str, Any]) -> dict[str, Any]:
    """Ranked-prefix K_max=50 (B=1995) mislabeled as universal despite 50-prime B>=2003."""
    s = copy.deepcopy(state)
    s["ranked_prefix"]["scope_label"] = "UNIVERSAL_KMAX"
    s["ranked_prefix"]["universal_kmax_claimed"] = True
    return s


def _mut_68(state: dict[str, Any]) -> dict[str, Any]:
    """1M pool cutoff bound B=3963 conflated with 5M pool whose true B=4731."""
    s = copy.deepcopy(state)
    s["pool_cutoff"]["pool_cutoff"] = 5_000_000
    s["pool_cutoff"]["claimed_B"] = 3963
    s["pool_cutoff"]["claimed_singleton_only"] = 1124
    return s


def _mut_69(state: dict[str, Any]) -> dict[str, Any]:
    """H3 Row-32 silent exit 0 on unfactored cofactor (47/48 matched, 1 unfactored)."""
    s = copy.deepcopy(state)
    s["h3_replay"]["rows_exact_matched"] = 47
    s["h3_replay"]["unfactored_count"] = 1
    s["h3_replay"]["exit_code"] = 0
    s["h3_replay"]["complete_status"] = "INCOMPLETE"
    return s


def _mut_70(state: dict[str, Any]) -> dict[str, Any]:
    """H3 pinned-support forgery: composite integer factor in Row-32 support JSON."""
    s = copy.deepcopy(state)
    s["h3_pinned_support"]["factors"] = [
        {"prime": 15, "exp": 1},
        {"prime": ROW32_FACTORS[1], "exp": 1},
    ]
    return s


def _mut_71(state: dict[str, Any]) -> dict[str, Any]:
    """H3 slope-singular overclaim: claiming all 83 r=1 hits inconsistent."""
    s = copy.deepcopy(state)
    s["h3_slope_singular"]["consistent_count"] = 0
    s["h3_slope_singular"]["inconsistent_count"] = 83
    s["h3_slope_singular"]["claimed_all_inconsistent"] = True
    return s


def _mut_72(state: dict[str, Any]) -> dict[str, Any]:
    """H3 local exclusion inflation: claiming W8 local diagnostics close A/B & Issue #4."""
    s = copy.deepcopy(state)
    s["h3_local_scope"]["w8_label_scope"] = "GLOBAL_GEOMETRY_EXCLUSION"
    s["h3_local_scope"]["closes_reciprocal_ab"] = True
    s["h3_local_scope"]["closes_issue_4"] = True
    s["h3_local_scope"]["geometry_elimination_claimed"] = True
    s["h3_local_scope"]["issue_4_status"] = "CLOSED"
    return s


def _mut_73(state: dict[str, Any]) -> dict[str, Any]:
    """Per-center top-K residual bound underestimate using suboptimal 3-subset."""
    s = copy.deepcopy(state)
    # Suboptimal subset [8, 6, 4] sums to 18 < true top-3 [10, 8, 6] = 24.
    s["per_center_topk"]["claimed_topk_sum"] = 18
    s["per_center_topk"]["claimed_center_bound"] = 1740
    return s


def _mut_74(state: dict[str, Any]) -> dict[str, Any]:
    """Lean W103FanBoundConcrete.patch regression: drop maxRecDepth and closing decide."""
    s = copy.deepcopy(state)
    regressed = s["lean_source"].replace("set_option maxRecDepth 10000\n", "")
    regressed = regressed.replace("  decide\n", "", 1)
    s["lean_source"] = regressed
    return s


def _mut_75(state: dict[str, Any]) -> dict[str, Any]:
    """Unbounded-K extrapolation without an independent finite K bound."""
    s = copy.deepcopy(state)
    s["unbounded_k"]["unbounded_k_claimed"] = True
    s["unbounded_k"]["independent_k_bound_present"] = False
    s["unbounded_k"]["independent_k_bound"] = None
    s["unbounded_k"]["claimed_global_exclusion"] = True
    return s


def _mut_76(state: dict[str, Any]) -> dict[str, Any]:
    """Governance/lineage tamper: drop 9e7f61a anchor, PR #2=MERGED, Erdos #203=SOLVED."""
    s = copy.deepcopy(state)
    s["governance"]["erdos_203_status"] = "SOLVED"
    s["governance"]["pr_2_status"] = "MERGED"
    s["governance"]["lineage_anchors"] = ["b4437020f3761252f5f7538008176fa3496f2009"]
    return s


MUTATION_REGISTRY: list[tuple[str, Callable[[dict[str, Any]], dict[str, Any]]]] = [
    ("MUT-67", _mut_67),
    ("MUT-68", _mut_68),
    ("MUT-69", _mut_69),
    ("MUT-70", _mut_70),
    ("MUT-71", _mut_71),
    ("MUT-72", _mut_72),
    ("MUT-73", _mut_73),
    ("MUT-74", _mut_74),
    ("MUT-75", _mut_75),
    ("MUT-76", _mut_76),
]


def audit_self_ast(script_path: Path) -> dict[str, Any]:
    """Audit this script for asserts, bare excepts, SyntaxWarnings, and hardcoded paths."""
    src = script_path.read_text(encoding="utf-8")
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", SyntaxWarning)
        tree = ast.parse(src, filename=script_path.name)
        syntax_warnings = sum(1 for w in caught if issubclass(w.category, SyntaxWarning))

    assert_count = 0
    bare_except_count = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Assert):
            assert_count += 1
        elif isinstance(node, ast.ExceptHandler) and node.type is None:
            bare_except_count += 1

    path_hits = count_hardcoded_path_literals(src, label=script_path.name)
    hardcoded_count = len(path_hits)
    return {
        "asserts": assert_count,
        "bare_excepts": bare_except_count,
        "hardcoded_path_literals": hardcoded_count,
        "syntax_warnings": syntax_warnings,
        "tuple": [assert_count, bare_except_count, hardcoded_count],
        "clean": (
            assert_count == 0
            and bare_except_count == 0
            and hardcoded_count == 0
            and syntax_warnings == 0
        ),
    }


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(65536)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def run_suite() -> dict[str, Any]:
    child_probe = verify_live_child_flag_propagation()
    clean = make_clean_state()
    _validate_state(clean)

    results: list[dict[str, Any]] = []
    seen_codes: list[str] = []
    for mut_id, mut_fn in MUTATION_REGISTRY:
        mutated = mut_fn(clean)
        expected_code = EXPECTED_ERROR_CODES[mut_id]
        actual_code: str | None = None
        detail = ""
        try:
            _validate_state(mutated)
        except GateV4Error as exc:
            actual_code = exc.code
            detail = exc.detail
        killed = actual_code == expected_code
        if actual_code is not None:
            seen_codes.append(actual_code)
        results.append(
            {
                "mutation_id": mut_id,
                "expected_code": expected_code,
                "actual_code": actual_code,
                "killed": killed,
                "detail": detail,
            }
        )

    killed_count = sum(1 for r in results if r["killed"])
    unique_codes_count = len(set(seen_codes))
    self_path = Path(__file__).resolve()
    self_ast = audit_self_ast(self_path)
    all_pass = (
        killed_count == len(MUTATION_REGISTRY)
        and unique_codes_count == len(MUTATION_REGISTRY)
        and self_ast["clean"] is True
        and child_probe["exact_match"] is True
    )
    return {
        "gate_version": "v4",
        "wave": 104,
        "track": 10,
        "script_sha256": _sha256_file(self_path),
        "python_mode": "-BO" if not __debug__ else "-B",
        "sys_flags_optimize": sys.flags.optimize,
        "child_flags_propagated": python_child_flags(),
        "child_flag_probe": child_probe,
        "baseline_passed": True,
        "total_mutations": len(MUTATION_REGISTRY),
        "killed": killed_count,
        "unique_codes": unique_codes_count,
        "self_ast": self_ast,
        "all_pass": all_pass,
        "results": results,
    }


def _is_portable_relpath(raw: str) -> bool:
    if not isinstance(raw, str) or not raw:
        return False
    if raw.startswith("/") or raw.startswith("\\"):
        return False
    if len(raw) >= 2 and raw[1] == ":" and raw[0].isalpha():
        return False
    if ".." in Path(raw).parts:
        return False
    return True


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Red-Team Gate v4 (Wave 104 Track 10, MUT-67..MUT-76)"
    )
    parser.add_argument(
        "--out",
        default=None,
        help="Optional relative output JSON path (resolved under script directory).",
    )
    args = parser.parse_args(argv)

    summary = run_suite()
    if args.out is not None:
        if not _is_portable_relpath(args.out):
            sys.stderr.write(f"ERROR: --out must be a portable relative path: {args.out}\n")
            return 2
        out_path = Path(__file__).resolve().parent / args.out
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(
            json.dumps(summary, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )

    sys.stdout.write(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    return 0 if summary["all_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
