#!/usr/bin/env python3
"""Proof-carrying receipt gate (v4): witness vs refutation vs exhaustive bound.

Supports two sub-modes:
  --mode dual    : Pure-cover certificate verification with optional C++/Python
                   parity via --gcd-bin and --fan-bin.
  --mode receipt : Strict 3-way separation of receipt kinds:
                     1. WITNESS_OBSERVATION (never certifies an upper bound)
                     2. BOUND_REFUTATION (requires strict W > claimed_B)
                     3. EXHAUSTIVE_CONDITIONAL_BOUND (requires explicit center
                        convention, manifest_sha256, complete support flags,
                        k_premise, and exact exhaustive recomputation over all
                        center residue tuples under the declared convention).

Portable standard-library implementation. Zero asserts, zero bare excepts.
"""

from __future__ import annotations

import argparse
import collections
import hashlib
import itertools
import json
import math
import pathlib
import re
import subprocess
import sys
from typing import Any

HEX64_RE = re.compile(r"^[0-9a-f]{64}$")

VALID_RECEIPT_KINDS = (
    "WITNESS_OBSERVATION",
    "BOUND_REFUTATION",
    "EXHAUSTIVE_CONDITIONAL_BOUND",
)

VALID_CENTER_CONVENTIONS = (
    "NONEMPTY_CORE_ONLY",
    "ALL_RESIDUES_INCLUDING_EMPTY",
)

ERR_BAD_JSON = "W105_RECEIPT_ERR_BAD_JSON"
ERR_MISSING_FIELD = "W105_RECEIPT_ERR_MISSING_FIELD"
ERR_BAD_TYPE = "W105_RECEIPT_ERR_BAD_TYPE"
ERR_BAD_PRIME = "W105_RECEIPT_ERR_BAD_PRIME"
ERR_UNKNOWN_KIND = "W105_RECEIPT_ERR_UNKNOWN_KIND"
ERR_WITNESS_CERT = "W105_RECEIPT_ERR_WITNESS_CANNOT_CERTIFY_BOUND"
ERR_WITNESS_MISMATCH = "W105_RECEIPT_ERR_WITNESS_MISMATCH"
ERR_REFUTATION_NOT_STRICT = "W105_RECEIPT_ERR_REFUTATION_NOT_STRICT"
ERR_CENTER_CONVENTION_MISMATCH = "W105_RECEIPT_ERR_CENTER_CONVENTION_MISMATCH"
ERR_MISSING_CENTER_CONVENTION = "W105_RECEIPT_ERR_MISSING_CENTER_CONVENTION"
ERR_MISSING_MANIFEST = "W105_RECEIPT_ERR_MISSING_MANIFEST_SHA256"
ERR_MISSING_SUPPORT = "W105_RECEIPT_ERR_MISSING_SUPPORT"
ERR_INVALID_K_PREMISE = "W105_RECEIPT_ERR_INVALID_K_PREMISE"
ERR_BOUND_MISMATCH = "W105_RECEIPT_ERR_BOUND_MISMATCH"
ERR_DUAL_MISSING_INPUT = "W105_DUAL_ERR_MISSING_INPUT"
ERR_DUAL_PARITY = "W105_DUAL_ERR_PARITY_FAILURE"


class GateError(Exception):
    """Structured fail-closed gate error carrying a canonical error code."""

    def __init__(self, code: str, message: str, detail: dict[str, Any] | None = None) -> None:
        super().__init__(message)
        self.code = code
        self.message = message
        self.detail = detail or {}


def is_strict_int(val: Any) -> bool:
    return isinstance(val, int) and not isinstance(val, bool)


def is_prime_deterministic(n: int) -> bool:
    if not is_strict_int(n) or n < 2:
        return False
    if n in (2, 3):
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    limit = math.isqrt(n)
    d = 5
    while d <= limit:
        if n % d == 0 or n % (d + 2) == 0:
            return False
        d += 6
    return True


def require_prime_list(obj: Any, name: str, allow_empty: bool = True) -> list[int]:
    if not isinstance(obj, list):
        raise GateError(ERR_BAD_TYPE, f"{name} must be a list of integers")
    if not allow_empty and len(obj) == 0:
        raise GateError(ERR_MISSING_SUPPORT, f"{name} must be nonempty")
    seen: set[int] = set()
    out: list[int] = []
    for item in obj:
        if not is_strict_int(item):
            raise GateError(ERR_BAD_TYPE, f"{name} contains non-integer entry: {item!r}")
        if item in seen:
            raise GateError(ERR_BAD_PRIME, f"{name} contains duplicate prime: {item}")
        if not is_prime_deterministic(item):
            raise GateError(ERR_BAD_PRIME, f"{name} contains non-prime entry: {item}")
        seen.add(item)
        out.append(item)
    return out


def require_grid(grid_shape: Any) -> tuple[int, int, list[int]]:
    if not isinstance(grid_shape, list) or len(grid_shape) != 2:
        raise GateError(ERR_BAD_TYPE, "grid_shape must be a 2-element list [R, C]")
    r_dim, c_dim = grid_shape
    if not is_strict_int(r_dim) or not is_strict_int(c_dim) or r_dim < 1 or c_dim < 1:
        raise GateError(ERR_BAD_TYPE, "grid_shape entries must be positive integers")
    points = [pow(2, a) * pow(3, b) for a in range(r_dim) for b in range(c_dim)]
    return r_dim, c_dim, points


def max_fibre_weight(values: list[int], modulus: int) -> int:
    if not values:
        return 0
    return max(collections.Counter(v % modulus for v in values).values())


def score_center(
    points: list[int],
    centers: list[int],
    base_primes: list[int],
    candidate_pool: list[int],
    k_budget: int,
    center_residues: list[int],
    selected_ext: list[int] | None = None,
) -> dict[str, Any]:
    if len(center_residues) != len(centers):
        raise GateError(ERR_BAD_TYPE, "center_residues length must match centers length")
    for c_p, res in zip(centers, center_residues):
        if not is_strict_int(res) or res < 0 or res >= c_p:
            raise GateError(ERR_BAD_TYPE, f"residue {res!r} out of range for center prime {c_p}")

    residual = [
        v for v in points
        if all(v % c_p != res for c_p, res in zip(centers, center_residues))
    ]
    core_covered = len(points) - len(residual)
    center_set = set(centers)
    base_leaf_sum = sum(
        max_fibre_weight(residual, q) for q in base_primes if q not in center_set
    )
    ext_weights = [(q, max_fibre_weight(residual, q)) for q in candidate_pool]
    ext_weights_sorted = sorted(ext_weights, key=lambda pair: (-pair[1], pair[0]))
    topk_ext_sum = sum(w for _, w in ext_weights_sorted[:k_budget])
    topk_primes = [q for q, _ in ext_weights_sorted[:k_budget]]

    if selected_ext is not None:
        selected_sum = sum(max_fibre_weight(residual, q) for q in selected_ext)
        total = core_covered + base_leaf_sum + selected_sum
    else:
        selected_sum = topk_ext_sum
        total = core_covered + base_leaf_sum + topk_ext_sum

    return {
        "center_residues": list(center_residues),
        "grid_size": len(points),
        "core_covered": core_covered,
        "residual_size": len(residual),
        "base_leaf_sum": base_leaf_sum,
        "ext_selected_sum": selected_sum,
        "ext_topk_sum": topk_ext_sum,
        "ext_topk_primes": topk_primes,
        "total_score": total,
        "total_topk_score": core_covered + base_leaf_sum + topk_ext_sum,
    }


def whole_grid_ranked_prefix(
    points: list[int],
    candidate_pool: list[int],
    k_budget: int,
) -> list[int]:
    ranked = sorted(
        candidate_pool,
        key=lambda q: (-max_fibre_weight(points, q), q),
    )
    return ranked[:k_budget]


def exhaustive_max(
    points: list[int],
    centers: list[int],
    base_primes: list[int],
    candidate_pool: list[int],
    k_budget: int,
    convention: str,
    fixed_ext: list[int] | None = None,
) -> dict[str, Any]:
    if convention == "ALL_RESIDUES_INCLUDING_EMPTY":
        residue_lists = [list(range(c_p)) for c_p in centers]
    elif convention == "NONEMPTY_CORE_ONLY":
        residue_lists = [sorted({v % c_p for v in points}) for c_p in centers]
    else:
        raise GateError(
            ERR_MISSING_CENTER_CONVENTION,
            f"Unsupported center_convention: {convention!r}",
        )

    best_score = -1
    best_center: list[int] = []
    states_checked = 0
    for r_tuple in itertools.product(*residue_lists):
        states_checked += 1
        r_list = list(r_tuple)
        res = score_center(
            points,
            centers,
            base_primes,
            candidate_pool,
            k_budget,
            r_list,
            selected_ext=fixed_ext,
        )
        score = res["total_score"]
        if score > best_score:
            best_score = score
            best_center = r_list

    return {
        "center_convention": convention,
        "states_checked": states_checked,
        "max_score": best_score,
        "attaining_center": best_center,
    }


def parse_common_instance(doc: dict[str, Any]) -> tuple[list[int], list[int], list[int], list[int], int]:
    for key in ("grid_shape", "centers", "base_primes", "candidate_pool", "K"):
        if key not in doc:
            raise GateError(ERR_MISSING_FIELD, f"Missing required field: {key}")

    _, _, points = require_grid(doc["grid_shape"])
    centers = require_prime_list(doc["centers"], "centers", allow_empty=True)
    base_primes = require_prime_list(doc["base_primes"], "base_primes", allow_empty=True)
    candidate_pool = require_prime_list(doc["candidate_pool"], "candidate_pool", allow_empty=True)

    k_budget = doc["K"]
    if not is_strict_int(k_budget) or k_budget < 0:
        raise GateError(ERR_BAD_TYPE, "K must be a non-negative integer")
    if k_budget > len(candidate_pool):
        raise GateError(
            ERR_MISSING_SUPPORT,
            f"K={k_budget} exceeds candidate_pool size {len(candidate_pool)}",
        )

    base_set = set(base_primes)
    for c_p in centers:
        if c_p not in base_set:
            raise GateError(ERR_BAD_PRIME, f"center prime {c_p} is not in base_primes")

    overlap = base_set.intersection(candidate_pool)
    if overlap:
        raise GateError(
            ERR_BAD_PRIME,
            f"base_primes and candidate_pool must be disjoint; overlap={sorted(overlap)}",
        )

    return points, centers, base_primes, candidate_pool, k_budget


def parse_selected_ext(
    doc: dict[str, Any],
    candidate_pool: list[int],
    k_budget: int,
) -> list[int] | None:
    if "selected_external_primes" not in doc or doc["selected_external_primes"] is None:
        return None
    sel = require_prime_list(doc["selected_external_primes"], "selected_external_primes", allow_empty=True)
    if len(sel) > k_budget:
        raise GateError(ERR_BAD_TYPE, f"selected_external_primes length {len(sel)} exceeds K={k_budget}")
    pool_set = set(candidate_pool)
    outside = [q for q in sel if q not in pool_set]
    if outside:
        raise GateError(ERR_BAD_PRIME, f"selected_external_primes not in candidate_pool: {outside}")
    return sel


def verify_witness_observation(doc: dict[str, Any]) -> dict[str, Any]:
    if doc.get("certifies_upper_bound") is True:
        raise GateError(
            ERR_WITNESS_CERT,
            "WITNESS_OBSERVATION can never certify a global upper bound",
        )
    if "center_residues" not in doc:
        raise GateError(ERR_MISSING_FIELD, "Missing required field: center_residues")

    points, centers, base_primes, candidate_pool, k_budget = parse_common_instance(doc)
    selected_ext = parse_selected_ext(doc, candidate_pool, k_budget)
    center_res = doc["center_residues"]
    if not isinstance(center_res, list):
        raise GateError(ERR_BAD_TYPE, "center_residues must be a list of integers")

    obs = score_center(
        points, centers, base_primes, candidate_pool, k_budget, center_res, selected_ext=selected_ext
    )
    if "observed_W" in doc and doc["observed_W"] is not None:
        if not is_strict_int(doc["observed_W"]):
            raise GateError(ERR_BAD_TYPE, "observed_W must be an integer")
        if doc["observed_W"] != obs["total_score"]:
            raise GateError(
                ERR_WITNESS_MISMATCH,
                f"observed_W={doc['observed_W']} != recomputed {obs['total_score']}",
            )

    prefix_primes = whole_grid_ranked_prefix(points, candidate_pool, k_budget)
    prefix_obs = score_center(
        points, centers, base_primes, candidate_pool, k_budget, center_res, selected_ext=prefix_primes
    )

    return {
        "status": "PASS",
        "receipt_kind": "WITNESS_OBSERVATION",
        "verdict": "OBSERVED_WITNESS_ONLY",
        "certifies_upper_bound": False,
        "conditional": True,
        "observed_W": obs["total_score"],
        "observation": obs,
        "local_ranked_prefix": {
            "prefix_primes": prefix_primes,
            "prefix_score_at_center": prefix_obs["total_score"],
            "prefix_ext_sum_at_center": prefix_obs["ext_selected_sum"],
            "alt_exceeds_prefix_locally": obs["ext_selected_sum"] > prefix_obs["ext_selected_sum"],
        },
        "note": "Single-center score W is a lower-bound observation only; it never certifies or contradicts a global upper bound unless W > B.",
    }


def verify_bound_refutation(doc: dict[str, Any]) -> dict[str, Any]:
    if "claimed_B" not in doc:
        raise GateError(ERR_MISSING_FIELD, "Missing required field: claimed_B")
    if "center_residues" not in doc:
        raise GateError(ERR_MISSING_FIELD, "Missing required field: center_residues")

    claimed_b = doc["claimed_B"]
    if not is_strict_int(claimed_b):
        raise GateError(ERR_BAD_TYPE, "claimed_B must be an integer")

    points, centers, base_primes, candidate_pool, k_budget = parse_common_instance(doc)
    selected_ext = parse_selected_ext(doc, candidate_pool, k_budget)
    center_res = doc["center_residues"]
    if not isinstance(center_res, list):
        raise GateError(ERR_BAD_TYPE, "center_residues must be a list of integers")

    obs = score_center(
        points, centers, base_primes, candidate_pool, k_budget, center_res, selected_ext=selected_ext
    )
    witness_w = obs["total_score"]
    if "claimed_witness_W" in doc and doc["claimed_witness_W"] is not None:
        if not is_strict_int(doc["claimed_witness_W"]):
            raise GateError(ERR_BAD_TYPE, "claimed_witness_W must be an integer")
        if doc["claimed_witness_W"] != witness_w:
            raise GateError(
                ERR_WITNESS_MISMATCH,
                f"claimed_witness_W={doc['claimed_witness_W']} != recomputed {witness_w}",
            )

    if witness_w <= claimed_b:
        raise GateError(
            ERR_REFUTATION_NOT_STRICT,
            f"Refutation requires strict W > claimed_B, got W={witness_w} <= B={claimed_b}",
            detail={"recomputed_W": witness_w, "claimed_B": claimed_b},
        )

    return {
        "status": "PASS",
        "receipt_kind": "BOUND_REFUTATION",
        "verdict": "REFUTATION_CONFIRMED",
        "certifies_upper_bound": False,
        "claimed_B": claimed_b,
        "recomputed_W": witness_w,
        "strict_margin": witness_w - claimed_b,
        "observation": obs,
    }


def verify_exhaustive_conditional_bound(doc: dict[str, Any]) -> dict[str, Any]:
    convention = doc.get("center_convention")
    if convention not in VALID_CENTER_CONVENTIONS:
        raise GateError(
            ERR_MISSING_CENTER_CONVENTION,
            f"center_convention must be one of {list(VALID_CENTER_CONVENTIONS)}, got {convention!r}",
        )

    manifest_sha = doc.get("manifest_sha256")
    if not isinstance(manifest_sha, str) or not HEX64_RE.match(manifest_sha):
        raise GateError(
            ERR_MISSING_MANIFEST,
            "EXHAUSTIVE_CONDITIONAL_BOUND requires valid 64-hex lowercase manifest_sha256",
        )

    if doc.get("base_support_complete") is not True:
        raise GateError(ERR_MISSING_SUPPORT, "base_support_complete must be true")
    if doc.get("candidate_pool_complete") is not True:
        raise GateError(ERR_MISSING_SUPPORT, "candidate_pool_complete must be true")

    k_premise = doc.get("k_premise")
    indep_proof = doc.get("independent_k_proof_sha256")
    if k_premise == "CONDITIONAL_ON_K":
        conditional = True
    elif k_premise == "INDEPENDENTLY_PROVED":
        if not isinstance(indep_proof, str) or not HEX64_RE.match(indep_proof):
            raise GateError(
                ERR_INVALID_K_PREMISE,
                "INDEPENDENTLY_PROVED k_premise requires valid independent_k_proof_sha256",
            )
        conditional = False
    else:
        raise GateError(
            ERR_INVALID_K_PREMISE,
            "k_premise must be 'CONDITIONAL_ON_K' or 'INDEPENDENTLY_PROVED' (with independent_k_proof_sha256)",
        )

    if "claimed_max_B" not in doc:
        raise GateError(ERR_MISSING_FIELD, "Missing required field: claimed_max_B")
    claimed_max = doc["claimed_max_B"]
    if not is_strict_int(claimed_max):
        raise GateError(ERR_BAD_TYPE, "claimed_max_B must be an integer")

    points, centers, base_primes, candidate_pool, k_budget = parse_common_instance(doc)
    if len(base_primes) == 0:
        raise GateError(ERR_MISSING_SUPPORT, "base_primes must be nonempty for exhaustive bound")

    other_convention = (
        "ALL_RESIDUES_INCLUDING_EMPTY"
        if convention == "NONEMPTY_CORE_ONLY"
        else "NONEMPTY_CORE_ONLY"
    )
    declared_res = exhaustive_max(points, centers, base_primes, candidate_pool, k_budget, convention)
    other_res = exhaustive_max(points, centers, base_primes, candidate_pool, k_budget, other_convention)

    if claimed_max != declared_res["max_score"]:
        if claimed_max == other_res["max_score"] and declared_res["max_score"] != other_res["max_score"]:
            raise GateError(
                ERR_CENTER_CONVENTION_MISMATCH,
                (
                    f"claimed_max_B={claimed_max} matches {other_convention} "
                    f"but receipt declares {convention} (exact={declared_res['max_score']})"
                ),
                detail={
                    "declared_convention": convention,
                    "declared_max": declared_res["max_score"],
                    "opposite_convention": other_convention,
                    "opposite_max": other_res["max_score"],
                    "claimed_max_B": claimed_max,
                },
            )
        raise GateError(
            ERR_BOUND_MISMATCH,
            f"claimed_max_B={claimed_max} != exact {declared_res['max_score']} under {convention}",
            detail={
                "declared_convention": convention,
                "declared_max": declared_res["max_score"],
                "claimed_max_B": claimed_max,
            },
        )

    prefix_info: dict[str, Any] | None = None
    if "claimed_prefix_max_B" in doc and doc["claimed_prefix_max_B"] is not None:
        cpb = doc["claimed_prefix_max_B"]
        if not is_strict_int(cpb):
            raise GateError(ERR_BAD_TYPE, "claimed_prefix_max_B must be an integer")
        prefix_primes = whole_grid_ranked_prefix(points, candidate_pool, k_budget)
        prefix_res = exhaustive_max(
            points,
            centers,
            base_primes,
            candidate_pool,
            k_budget,
            convention,
            fixed_ext=prefix_primes,
        )
        if cpb != prefix_res["max_score"]:
            raise GateError(
                ERR_BOUND_MISMATCH,
                f"claimed_prefix_max_B={cpb} != exact {prefix_res['max_score']} under {convention}",
            )
        prefix_info = {
            "prefix_primes": prefix_primes,
            "prefix_max_score": prefix_res["max_score"],
            "prefix_attaining_center": prefix_res["attaining_center"],
        }

    return {
        "status": "PASS",
        "receipt_kind": "EXHAUSTIVE_CONDITIONAL_BOUND",
        "verdict": "EXHAUSTIVE_CONDITIONAL_BOUND_VERIFIED",
        "certifies_upper_bound": True,
        "conditional": conditional,
        "k_premise": k_premise,
        "manifest_sha256": manifest_sha,
        "center_convention": convention,
        "states_checked": declared_res["states_checked"],
        "max_score": declared_res["max_score"],
        "attaining_center": declared_res["attaining_center"],
        "opposite_convention": other_convention,
        "opposite_convention_max": other_res["max_score"],
        "opposite_convention_attaining_center": other_res["attaining_center"],
        "ranked_prefix": prefix_info,
        "scope": "EXHAUSTIVE_OVER_EXPLICIT_FINITE_LIST_UNDER_DECLARED_CONVENTION",
    }


def verify_receipt_file(path: pathlib.Path) -> dict[str, Any]:
    if not path.is_file():
        raise GateError(ERR_BAD_JSON, f"Receipt file not found: {path}")
    raw = path.read_text(encoding="utf-8")
    try:
        doc = json.loads(raw)
    except json.JSONDecodeError as exc:
        raise GateError(ERR_BAD_JSON, f"Invalid JSON: {exc}") from exc
    if not isinstance(doc, dict):
        raise GateError(ERR_BAD_TYPE, "Receipt root must be a JSON object")

    kind = doc.get("receipt_kind")
    if kind not in VALID_RECEIPT_KINDS:
        raise GateError(
            ERR_UNKNOWN_KIND,
            f"receipt_kind must be one of {list(VALID_RECEIPT_KINDS)}, got {kind!r}",
        )

    if kind == "WITNESS_OBSERVATION":
        result = verify_witness_observation(doc)
    elif kind == "BOUND_REFUTATION":
        result = verify_bound_refutation(doc)
    else:
        result = verify_exhaustive_conditional_bound(doc)

    result["receipt_sha256"] = hashlib.sha256(raw.encode("utf-8")).hexdigest()
    return result


def verify_dual_mode(
    cert_path: pathlib.Path,
    gcd_bin: pathlib.Path | None,
    fan_bin: pathlib.Path | None,
) -> dict[str, Any]:
    if not cert_path.is_file():
        raise GateError(ERR_DUAL_MISSING_INPUT, f"Certificate file not found: {cert_path}")
    raw = cert_path.read_text(encoding="utf-8")
    try:
        data = json.loads(raw)
    except json.JSONDecodeError as exc:
        raise GateError(ERR_BAD_JSON, f"Invalid certificate JSON: {exc}") from exc

    rows = data if isinstance(data, list) else data.get("certificates") or data.get("rows")
    if not isinstance(rows, list) or len(rows) == 0:
        raise GateError(ERR_DUAL_MISSING_INPUT, "Certificate JSON has no rows/certificates list")

    gcd_lines: list[str] = []
    fan_lines: list[str] = []
    total_primes = 0
    total_valuations = 0
    seen_periods: set[int] = set()

    for idx, row in enumerate(rows):
        if not isinstance(row, dict):
            raise GateError(ERR_DUAL_PARITY, f"Row {idx} is not a JSON object")
        L = row.get("L")
        n = row.get("n")
        width = row.get("width")
        centers = row.get("centers")
        bitlen = row.get("gcd_bit_length")
        pcount = row.get("prime_count")
        b_dir = row.get("B_direct")
        min_cost = row.get("min_cost_dp")
        b_dp = row.get("B_from_dp")
        margin = row.get("margin")
        strict_ok = row.get("strict_ok")
        factors = row.get("factors")
        if (
            not isinstance(L, int) or L <= 0
            or not isinstance(n, int) or n <= 0
            or not isinstance(width, int) or width <= 0
            or not isinstance(centers, list) or len(centers) != width
            or not isinstance(bitlen, int) or bitlen <= 0
            or not isinstance(pcount, int) or pcount <= 0
            or not isinstance(b_dir, int) or not isinstance(min_cost, int)
            or not isinstance(b_dp, int) or not isinstance(margin, int)
            or strict_ok is not True
            or not isinstance(factors, list) or len(factors) != pcount
        ):
            raise GateError(ERR_DUAL_PARITY, f"Malformed certificate row at index {idx}")
        if L in seen_periods:
            raise GateError(ERR_DUAL_PARITY, f"Duplicate period L={L}")
        seen_periods.add(L)
        if b_dir != b_dp or margin != n - b_dir or margin <= 0:
            raise GateError(ERR_DUAL_PARITY, f"Arithmetic invariant failure at L={L}")

        toks: list[str] = []
        for f in factors:
            if not isinstance(f, dict) or not isinstance(f.get("p"), int) or not isinstance(f.get("v"), int) or f["v"] <= 0:
                raise GateError(ERR_DUAL_PARITY, f"Malformed factor entry at L={L}")
            toks.append(f"{f['p']}:{f['v']}")
            total_valuations += f["v"]
        total_primes += len(factors)

        H = row.get("H") if isinstance(row.get("H"), int) else (b_dir + min_cost)
        centers_csv = ",".join(str(c) for c in centers)
        gcd_lines.append(f"{L} {bitlen} " + " ".join(toks))
        fan_lines.append(
            f"{L} {n} {width} {centers_csv} {H} {b_dir} {min_cost} {b_dp} {margin} {pcount} "
            + " ".join(toks)
        )

    native_checked = False
    gcd_exit: int | None = None
    fan_exit: int | None = None

    if gcd_bin is not None or fan_bin is not None:
        if gcd_bin is None or fan_bin is None:
            raise GateError(
                ERR_DUAL_MISSING_INPUT,
                "Both --gcd-bin and --fan-bin are required for native C++/Python parity",
            )
        if not gcd_bin.is_file() or not fan_bin.is_file():
            raise GateError(ERR_DUAL_MISSING_INPUT, "One or both native verifier binaries do not exist")
        gcd_proc = subprocess.run(
            [str(gcd_bin), "--verify-stdin"],
            input="\n".join(gcd_lines) + "\n",
            capture_output=True,
            text=True,
        )
        fan_proc = subprocess.run(
            [str(fan_bin), "--all"],
            input="\n".join(fan_lines) + "\n",
            capture_output=True,
            text=True,
        )
        gcd_exit = gcd_proc.returncode
        fan_exit = fan_proc.returncode
        if gcd_exit != 0 or fan_exit != 0:
            raise GateError(
                ERR_DUAL_PARITY,
                f"Native parity failure: gcd_exit={gcd_exit}, fan_exit={fan_exit}",
                detail={
                    "gcd_stdout": gcd_proc.stdout[-500:],
                    "gcd_stderr": gcd_proc.stderr[-500:],
                    "fan_stdout": fan_proc.stdout[-500:],
                    "fan_stderr": fan_proc.stderr[-500:],
                },
            )
        native_checked = True

    return {
        "status": "PASS",
        "mode": "dual",
        "cert_sha256": hashlib.sha256(raw.encode("utf-8")).hexdigest(),
        "rows_verified": len(rows),
        "total_primes": total_primes,
        "total_valuations": total_valuations,
        "native_parity_checked": native_checked,
        "gcd_exit": gcd_exit,
        "fan_exit": fan_exit,
    }

def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Proof-carrying receipt gate v4 (witness vs refutation vs exhaustive bound)"
    )
    parser.add_argument(
        "--mode",
        choices=("dual", "receipt"),
        required=True,
        help="Execution mode: 'dual' or 'receipt'",
    )
    parser.add_argument("input_path", help="Path to receipt JSON or certificate JSON")
    parser.add_argument("--gcd-bin", default=None, help="Path to native GCD verifier binary (dual mode)")
    parser.add_argument("--fan-bin", default=None, help="Path to native fast fan engine binary (dual mode)")
    parser.add_argument("--out", default=None, help="Optional path to write JSON output report")
    return parser


def emit(payload: dict[str, Any], out_path: str | None) -> None:
    text = json.dumps(payload, indent=2, sort_keys=False) + "\n"
    if out_path is not None:
        pathlib.Path(out_path).write_text(text, encoding="utf-8")
    sys.stdout.write(text)


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        if args.mode == "receipt":
            result = verify_receipt_file(pathlib.Path(args.input_path))
        else:
            gcd_p = pathlib.Path(args.gcd_bin) if args.gcd_bin else None
            fan_p = pathlib.Path(args.fan_bin) if args.fan_bin else None
            result = verify_dual_mode(pathlib.Path(args.input_path), gcd_p, fan_p)
        emit(result, args.out)
        return 0
    except GateError as exc:
        err_payload = {
            "status": "FAIL",
            "mode": args.mode,
            "error_code": exc.code,
            "error": exc.message,
            "detail": exc.detail,
        }
        emit(err_payload, args.out)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
