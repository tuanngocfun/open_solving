#!/usr/bin/env python3
"""Wave 102 Track 10/10: Red-Team Gate v2 (8 New Live Mutations MUT-49..MUT-56).

- 0 `assert` statements (safe under `python3 -B` and `python3 -BO`).
- 100% portable relative paths (no hardcoded absolute paths).
- 8 unique, non-shadowed `W102_ERR_*` codes covering:
    * Codex Wave 101 contract counterexamples (MUT-49..MUT-52)
    * Local Algebra Audit Direction 3 H3 / All-k blockers (MUT-53..MUT-56)
"""

from __future__ import annotations

import argparse
import copy
import json
import math
import sys
from pathlib import Path
from typing import Any, Callable


EXPECTED_ERROR_CODES: dict[str, str] = {
    "MUT-49": "W102_ERR_EXACT_GCD_PRODUCT_MISMATCH",
    "MUT-50": "W102_ERR_UNSAMPLED_FAN_BOUND_MISMATCH",
    "MUT-51": "W102_ERR_STRICT_INT_TYPE_VIOLATION",
    "MUT-52": "W102_ERR_SUMMARY_METADATA_DRIFT",
    "MUT-53": "W102_ERR_H3_BRANCH_INTERSECTION_DROPPED_SUPPORT",
    "MUT-54": "W102_ERR_H3_PROJECTIVE_ROOT_INVERTED",
    "MUT-55": "W102_ERR_H3_REPEATED_FACTOR_CONVOLUTION",
    "MUT-56": "W102_ERR_H3_ALLK_SINGULAR_LOCUS_UNCHECKED",
}


class GateViolationError(Exception):
    def __init__(self, code: str, detail: str) -> None:
        super().__init__(f"{code}: {detail}")
        self.code = code
        self.detail = detail


def is_strict_int(value: Any) -> bool:
    return type(value) is int


def require_strict_int(value: Any, field_name: str) -> int:
    if not is_strict_int(value):
        raise GateViolationError(
            "W102_ERR_STRICT_INT_TYPE_VIOLATION",
            f"field {field_name} has type {type(value).__name__}, expected exact int",
        )
    return value


def recompute_fan_bound_toy(row: dict[str, Any]) -> int:
    """Deterministic independent fan-bound recomputation for the certificate fixture."""
    weights = row.get("fan_weights", [])
    total = 0
    for w in weights:
        total += require_strict_int(w, "fan_weights[]")
    return total


def validate_finite_bundle(bundle: dict[str, Any]) -> None:
    """Validates finite certificate bundle (MUT-49..MUT-52)."""
    certs = bundle.get("certificates")
    summary = bundle.get("summary")
    if not isinstance(certs, list) or not isinstance(summary, dict):
        raise GateViolationError(
            "W102_ERR_SUMMARY_METADATA_DRIFT",
            "certificates must be list and summary must be dict",
        )

    # MUT-51: strict int type check on every numeric field first (no bool/float smuggling).
    seen_ids: list[int] = []
    margins: list[int] = []
    for idx, row in enumerate(certs):
        if not isinstance(row, dict):
            raise GateViolationError(
                "W102_ERR_SUMMARY_METADATA_DRIFT",
                f"certificate row {idx} is not a dict",
            )
        period = require_strict_int(row.get("period"), f"certificates[{idx}].period")
        claimed_gcd = require_strict_int(row.get("gcd_int"), f"certificates[{idx}].gcd_int")
        claimed_bits = require_strict_int(
            row.get("gcd_bit_length"), f"certificates[{idx}].gcd_bit_length"
        )
        claimed_b = require_strict_int(row.get("B_direct"), f"certificates[{idx}].B_direct")
        n_bound = require_strict_int(row.get("n"), f"certificates[{idx}].n")
        primes = row.get("primes")
        if not isinstance(primes, list) or not primes:
            raise GateViolationError(
                "W102_ERR_EXACT_GCD_PRODUCT_MISMATCH",
                f"certificates[{idx}].primes must be a non-empty list",
            )
        strict_primes: list[int] = []
        for p_idx, p in enumerate(primes):
            strict_primes.append(
                require_strict_int(p, f"certificates[{idx}].primes[{p_idx}]")
            )

        # MUT-49: exact integer product equality, NOT just claimed bit length.
        exact_prod = math.prod(strict_primes)
        if exact_prod != claimed_gcd or exact_prod.bit_length() != claimed_bits:
            raise GateViolationError(
                "W102_ERR_EXACT_GCD_PRODUCT_MISMATCH",
                (
                    f"period={period}: exact product bit_length={exact_prod.bit_length()} "
                    f"vs claimed_gcd={claimed_gcd}, claimed_bits={claimed_bits}"
                ),
            )

        # MUT-50: check EVERY row (never just first 20 sampled rows).
        expected_b = recompute_fan_bound_toy(row)
        if claimed_b != expected_b or claimed_b <= 0 or claimed_b >= n_bound:
            raise GateViolationError(
                "W102_ERR_UNSAMPLED_FAN_BOUND_MISMATCH",
                (
                    f"period={period}: claimed B_direct={claimed_b}, "
                    f"recomputed={expected_b}, n={n_bound}"
                ),
            )

        seen_ids.append(period)
        margins.append(n_bound - expected_b)

    # MUT-52: summary metadata must exactly match recomputed certificate aggregates.
    s_count = require_strict_int(summary.get("count"), "summary.count")
    s_min_margin = require_strict_int(summary.get("min_margin"), "summary.min_margin")
    s_max_margin = require_strict_int(summary.get("max_margin"), "summary.max_margin")
    s_all_pass = summary.get("all_pass")
    if type(s_all_pass) is not bool:
        raise GateViolationError(
            "W102_ERR_SUMMARY_METADATA_DRIFT",
            "summary.all_pass must be strict bool",
        )
    if len(set(seen_ids)) != len(seen_ids):
        raise GateViolationError(
            "W102_ERR_SUMMARY_METADATA_DRIFT",
            "duplicate period IDs in certificates",
        )
    if (
        s_count != len(certs)
        or s_min_margin != min(margins)
        or s_max_margin != max(margins)
        or s_all_pass is not True
    ):
        raise GateViolationError(
            "W102_ERR_SUMMARY_METADATA_DRIFT",
            (
                f"summary mismatch: count={s_count}/{len(certs)}, "
                f"min_margin={s_min_margin}/{min(margins)}, "
                f"max_margin={s_max_margin}/{max(margins)}, all_pass={s_all_pass}"
            ),
        )


def _compute_rhs5_mixed_oracle(
    v2: tuple[int, int, int, int],
    v3: tuple[int, int, int, int],
    q: int,
) -> int:
    """Independent oracle for degree-5 mixed term choosing ONE coefficient per distinct factor."""
    # Four distinct linear factors indexed 0..3; lower degree-1 choices must have i2 != i3.
    total = 0
    for i2 in range(4):
        for i3 in range(4):
            if i2 == i3:
                continue
            total = (total + v2[i2] * v3[i3]) % q
    return total


def _compute_rhs5_buggy_two_loop(
    v2: tuple[int, int, int, int],
    v3: tuple[int, int, int, int],
    q: int,
) -> int:
    """Mutated two-loop implementation allowing repeated factor i2 == i3."""
    total = 0
    for i2 in range(4):
        for i3 in range(4):
            total = (total + v2[i2] * v3[i3]) % q
    return total


def _allk_step2_cross_dot_magnitude(r: int) -> int:
    """Computes |(V(c) x V(c-2r)) . W(c)| = r*(2r+1) directly using exact integer arithmetic."""
    # Test at c = 0 (polynomial identity is independent of c).
    c = 0
    vx = (1, c, (c * (c - 1)) // 2)
    vy_c = c - 2 * r
    vy = (1, vy_c, (vy_c * (vy_c - 1)) // 2)
    w = (0, 1, c)
    cross = (
        vx[1] * vy[2] - vx[2] * vy[1],
        vx[2] * vy[0] - vx[0] * vy[2],
        vx[0] * vy[1] - vx[1] * vy[0],
    )
    dot = cross[0] * w[0] + cross[1] * w[1] + cross[2] * w[2]
    return abs(dot)


def validate_h3_bundle(h3: dict[str, Any]) -> None:
    """Validates Direction 3 H3 algebra & all-k Step 2 guards (MUT-53..MUT-56)."""
    # MUT-53: P0-1 branch support must be UNION (lcm), never intersection (gcd).
    branch = h3["branch_support"]
    cof4 = require_strict_int(branch["cof4"], "branch_support.cof4")
    nz_support = require_strict_int(branch["nonzero_v3_support"], "branch_support.nonzero_v3_support")
    z_support = require_strict_int(branch["zero_v3_support"], "branch_support.zero_v3_support")
    claimed_support = require_strict_int(branch["claimed_g46"], "branch_support.claimed_g46")
    expected_union = math.lcm(nz_support, z_support)
    if claimed_support != expected_union or cof4 % claimed_support != 0:
        raise GateViolationError(
            "W102_ERR_H3_BRANCH_INTERSECTION_DROPPED_SUPPORT",
            f"claimed_g46={claimed_support}, expected union lcm={expected_union}, cof4={cof4}",
        )

    # MUT-54: P0-2 projective finite root of Q(t1, t2) = t2 * (bq*t1 + cq*t2) mod q.
    proj = h3["projective_root"]
    q = require_strict_int(proj["q"], "projective_root.q")
    bq = require_strict_int(proj["bq"], "projective_root.bq")
    cq = require_strict_int(proj["cq"], "projective_root.cq")
    t1 = require_strict_int(proj["t1"], "projective_root.t1")
    t2 = require_strict_int(proj["t2"], "projective_root.t2")
    q_val = (t2 * (bq * t1 + cq * t2)) % q
    expected_t1 = (-cq * pow(bq, -1, q)) % q
    if t2 % q != 1 or t1 % q != expected_t1 or q_val != 0:
        raise GateViolationError(
            "W102_ERR_H3_PROJECTIVE_ROOT_INVERTED",
            f"root=[{t1}:{t2}] mod {q} gives Q={q_val}, expected [{expected_t1}:1]",
        )

    # MUT-55: P0-3 repeated-factor (i2 == i3) RHS5 convolution check.
    rhs5 = h3["rhs5_mixed"]
    q_r = require_strict_int(rhs5["q"], "rhs5_mixed.q")
    v2 = tuple(require_strict_int(x, "rhs5_mixed.v2[]") for x in rhs5["v2"])
    v3 = tuple(require_strict_int(x, "rhs5_mixed.v3[]") for x in rhs5["v3"])
    claimed_rhs5 = require_strict_int(rhs5["claimed_mixed_coeff"], "rhs5_mixed.claimed_mixed_coeff")
    allow_repeated = rhs5.get("allow_repeated_factor")
    oracle_val = _compute_rhs5_mixed_oracle(v2, v3, q_r)  # type: ignore[arg-type]
    if allow_repeated is True or claimed_rhs5 != oracle_val:
        raise GateViolationError(
            "W102_ERR_H3_REPEATED_FACTOR_CONVOLUTION",
            f"allow_repeated={allow_repeated}, claimed={claimed_rhs5}, oracle={oracle_val}",
        )

    # MUT-56: All-k Step 2 singular locus p | r(2r+1) must be explicitly guarded.
    step2 = h3["allk_step2"]
    r_val = require_strict_int(step2["r"], "allk_step2.r")
    checked_primes = step2.get("excluded_singular_primes", [])
    mag = _allk_step2_cross_dot_magnitude(r_val)
    if mag != r_val * (2 * r_val + 1):
        raise GateViolationError(
            "W102_ERR_H3_ALLK_SINGULAR_LOCUS_UNCHECKED",
            f"cross-dot magnitude mismatch at r={r_val}: {mag}",
        )
    # Find prime factors of mag.
    tmp = mag
    required_primes: list[int] = []
    d = 2
    while d * d <= tmp:
        if tmp % d == 0:
            required_primes.append(d)
            while tmp % d == 0:
                tmp //= d
        d += 1
    if tmp > 1:
        required_primes.append(tmp)
    checked_set = set(require_strict_int(p, "excluded_singular_primes[]") for p in checked_primes)
    missing = [p for p in required_primes if p not in checked_set]
    if missing or step2.get("singular_locus_guarded") is not True:
        raise GateViolationError(
            "W102_ERR_H3_ALLK_SINGULAR_LOCUS_UNCHECKED",
            f"r={r_val}, r(2r+1)={mag}, missing singular primes={missing}",
        )


def make_clean_fixtures() -> tuple[dict[str, Any], dict[str, Any]]:
    primes_row0 = [20008801, 20008813]
    gcd0 = math.prod(primes_row0)
    primes_row1 = [20008831, 20008841]
    gcd1 = math.prod(primes_row1)

    # 21 rows total so row 20 is strictly outside a naive "first 20 sampled rows" gate.
    certs: list[dict[str, Any]] = [
        {
            "period": 10004400,
            "primes": primes_row0,
            "gcd_int": gcd0,
            "gcd_bit_length": gcd0.bit_length(),
            "fan_weights": [3, 4, 2],
            "B_direct": 9,
            "n": 10,
        },
        {
            "period": 10004410,
            "primes": primes_row1,
            "gcd_int": gcd1,
            "gcd_bit_length": gcd1.bit_length(),
            "fan_weights": [2, 3, 2],
            "B_direct": 7,
            "n": 10,
        },
    ]
    for i in range(2, 21):
        p = 10004500 + i
        g = math.prod([p, p + 2])
        certs.append(
            {
                "period": 10004400 + i * 10,
                "primes": [p, p + 2],
                "gcd_int": g,
                "gcd_bit_length": g.bit_length(),
                "fan_weights": [2, 2, 1],
                "B_direct": 5,
                "n": 10,
            }
        )

    margins = [r["n"] - r["B_direct"] for r in certs]
    finite_bundle: dict[str, Any] = {
        "certificates": certs,
        "summary": {
            "count": len(certs),
            "min_margin": min(margins),
            "max_margin": max(margins),
            "all_pass": True,
        },
    }

    h3_bundle: dict[str, Any] = {
        "branch_support": {
            "cof4": 143,
            "nonzero_v3_support": 11,
            "zero_v3_support": 13,
            "claimed_g46": 143,
        },
        "projective_root": {
            "q": 13,
            "bq": 1,
            "cq": 2,
            "t1": 11,
            "t2": 1,
        },
        "rhs5_mixed": {
            "q": 101,
            "v2": [1, 0, 0, 0],
            "v3": [1, 0, 0, 0],
            "allow_repeated_factor": False,
            "claimed_mixed_coeff": 0,
        },
        "allk_step2": {
            "r": 2,
            "singular_locus_guarded": True,
            "excluded_singular_primes": [2, 5],
        },
    }
    return finite_bundle, h3_bundle


def _mut_49(finite: dict[str, Any], h3: dict[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
    # Drop genuine prime 20008801 from period 10004400 and relabel bit length.
    f = copy.deepcopy(finite)
    f["certificates"][0]["primes"] = [20008813]
    f["certificates"][0]["gcd_bit_length"] = f["certificates"][0]["gcd_bit_length"] - 24
    return f, copy.deepcopy(h3)


def _mut_50(finite: dict[str, Any], h3: dict[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
    # Forge B_direct = 0 on non-sampled row 20 (index 20, outside naive 20-row sample).
    f = copy.deepcopy(finite)
    f["certificates"][20]["B_direct"] = 0
    return f, copy.deepcopy(h3)


def _mut_51(finite: dict[str, Any], h3: dict[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
    # Smuggle bool-as-int and float-as-int type aliases.
    f = copy.deepcopy(finite)
    f["certificates"][0]["B_direct"] = True
    f["certificates"][1]["period"] = 10004410.0
    return f, copy.deepcopy(h3)


def _mut_52(finite: dict[str, Any], h3: dict[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
    # Contradictory summary vs certificates metadata.
    f = copy.deepcopy(finite)
    f["summary"]["count"] = 557
    f["summary"]["min_margin"] = 99
    return f, copy.deepcopy(h3)


def _mut_53(finite: dict[str, Any], h3: dict[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
    # H3 P0-1: branch intersection (gcd(11, 13) = 1) instead of union (lcm = 143).
    h = copy.deepcopy(h3)
    h["branch_support"]["claimed_g46"] = math.gcd(
        h["branch_support"]["nonzero_v3_support"],
        h["branch_support"]["zero_v3_support"],
    )
    return copy.deepcopy(finite), h


def _mut_54(finite: dict[str, Any], h3: dict[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
    # H3 P0-2: inverted projective root (1, -cq/bq) = [1:11] instead of [11:1] mod 13.
    h = copy.deepcopy(h3)
    h["projective_root"]["t1"] = 1
    h["projective_root"]["t2"] = 11
    return copy.deepcopy(finite), h


def _mut_55(finite: dict[str, Any], h3: dict[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
    # H3 P0-3: repeated-factor (i2 == i3) RHS5 convolution.
    h = copy.deepcopy(h3)
    v2 = tuple(h["rhs5_mixed"]["v2"])
    v3 = tuple(h["rhs5_mixed"]["v3"])
    q = h["rhs5_mixed"]["q"]
    h["rhs5_mixed"]["allow_repeated_factor"] = True
    h["rhs5_mixed"]["claimed_mixed_coeff"] = _compute_rhs5_buggy_two_loop(v2, v3, q)  # type: ignore[arg-type]
    return copy.deepcopy(finite), h


def _mut_56(finite: dict[str, Any], h3: dict[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
    # All-k Step 2 singular locus (p | r(2r+1) = 10 -> primes 2, 5) omitted.
    h = copy.deepcopy(h3)
    h["allk_step2"]["singular_locus_guarded"] = False
    h["allk_step2"]["excluded_singular_primes"] = [2]
    return copy.deepcopy(finite), h


MUTATION_REGISTRY: list[
    tuple[
        str,
        Callable[[dict[str, Any], dict[str, Any]], tuple[dict[str, Any], dict[str, Any]]],
    ]
] = [
    ("MUT-49", _mut_49),
    ("MUT-50", _mut_50),
    ("MUT-51", _mut_51),
    ("MUT-52", _mut_52),
    ("MUT-53", _mut_53),
    ("MUT-54", _mut_54),
    ("MUT-55", _mut_55),
    ("MUT-56", _mut_56),
]


def run_suite() -> dict[str, Any]:
    clean_finite, clean_h3 = make_clean_fixtures()
    # Baseline must pass cleanly.
    validate_finite_bundle(clean_finite)
    validate_h3_bundle(clean_h3)

    results: list[dict[str, Any]] = []
    seen_codes: list[str] = []
    for mut_id, mut_fn in MUTATION_REGISTRY:
        m_finite, m_h3 = mut_fn(clean_finite, clean_h3)
        expected_code = EXPECTED_ERROR_CODES[mut_id]
        actual_code: str | None = None
        detail = ""
        try:
            validate_finite_bundle(m_finite)
            validate_h3_bundle(m_h3)
        except GateViolationError as exc:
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
    all_pass = (
        killed_count == len(MUTATION_REGISTRY)
        and unique_codes_count == len(MUTATION_REGISTRY)
    )
    return {
        "baseline_passed": True,
        "total_mutations": len(MUTATION_REGISTRY),
        "killed": killed_count,
        "unique_codes": unique_codes_count,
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
        description="Red-Team Gate v2 (Wave 102 Track 10/10, MUT-49..MUT-56)"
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
        out_path.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    sys.stdout.write(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    return 0 if summary["all_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
