#!/usr/bin/env python3
"""Hardened Immutable Pin Gate v2.1 (pure-integer, zero float literals, python3 -B -O safe).

Addresses all W29-C4 P0, P1, and P2 bypass findings:
  - P0: CLI main() fails closed on semantic validation (accepts --policy <policy.json>
        or auto-validates every .json in the manifest; never returns PASS on hash-only check).
  - P0: scan_python_ast rejects banned calls/imports (exec, eval, compile, __import__,
        importlib, getattr, setattr, globals, locals, float, complex, Decimal),
        rejects ast.Div (requires ast.FloorDiv), and flags constant-true/unconditional
        ast.Raise stubs (top-level `if True:`/`if 1:` and single-statement raise function bodies).
  - P0: Binds producer AST integer constants SCALE_S and DMAX (if declared) to JSON
        scale_S and every row's dmax_declared / dmax_used.
  - P1: Makes summary.pass_only_sum_delta_S mandatory and cross-checks summary.pass_count
        and summary.row_count when present.
  - P1: Requires top-level moment_weight_type and validates top-level family_label against
        FAMILY_TO_MOMENT_WEIGHT, forbidding mixed-family files.
  - P1: Requires expected_row_anchors_by_file by default (explicit allow_unanchored=True
        opt-in required to skip).
  - P2: Enforces schema_version == 2, exact pure-integer primality of q, and strict key
        allowlists rejecting unexpected extra keys (including numeric/scientific-notation tokens).
"""

from __future__ import annotations

import ast
import hashlib
import json
import re
import sys
from pathlib import Path, PurePosixPath
from typing import Any, Mapping, Sequence

SCALE_S: int = 10 ** 24
SCHEMA_VERSION: int = 2
MAX_CONST_POW_EXP: int = 256

ALLOWED_KERNEL_TYPES = frozenset({
    "row_support_B0B1",
    "row_support_C1C2",
    "dft_ball_verified",
})
FORBIDDEN_KERNEL_TYPES = frozenset({
    "h57_gcd_flawed",
})

ALLOWED_PRIOR_CAP_MODELS = frozenset({
    "model_b_restored",
    "support_aware_lp",
    "exact_bbmst_profile",
})
FORBIDDEN_PRIOR_CAP_MODELS = frozenset({
    "dp1_unproved",
})

ALLOWED_MOMENT_WEIGHT_TYPES = frozenset({
    "raw_occupancy",
    "q_1_minus_v_I",
    "w_p",
})

FAMILY_TO_MOMENT_WEIGHT = {
    "raw_occupancy": "raw_occupancy",
    "q_1_minus_v_I": "q_1_minus_v_I",
    "I_p": "q_1_minus_v_I",
    "w_p": "w_p",
}

BANNED_CALL_NAMES = frozenset({
    "exec",
    "eval",
    "compile",
    "__import__",
    "importlib",
    "getattr",
    "setattr",
    "globals",
    "locals",
    "float",
    "complex",
    "Decimal",
})

BANNED_IMPORT_ROOTS = frozenset({
    "importlib",
})

ALLOWED_TOP_LEVEL_KEYS = frozenset({
    "schema_version",
    "scale_S",
    "moment_weight_type",
    "family_label",
    "rows",
    "summary",
})

ALLOWED_ROW_KEYS = frozenset({
    "q",
    "kernel_type",
    "prior_cap_model",
    "moment_weight_type",
    "family_label",
    "dmax_declared",
    "dmax_used",
    "old_S",
    "new_S",
    "delta_S",
    "status",
})

ALLOWED_SUMMARY_KEYS = frozenset({
    "sum_delta_S",
    "pass_only_sum_delta_S",
    "pass_count",
    "row_count",
})

BOUND_CONST_NAMES = frozenset({"SCALE_S", "DMAX"})

_SMALL_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)
_SCI_OR_NUM_TOKEN_RE = re.compile(r"(?:[0-9]+[eE][+-]?[0-9]+|[0-9]+\.[0-9]+)")


class GateRejection(ValueError):
    """Raised on any integrity, schema, AST, provenance, or arithmetic violation."""


def require(cond: bool, msg: str) -> None:
    """Explicit python3 -O safe check (never uses bare assert)."""
    if not cond:
        raise GateRejection(msg)


def sha256_hex(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def is_prime(n: int) -> bool:
    """Pure-integer deterministic Miller-Rabin primality test (for all n < 3.31e24)."""
    if n < 2:
        return False
    for p in _SMALL_PRIMES:
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    for a in _SMALL_PRIMES:
        if a >= n:
            break
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def parse_canonical_int(value: Any, label: str) -> int:
    """Accept only int (excluding bool) or canonical ASCII base-10 string representations."""
    if isinstance(value, bool):
        raise GateRejection(f"{label}: bool is not a valid integer: {value!r}")
    if type(value) is int:
        return value
    if type(value) is str:
        if re.fullmatch(r"0|-?[1-9][0-9]*", value) is None:
            raise GateRejection(f"{label}: non-canonical integer string: {value!r}")
        return int(value, 10)
    raise GateRejection(f"{label}: expected canonical integer, got {type(value).__name__}")


def _check_allowed_keys(obj: Mapping[str, Any], allowed: frozenset[str], label: str) -> None:
    """Enforce strict key allowlist and flag unexpected numeric/sci-notation values."""
    extra = sorted(set(obj.keys()) - allowed)
    if extra:
        flagged = []
        for k in extra:
            v = obj[k]
            if isinstance(v, (int, float)) or (isinstance(v, str) and _SCI_OR_NUM_TOKEN_RE.search(v)):
                flagged.append(f"{k}(numeric/sci)")
            else:
                flagged.append(k)
        raise GateRejection(f"{label}: unexpected extra key(s) forbidden: {flagged}")


def strict_json_loads(raw: bytes, *, source_name: str = "<json>") -> Any:
    """Parse UTF-8 JSON rejecting duplicate keys, floats, and non-finite constants."""
    def object_pairs_hook(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                raise GateRejection(f"{source_name}: duplicate JSON key {k!r}")
            out[k] = v
        return out

    def reject_float(tok: str) -> None:
        require(False, f"{source_name}: float literal forbidden in JSON: {tok!r}")

    def reject_constant(tok: str) -> None:
        require(False, f"{source_name}: non-finite JSON constant forbidden: {tok!r}")

    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise GateRejection(f"{source_name}: invalid UTF-8: {exc}") from exc

    try:
        return json.loads(
            text,
            object_pairs_hook=object_pairs_hook,
            parse_float=reject_float,
            parse_constant=reject_constant,
        )
    except json.JSONDecodeError as exc:
        raise GateRejection(f"{source_name}: invalid JSON: {exc}") from exc


def parse_manifest(data: bytes) -> dict[str, str]:
    """Parse SHA256SUMS.txt strictly with path confinement and duplicate rejection."""
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise GateRejection(f"manifest: invalid UTF-8: {exc}") from exc

    entries: dict[str, str] = {}
    for lineno, line in enumerate(text.splitlines(), start=1):
        if line == "":
            continue
        m = re.fullmatch(r"([0-9a-f]{64})  ([^\x00\r\n]+)", line)
        if m is None:
            raise GateRejection(f"manifest line {lineno}: invalid format: {line!r}")
        digest, name = m.groups()
        posix = PurePosixPath(name)
        if (
            posix.is_absolute()
            or ".." in posix.parts
            or str(posix) != name
            or "\\" in name
            or name == "SHA256SUMS.txt"
            or name in entries
        ):
            raise GateRejection(f"manifest line {lineno}: unsafe or duplicate path: {name!r}")
        entries[name] = digest

    if not entries:
        raise GateRejection("manifest: empty manifest")
    return entries


def _is_const_truthy(node: ast.AST) -> bool:
    """Return True if AST expression is statically constant-true."""
    if isinstance(node, ast.Constant):
        return bool(node.value)
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.Not):
        if isinstance(node.operand, ast.Constant):
            return not bool(node.operand.value)
    return False


def _eval_int_const_expr(node: ast.AST) -> int | None:
    """Safely evaluate a pure-integer constant AST expression (returns None if non-constant)."""
    if isinstance(node, ast.Constant):
        if type(node.value) is int:
            return node.value
        return None
    if isinstance(node, ast.UnaryOp):
        val = _eval_int_const_expr(node.operand)
        if val is None:
            return None
        if isinstance(node.op, ast.UAdd):
            return val
        if isinstance(node.op, ast.USub):
            return -val
        return None
    if isinstance(node, ast.BinOp):
        left = _eval_int_const_expr(node.left)
        right = _eval_int_const_expr(node.right)
        if left is None or right is None:
            return None
        if isinstance(node.op, ast.Add):
            return left + right
        if isinstance(node.op, ast.Sub):
            return left - right
        if isinstance(node.op, ast.Mult):
            return left * right
        if isinstance(node.op, ast.FloorDiv) and right != 0:
            return left // right
        if isinstance(node.op, ast.Pow) and 0 <= right <= MAX_CONST_POW_EXP:
            return left ** right
    return None


def _contains_raise(stmts: Sequence[ast.stmt]) -> bool:
    return any(isinstance(s, ast.Raise) for s in stmts)


def _strip_leading_docstring(body: Sequence[ast.stmt]) -> Sequence[ast.stmt]:
    if (
        body
        and isinstance(body[0], ast.Expr)
        and isinstance(body[0].value, ast.Constant)
        and isinstance(body[0].value.value, str)
    ):
        return body[1:]
    return body


def scan_python_ast(
    source_bytes: bytes,
    *,
    filename: str,
    allow_top_level_raise: bool = False,
    required_functions: Sequence[str] = (),
) -> dict[str, int]:
    """AST hygiene scan returning bound top-level integer constants (SCALE_S, DMAX).

    Rejects:
      - UTF-8 / SyntaxError
      - float / complex literals
      - bare assert statements
      - ast.Div (true division; require ast.FloorDiv)
      - banned calls/imports (exec, eval, compile, __import__, importlib, getattr,
        setattr, globals, locals, float, complex, Decimal)
      - top-level unconditional raise and constant-true `if True:`/`if 1:` raise stubs
      - single-statement raise function bodies
    """
    try:
        text = source_bytes.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise GateRejection(f"{filename}: invalid UTF-8: {exc}") from exc

    try:
        tree = ast.parse(text, filename=filename)
    except SyntaxError as exc:
        raise GateRejection(f"{filename}: Python syntax error: {exc}") from exc

    if not allow_top_level_raise:
        for stmt in tree.body:
            if isinstance(stmt, ast.Raise):
                raise GateRejection(
                    f"{filename}:{stmt.lineno}: top-level unconditional raise stub detected"
                )
            if isinstance(stmt, ast.If) and _is_const_truthy(stmt.test) and _contains_raise(stmt.body):
                raise GateRejection(
                    f"{filename}:{stmt.lineno}: top-level constant-true raise stub detected"
                )
            if isinstance(stmt, ast.While) and _is_const_truthy(stmt.test) and _contains_raise(stmt.body):
                raise GateRejection(
                    f"{filename}:{stmt.lineno}: top-level constant-true raise loop stub detected"
                )

    bound_constants: dict[str, int] = {}
    for stmt in tree.body:
        if isinstance(stmt, ast.Assign):
            val = _eval_int_const_expr(stmt.value)
            if val is not None:
                for target in stmt.targets:
                    if isinstance(target, ast.Name) and target.id in BOUND_CONST_NAMES:
                        if target.id in bound_constants and bound_constants[target.id] != val:
                            raise GateRejection(
                                f"{filename}:{stmt.lineno}: conflicting declarations for {target.id}"
                            )
                        bound_constants[target.id] = val
        elif isinstance(stmt, ast.AnnAssign) and stmt.value is not None:
            if isinstance(stmt.target, ast.Name) and stmt.target.id in BOUND_CONST_NAMES:
                val = _eval_int_const_expr(stmt.value)
                if val is not None:
                    name = stmt.target.id
                    if name in bound_constants and bound_constants[name] != val:
                        raise GateRejection(
                            f"{filename}:{stmt.lineno}: conflicting declarations for {name}"
                        )
                    bound_constants[name] = val

    defined_funcs: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            defined_funcs.add(node.name)
            effective_body = _strip_leading_docstring(node.body)
            if len(effective_body) == 1 and isinstance(effective_body[0], ast.Raise):
                raise GateRejection(
                    f"{filename}:{effective_body[0].lineno}: function {node.name!r} is a single-statement raise stub"
                )
            for s in effective_body:
                if isinstance(s, ast.If) and _is_const_truthy(s.test) and _contains_raise(s.body):
                    raise GateRejection(
                        f"{filename}:{s.lineno}: function {node.name!r} contains constant-true raise stub"
                    )
        if isinstance(node, ast.Assert):
            raise GateRejection(
                f"{filename}:{node.lineno}: bare assert statement forbidden (unsafe under python3 -O)"
            )
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div):
            raise GateRejection(
                f"{filename}:{node.lineno}: true division '/' forbidden; use floor division '//'"
            )
        if isinstance(node, ast.Constant):
            if isinstance(node.value, float):
                raise GateRejection(
                    f"{filename}:{node.lineno}: float literal forbidden: {node.value!r}"
                )
            if isinstance(node.value, complex):
                raise GateRejection(
                    f"{filename}:{node.lineno}: complex literal forbidden: {node.value!r}"
                )
        if isinstance(node, ast.Import):
            for alias in node.names:
                root = alias.name.split(".", 1)[0]
                if root in BANNED_IMPORT_ROOTS or alias.name in BANNED_CALL_NAMES:
                    raise GateRejection(
                        f"{filename}:{node.lineno}: banned import {alias.name!r}"
                    )
        if isinstance(node, ast.ImportFrom):
            if node.module is not None:
                root = node.module.split(".", 1)[0]
                if root in BANNED_IMPORT_ROOTS:
                    raise GateRejection(
                        f"{filename}:{node.lineno}: banned import from {node.module!r}"
                    )
            for alias in node.names:
                if alias.name in BANNED_CALL_NAMES:
                    raise GateRejection(
                        f"{filename}:{node.lineno}: banned imported symbol {alias.name!r}"
                    )
        if isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id in BANNED_CALL_NAMES:
                raise GateRejection(
                    f"{filename}:{node.lineno}: banned call {node.func.id!r}"
                )
            if isinstance(node.func, ast.Attribute):
                is_re_compile = (
                    node.func.attr == "compile"
                    and isinstance(node.func.value, ast.Name)
                    and node.func.value.id == "re"
                )
                if node.func.attr in BANNED_CALL_NAMES and not is_re_compile:
                    raise GateRejection(
                        f"{filename}:{node.lineno}: banned attribute call {node.func.attr!r}"
                    )
                if isinstance(node.func.value, ast.Name) and node.func.value.id in BANNED_IMPORT_ROOTS:
                    raise GateRejection(
                        f"{filename}:{node.lineno}: banned module call {node.func.value.id}.{node.func.attr}"
                    )

    for fn in required_functions:
        if fn not in defined_funcs:
            raise GateRejection(f"{filename}: missing required producer function {fn!r}")

    return bound_constants


def validate_v2_result_json(
    doc: Any,
    *,
    source_name: str,
    expected_scale_S: int = SCALE_S,
    expected_moment_weight_type: str | None = None,
    expected_qs: Sequence[int] | None = None,
    expected_row_anchors: Mapping[int, Mapping[str, int]] | None = None,
    producer_scale_S: int | None = None,
    producer_dmax: int | None = None,
) -> dict[str, Any]:
    """Validate v2.1 schema provenance metadata and exact pure-integer row arithmetic."""
    require(isinstance(doc, dict), f"{source_name}: top-level JSON must be an object")
    _check_allowed_keys(doc, ALLOWED_TOP_LEVEL_KEYS, source_name)

    schema_version = parse_canonical_int(doc.get("schema_version"), f"{source_name}.schema_version")
    require(
        schema_version == SCHEMA_VERSION,
        f"{source_name}: schema_version must be {SCHEMA_VERSION}, got {schema_version}",
    )

    scale_S = parse_canonical_int(doc.get("scale_S"), f"{source_name}.scale_S")
    require(
        scale_S == expected_scale_S and scale_S > 0,
        f"{source_name}: scale_S mismatch: got {scale_S}, expected {expected_scale_S}",
    )
    if producer_scale_S is not None:
        require(
            scale_S == producer_scale_S,
            f"{source_name}: scale_S ({scale_S}) != producer AST SCALE_S ({producer_scale_S})",
        )

    rows = doc.get("rows")
    require(isinstance(rows, list) and len(rows) > 0, f"{source_name}: rows must be a non-empty list")

    # P1: Require top-level moment_weight_type and validate top-level family_label
    doc_moment = doc.get("moment_weight_type")
    require(
        isinstance(doc_moment, str) and doc_moment != "",
        f"{source_name}: top-level moment_weight_type is required",
    )
    require(
        doc_moment in ALLOWED_MOMENT_WEIGHT_TYPES,
        f"{source_name}: invalid top-level moment_weight_type: {doc_moment!r}",
    )
    if expected_moment_weight_type is not None:
        require(
            doc_moment == expected_moment_weight_type,
            f"{source_name}: moment_weight_type {doc_moment!r} != expected {expected_moment_weight_type!r}",
        )

    top_family_label = doc.get("family_label")
    if top_family_label is not None:
        require(
            isinstance(top_family_label, str) and top_family_label in FAMILY_TO_MOMENT_WEIGHT,
            f"{source_name}: unknown top-level family_label {top_family_label!r}",
        )
        require(
            FAMILY_TO_MOMENT_WEIGHT[top_family_label] == doc_moment,
            f"{source_name}: top-level family_label {top_family_label!r} requires moment_weight_type "
            f"{FAMILY_TO_MOMENT_WEIGHT[top_family_label]!r}, got {doc_moment!r}",
        )

    effective_expected_moment = doc_moment

    seen_qs: set[int] = set()
    sum_delta_S = 0
    pass_only_sum_delta_S = 0
    pass_count = 0

    for idx, row in enumerate(rows):
        prefix = f"{source_name}.rows[{idx}]"
        require(isinstance(row, dict), f"{prefix}: row must be an object")
        _check_allowed_keys(row, ALLOWED_ROW_KEYS, prefix)

        q = parse_canonical_int(row.get("q"), f"{prefix}.q")
        require(q > 1, f"{prefix}.q: must be a prime > 1, got {q}")
        require(is_prime(q), f"{prefix}.q: {q} is composite, not prime")
        require(q not in seen_qs, f"{prefix}.q: duplicate prime q={q}")
        seen_qs.add(q)

        # 1. kernel_type check
        kernel = row.get("kernel_type")
        require(isinstance(kernel, str) and kernel != "", f"{prefix}: missing kernel_type")
        if kernel in FORBIDDEN_KERNEL_TYPES:
            raise GateRejection(f"{prefix}: forbidden kernel_type {kernel!r}")
        require(
            kernel in ALLOWED_KERNEL_TYPES,
            f"{prefix}: disallowed kernel_type {kernel!r}; allowed={sorted(ALLOWED_KERNEL_TYPES)}",
        )

        # 2. prior_cap_model check
        prior_cap = row.get("prior_cap_model")
        require(isinstance(prior_cap, str) and prior_cap != "", f"{prefix}: missing prior_cap_model")
        if prior_cap in FORBIDDEN_PRIOR_CAP_MODELS:
            raise GateRejection(f"{prefix}: forbidden prior_cap_model {prior_cap!r}")
        require(
            prior_cap in ALLOWED_PRIOR_CAP_MODELS,
            f"{prefix}: disallowed prior_cap_model {prior_cap!r}; allowed={sorted(ALLOWED_PRIOR_CAP_MODELS)}",
        )

        # 3. moment_weight_type strict separation check
        mw = row.get("moment_weight_type")
        require(isinstance(mw, str) and mw != "", f"{prefix}: missing moment_weight_type")
        require(
            mw in ALLOWED_MOMENT_WEIGHT_TYPES,
            f"{prefix}: invalid moment_weight_type {mw!r}; allowed={sorted(ALLOWED_MOMENT_WEIGHT_TYPES)}",
        )
        require(
            mw == effective_expected_moment,
            f"{prefix}: moment_weight_type {mw!r} conflicts with declared {effective_expected_moment!r}",
        )
        family_label = row.get("family_label")
        if family_label is not None:
            require(
                isinstance(family_label, str) and family_label in FAMILY_TO_MOMENT_WEIGHT,
                f"{prefix}: unknown family_label {family_label!r}",
            )
            require(
                FAMILY_TO_MOMENT_WEIGHT[family_label] == mw,
                f"{prefix}: family_label {family_label!r} requires moment_weight_type "
                f"{FAMILY_TO_MOMENT_WEIGHT[family_label]!r}, got {mw!r}",
            )
            if top_family_label is not None:
                require(
                    family_label == top_family_label,
                    f"{prefix}: row family_label {family_label!r} conflicts with top-level {top_family_label!r}",
                )

        # 4. dmax_declared == dmax_used (and producer AST DMAX if declared)
        dmax_declared = parse_canonical_int(row.get("dmax_declared"), f"{prefix}.dmax_declared")
        dmax_used = parse_canonical_int(row.get("dmax_used"), f"{prefix}.dmax_used")
        require(dmax_declared > 0, f"{prefix}.dmax_declared: must be positive")
        require(
            dmax_declared == dmax_used,
            f"{prefix}: dmax_declared ({dmax_declared}) != dmax_used ({dmax_used})",
        )
        if producer_dmax is not None:
            require(
                dmax_declared == producer_dmax,
                f"{prefix}: dmax_declared ({dmax_declared}) != producer AST DMAX ({producer_dmax})",
            )

        # 5. Exact pure-integer row arithmetic
        old_S = parse_canonical_int(row.get("old_S"), f"{prefix}.old_S")
        new_S = parse_canonical_int(row.get("new_S"), f"{prefix}.new_S")
        delta_S = parse_canonical_int(row.get("delta_S"), f"{prefix}.delta_S")
        require(old_S >= 0 and new_S >= 0, f"{prefix}: negative bound value")
        require(
            new_S - old_S == delta_S,
            f"{prefix}: row arithmetic mismatch: new_S ({new_S}) - old_S ({old_S}) != delta_S ({delta_S})",
        )

        status = row.get("status")
        expected_status = "PASS" if delta_S < 0 else "NO-GO"
        require(
            status == expected_status,
            f"{prefix}: status {status!r} != expected {expected_status!r} for delta_S={delta_S}",
        )

        # 6. Independent anchor binding against compensating +/- delta swaps
        if expected_row_anchors is not None:
            require(q in expected_row_anchors, f"{prefix}: unexpected q={q} not in anchor map")
            anchor = expected_row_anchors[q]
            for field in ("old_S", "new_S", "delta_S"):
                if field in anchor:
                    actual_val = {"old_S": old_S, "new_S": new_S, "delta_S": delta_S}[field]
                    require(
                        actual_val == anchor[field],
                        f"{prefix}.{field}: anchor mismatch ({actual_val} != {anchor[field]})",
                    )

        sum_delta_S += delta_S
        if status == "PASS":
            pass_only_sum_delta_S += delta_S
            pass_count += 1

    if expected_qs is not None:
        exp_set = set(expected_qs)
        require(
            seen_qs == exp_set,
            f"{source_name}: q coverage mismatch: missing={sorted(exp_set - seen_qs)}, extra={sorted(seen_qs - exp_set)}",
        )

    summary = doc.get("summary")
    require(isinstance(summary, dict), f"{source_name}: missing summary object")
    _check_allowed_keys(summary, ALLOWED_SUMMARY_KEYS, f"{source_name}.summary")

    claimed_total_delta = parse_canonical_int(
        summary.get("sum_delta_S"), f"{source_name}.summary.sum_delta_S"
    )
    require(
        claimed_total_delta == sum_delta_S,
        f"{source_name}.summary.sum_delta_S ({claimed_total_delta}) != recomputed row sum ({sum_delta_S})",
    )

    # P1: summary.pass_only_sum_delta_S is mandatory
    require(
        "pass_only_sum_delta_S" in summary,
        f"{source_name}.summary.pass_only_sum_delta_S is required",
    )
    claimed_pass_delta = parse_canonical_int(
        summary["pass_only_sum_delta_S"], f"{source_name}.summary.pass_only_sum_delta_S"
    )
    require(
        claimed_pass_delta == pass_only_sum_delta_S,
        f"{source_name}.summary.pass_only_sum_delta_S ({claimed_pass_delta}) "
        f"!= recomputed pass-only sum ({pass_only_sum_delta_S})",
    )

    # P1: cross-check summary.pass_count and summary.row_count when present
    if "pass_count" in summary:
        claimed_pass_count = parse_canonical_int(
            summary["pass_count"], f"{source_name}.summary.pass_count"
        )
        require(
            claimed_pass_count == pass_count,
            f"{source_name}.summary.pass_count ({claimed_pass_count}) != recomputed ({pass_count})",
        )
    if "row_count" in summary:
        claimed_row_count = parse_canonical_int(
            summary["row_count"], f"{source_name}.summary.row_count"
        )
        require(
            claimed_row_count == len(rows),
            f"{source_name}.summary.row_count ({claimed_row_count}) != recomputed ({len(rows)})",
        )

    return {
        "row_count": len(rows),
        "pass_count": pass_count,
        "sum_delta_S": sum_delta_S,
        "pass_only_sum_delta_S": pass_only_sum_delta_S,
    }


def verify_bundle_v2_1(
    root: Path,
    *,
    expected_manifest_pin: str,
    required_files: Sequence[str] = (),
    required_producer_functions: Mapping[str, Sequence[str]] | None = None,
    result_jsons: Sequence[str] = (),
    expected_moment_weight_types: Mapping[str, str] | None = None,
    expected_qs_by_file: Mapping[str, Sequence[int]] | None = None,
    expected_row_anchors_by_file: Mapping[str, Mapping[int, Mapping[str, int]]] | None = None,
    allow_unanchored: bool = False,
) -> dict[str, Any]:
    """Full Hardened Immutable Pin Gate v2.1 verification."""
    require(not root.is_symlink(), f"{root}: bundle root must not be a symlink")
    require(root.is_dir(), f"{root}: bundle root is not a directory")

    manifest_path = root.joinpath("SHA256SUMS.txt")
    require(not manifest_path.is_symlink(), "manifest: SHA256SUMS.txt must not be a symlink")
    require(manifest_path.is_file(), "manifest: SHA256SUMS.txt missing")

    manifest_raw = manifest_path.read_bytes()
    actual_pin = sha256_hex(manifest_raw)
    require(
        actual_pin == expected_manifest_pin,
        f"manifest: SHA-256 mismatch (actual {actual_pin} != pinned {expected_manifest_pin})",
    )

    manifest = parse_manifest(manifest_raw)

    # Check exact inventory and reject any symlink anywhere inside root
    on_disk: set[str] = set()
    for p in root.rglob("*"):
        require(not p.is_symlink(), f"symlink forbidden inside bundle: {p}")
        if p.is_file():
            on_disk.add(p.relative_to(root).as_posix())

    expected_inventory = set(manifest.keys()) | {"SHA256SUMS.txt"}
    require(
        on_disk == expected_inventory,
        f"inventory mismatch: diff={sorted(on_disk ^ expected_inventory)}",
    )

    # Check required dependency inventory
    for req in required_files:
        require(req in manifest, f"required dependency missing from manifest: {req!r}")

    # Verify every file checksum + strict JSON / Python AST hygiene + collect bound AST constants
    json_docs: dict[str, Any] = {}
    producer_scale_S: int | None = None
    producer_dmax: int | None = None

    for rel_name, expected_digest in manifest.items():
        fpath = root.joinpath(rel_name)
        require(fpath.is_file(), f"missing file: {rel_name}")
        raw = fpath.read_bytes()
        require(
            sha256_hex(raw) == expected_digest,
            f"checksum mismatch: {rel_name}",
        )
        if fpath.suffix == ".json":
            json_docs[rel_name] = strict_json_loads(raw, source_name=rel_name)
        elif fpath.suffix == ".py":
            req_fns = (
                required_producer_functions.get(rel_name, ())
                if required_producer_functions is not None
                else ()
            )
            consts = scan_python_ast(raw, filename=rel_name, required_functions=req_fns)
            if "SCALE_S" in consts:
                if producer_scale_S is not None and producer_scale_S != consts["SCALE_S"]:
                    raise GateRejection(
                        f"{rel_name}: conflicting SCALE_S across producers "
                        f"({consts['SCALE_S']} != {producer_scale_S})"
                    )
                producer_scale_S = consts["SCALE_S"]
            if "DMAX" in consts:
                if producer_dmax is not None and producer_dmax != consts["DMAX"]:
                    raise GateRejection(
                        f"{rel_name}: conflicting DMAX across producers "
                        f"({consts['DMAX']} != {producer_dmax})"
                    )
                producer_dmax = consts["DMAX"]

    effective_result_jsons = tuple(result_jsons)
    if not effective_result_jsons:
        # Fail closed: auto-validate every JSON file if none explicitly listed
        effective_result_jsons = tuple(sorted(json_docs.keys()))

    # P1: Require expected_row_anchors_by_file by default unless explicitly opted out
    if effective_result_jsons and not allow_unanchored:
        require(
            expected_row_anchors_by_file is not None,
            "expected_row_anchors_by_file is required unless allow_unanchored=True",
        )
        for rname in effective_result_jsons:
            require(
                rname in expected_row_anchors_by_file,
                f"missing expected_row_anchors for result JSON: {rname!r}",
            )

    # Validate result JSON provenance metadata and exact integer arithmetic
    result_summaries: dict[str, Any] = {}
    for rname in effective_result_jsons:
        require(rname in json_docs, f"declared result JSON missing: {rname!r}")
        mw = (
            expected_moment_weight_types.get(rname)
            if expected_moment_weight_types is not None
            else None
        )
        eqs = expected_qs_by_file.get(rname) if expected_qs_by_file is not None else None
        anchors = (
            expected_row_anchors_by_file.get(rname)
            if expected_row_anchors_by_file is not None
            else None
        )
        result_summaries[rname] = validate_v2_result_json(
            json_docs[rname],
            source_name=rname,
            expected_moment_weight_type=mw,
            expected_qs=eqs,
            expected_row_anchors=anchors,
            producer_scale_S=producer_scale_S,
            producer_dmax=producer_dmax,
        )

    return {
        "verdict": "PASS",
        "manifest_pin": actual_pin,
        "file_count": len(manifest),
        "result_summaries": result_summaries,
        "producer_scale_S": producer_scale_S,
        "producer_dmax": producer_dmax,
    }


verify_bundle_v2 = verify_bundle_v2_1


def _load_policy(policy_path: Path) -> dict[str, Any]:
    """Load strict JSON policy file for CLI semantic verification."""
    require(not policy_path.is_symlink(), f"{policy_path}: policy file must not be a symlink")
    require(policy_path.is_file(), f"{policy_path}: policy file missing")
    doc = strict_json_loads(policy_path.read_bytes(), source_name=str(policy_path))
    require(isinstance(doc, dict), f"{policy_path}: policy JSON must be an object")
    raw_anchors = doc.get("expected_row_anchors_by_file")
    anchors: dict[str, dict[int, dict[str, int]]] | None = None
    if raw_anchors is not None:
        require(isinstance(raw_anchors, dict), "policy.expected_row_anchors_by_file must be an object")
        anchors = {}
        for fname, qmap in raw_anchors.items():
            require(isinstance(qmap, dict), f"policy.expected_row_anchors_by_file[{fname!r}] must be an object")
            anchors[fname] = {}
            for q_str, fields in qmap.items():
                q_int = parse_canonical_int(q_str, f"policy.anchors[{fname!r}].q")
                require(isinstance(fields, dict), f"policy.anchors[{fname!r}][{q_str!r}] must be an object")
                anchors[fname][q_int] = {
                    k: parse_canonical_int(v, f"policy.anchors[{fname!r}][{q_str!r}].{k}")
                    for k, v in fields.items()
                }
    raw_qs = doc.get("expected_qs_by_file")
    qs_by_file: dict[str, list[int]] | None = None
    if raw_qs is not None:
        require(isinstance(raw_qs, dict), "policy.expected_qs_by_file must be an object")
        qs_by_file = {
            fname: [parse_canonical_int(q, f"policy.expected_qs_by_file[{fname!r}]") for q in qs]
            for fname, qs in raw_qs.items()
        }
    return {
        "required_files": doc.get("required_files", ()),
        "required_producer_functions": doc.get("required_producer_functions"),
        "result_jsons": doc.get("result_jsons", ()),
        "expected_moment_weight_types": doc.get("expected_moment_weight_types"),
        "expected_qs_by_file": qs_by_file,
        "expected_row_anchors_by_file": anchors,
        "allow_unanchored": bool(doc.get("allow_unanchored", False)),
    }


def main(argv: Sequence[str] | None = None) -> int:
    args = list(sys.argv[1:] if argv is None else argv)
    policy_path: Path | None = None
    if len(args) == 4 and args[2] == "--policy":
        policy_path = Path(args[3])
        bundle_dir = Path(args[0])
        pin = args[1]
    elif len(args) == 2:
        bundle_dir = Path(args[0])
        pin = args[1]
    else:
        print(
            "Usage: python3 -B -O hardened_pin_gate_v2_1.py <bundle_dir> <expected_manifest_sha256> [--policy <policy.json>]",
            file=sys.stderr,
        )
        return 2

    try:
        if policy_path is not None:
            pol = _load_policy(policy_path)
            res = verify_bundle_v2_1(bundle_dir, expected_manifest_pin=pin, **pol)
        else:
            # Fail-closed: auto-validate every JSON in the manifest semantically; never hash-only.
            res = verify_bundle_v2_1(bundle_dir, expected_manifest_pin=pin)
    except (GateRejection, OSError, ValueError) as exc:
        print(f"REJECTED: {exc}", file=sys.stderr)
        return 1
    print(f"HARDENED_PIN_GATE_V2_1_PASS ({res['file_count']} files)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
