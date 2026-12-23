#!/usr/bin/env python3
"""Hardened Immutable Pin Gate v2 (pure-integer, zero float literals, python3 -O safe).

Enforces:
  - Independently pinned SHA-256 manifest digest (never trusts self-rehashed manifests).
  - Exact on-disk inventory: no missing files, no unlisted files, no symlinks anywhere.
  - Strict manifest parser: rejects malformed lines, traversal, absolute paths,
    backslashes, non-canonical POSIX paths, self-entries, duplicates, and empty manifests.
  - Required dependency inventory (producers + result JSONs must be explicitly present).
  - Strict JSON parser: rejects duplicate keys, float literals, and NaN/Infinity constants.
  - Producer Python AST scan: rejects float literals, complex literals, bare assert
    statements, syntax errors, and top-level unconditional raise stubs.
  - Explicit per-row provenance metadata:
      * kernel_type in {"row_support_B0B1", "row_support_C1C2", "dft_ball_verified"}
        (explicitly rejects "h57_gcd_flawed")
      * prior_cap_model in {"model_b_restored", "support_aware_lp", "exact_bbmst_profile"}
        (explicitly rejects "dp1_unproved")
      * moment_weight_type in {"raw_occupancy", "q_1_minus_v_I", "w_p"}
        strictly matching declared family / ledger expectation
      * dmax_declared == dmax_used (positive canonical integers)
  - Exact pure-integer row arithmetic and optional per-row anchor binding to block
    zeroed public fields and compensating +/- delta swaps.
  - Zero bare assert statements and zero float literals in this gate itself.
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


class GateRejection(ValueError):
    """Raised on any integrity, schema, AST, provenance, or arithmetic violation."""


def require(cond: bool, msg: str) -> None:
    """Explicit python3 -O safe check (never uses bare assert)."""
    if not cond:
        raise GateRejection(msg)


def sha256_hex(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def parse_canonical_int(value: Any, label: str) -> int:
    """Accept only int (excluding bool) or canonical base-10 string representations."""
    if isinstance(value, bool):
        raise GateRejection(f"{label}: bool is not a valid integer: {value!r}")
    if type(value) is int:
        return value
    if type(value) is str:
        if re.fullmatch(r"0|-?[1-9][0-9]*", value) is None:
            raise GateRejection(f"{label}: non-canonical integer string: {value!r}")
        return int(value, 10)
    raise GateRejection(f"{label}: expected canonical integer, got {type(value).__name__}")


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
        raise GateRejection(f"{source_name}: float literal forbidden in JSON: {tok!r}")

    def reject_constant(tok: str) -> None:
        raise GateRejection(f"{source_name}: non-finite JSON constant forbidden: {tok!r}")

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


def scan_python_ast(
    source_bytes: bytes,
    *,
    filename: str,
    allow_top_level_raise: bool = False,
    required_functions: Sequence[str] = (),
) -> None:
    """AST hygiene scan: no float/complex literals, no bare assert, no raise stubs."""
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

    defined_funcs: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.FunctionDef) or isinstance(node, ast.AsyncFunctionDef):
            defined_funcs.add(node.name)
        if isinstance(node, ast.Assert):
            raise GateRejection(
                f"{filename}:{node.lineno}: bare assert statement forbidden (unsafe under python3 -O)"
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

    for fn in required_functions:
        if fn not in defined_funcs:
            raise GateRejection(f"{filename}: missing required producer function {fn!r}")


def validate_v2_result_json(
    doc: Any,
    *,
    source_name: str,
    expected_scale_S: int = SCALE_S,
    expected_moment_weight_type: str | None = None,
    expected_qs: Sequence[int] | None = None,
    expected_row_anchors: Mapping[int, Mapping[str, int]] | None = None,
) -> dict[str, Any]:
    """Validate v2 schema provenance metadata and exact pure-integer row arithmetic."""
    require(isinstance(doc, dict), f"{source_name}: top-level JSON must be an object")

    scale_S = parse_canonical_int(doc.get("scale_S"), f"{source_name}.scale_S")
    require(
        scale_S == expected_scale_S and scale_S > 0,
        f"{source_name}: scale_S mismatch: got {scale_S}, expected {expected_scale_S}",
    )

    rows = doc.get("rows")
    require(isinstance(rows, list) and len(rows) > 0, f"{source_name}: rows must be a non-empty list")

    doc_moment = doc.get("moment_weight_type")
    if doc_moment is not None:
        require(
            doc_moment in ALLOWED_MOMENT_WEIGHT_TYPES,
            f"{source_name}: invalid top-level moment_weight_type: {doc_moment!r}",
        )
        if expected_moment_weight_type is not None:
            require(
                doc_moment == expected_moment_weight_type,
                f"{source_name}: moment_weight_type {doc_moment!r} != expected {expected_moment_weight_type!r}",
            )

    effective_expected_moment = (
        expected_moment_weight_type if expected_moment_weight_type is not None else doc_moment
    )

    seen_qs: set[int] = set()
    sum_delta_S = 0
    pass_only_sum_delta_S = 0
    pass_count = 0

    for idx, row in enumerate(rows):
        prefix = f"{source_name}.rows[{idx}]"
        require(isinstance(row, dict), f"{prefix}: row must be an object")

        q = parse_canonical_int(row.get("q"), f"{prefix}.q")
        require(q > 0, f"{prefix}.q: must be positive, got {q}")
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
        if effective_expected_moment is not None:
            require(
                mw == effective_expected_moment,
                f"{prefix}: moment_weight_type {mw!r} conflicts with declared {effective_expected_moment!r}",
            )
        family_label = row.get("family_label")
        if family_label is not None:
            require(
                family_label in FAMILY_TO_MOMENT_WEIGHT,
                f"{prefix}: unknown family_label {family_label!r}",
            )
            require(
                FAMILY_TO_MOMENT_WEIGHT[family_label] == mw,
                f"{prefix}: family_label {family_label!r} requires moment_weight_type "
                f"{FAMILY_TO_MOMENT_WEIGHT[family_label]!r}, got {mw!r}",
            )

        # 4. dmax_declared == dmax_used
        dmax_declared = parse_canonical_int(row.get("dmax_declared"), f"{prefix}.dmax_declared")
        dmax_used = parse_canonical_int(row.get("dmax_used"), f"{prefix}.dmax_used")
        require(dmax_declared > 0, f"{prefix}.dmax_declared: must be positive")
        require(
            dmax_declared == dmax_used,
            f"{prefix}: dmax_declared ({dmax_declared}) != dmax_used ({dmax_used})",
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
    claimed_total_delta = parse_canonical_int(
        summary.get("sum_delta_S"), f"{source_name}.summary.sum_delta_S"
    )
    require(
        claimed_total_delta == sum_delta_S,
        f"{source_name}.summary.sum_delta_S ({claimed_total_delta}) != recomputed row sum ({sum_delta_S})",
    )
    if "pass_only_sum_delta_S" in summary:
        claimed_pass_delta = parse_canonical_int(
            summary["pass_only_sum_delta_S"], f"{source_name}.summary.pass_only_sum_delta_S"
        )
        require(
            claimed_pass_delta == pass_only_sum_delta_S,
            f"{source_name}.summary.pass_only_sum_delta_S ({claimed_pass_delta}) "
            f"!= recomputed pass-only sum ({pass_only_sum_delta_S})",
        )

    return {
        "row_count": len(rows),
        "pass_count": pass_count,
        "sum_delta_S": sum_delta_S,
        "pass_only_sum_delta_S": pass_only_sum_delta_S,
    }


def verify_bundle_v2(
    root: Path,
    *,
    expected_manifest_pin: str,
    required_files: Sequence[str] = (),
    required_producer_functions: Mapping[str, Sequence[str]] | None = None,
    result_jsons: Sequence[str] = (),
    expected_moment_weight_types: Mapping[str, str] | None = None,
    expected_qs_by_file: Mapping[str, Sequence[int]] | None = None,
    expected_row_anchors_by_file: Mapping[str, Mapping[int, Mapping[str, int]]] | None = None,
) -> dict[str, Any]:
    """Full Hardened Immutable Pin Gate v2 verification."""
    require(not root.is_symlink(), f"{root}: bundle root must not be a symlink")
    require(root.is_dir(), f"{root}: bundle root is not a directory")

    manifest_path = root / "SHA256SUMS.txt"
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

    # Verify every file checksum + strict JSON / Python AST hygiene
    json_docs: dict[str, Any] = {}
    for rel_name, expected_digest in manifest.items():
        fpath = root / rel_name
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
            scan_python_ast(raw, filename=rel_name, required_functions=req_fns)

    # Validate result JSON provenance metadata and exact integer arithmetic
    result_summaries: dict[str, Any] = {}
    for rname in result_jsons:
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
        )

    return {
        "verdict": "PASS",
        "manifest_pin": actual_pin,
        "file_count": len(manifest),
        "result_summaries": result_summaries,
    }


def main() -> int:
    if len(sys.argv) != 3:
        print(
            "Usage: python3 -O hardened_pin_gate_v2.py <bundle_dir> <expected_manifest_sha256>",
            file=sys.stderr,
        )
        return 2
    bundle_dir = Path(sys.argv[1])
    pin = sys.argv[2]
    try:
        res = verify_bundle_v2(bundle_dir, expected_manifest_pin=pin)
    except (GateRejection, OSError, ValueError) as exc:
        print(f"REJECTED: {exc}", file=sys.stderr)
        return 1
    print(f"HARDENED_PIN_GATE_V2_PASS ({res['file_count']} files)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
