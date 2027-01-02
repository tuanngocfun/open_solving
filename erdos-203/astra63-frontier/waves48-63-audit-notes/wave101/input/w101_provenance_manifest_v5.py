#!/usr/bin/env python3
"""Wave 101 Provenance Manifest v5 & strict schema validator.

Note: In this environment `/tmp/wave100_pkg/w100_jtree_cert_v2.py` and
`/tmp/wave100_pkg/w100_provenance_manifest_v4.py` are not present on disk.
This module is implemented as a standalone Wave 101 v5 specification grounded
in the pinned Wave 100/101 artifacts present in `/tmp/` (`w101_join.json`,
`w101_archive_inventory.json`, `w100_review_VERDICT.md`,
`w100_review_archive_native.json`, `w100_review_council_scope.json`, and
`w100_review_frontier_scope.md`).

All validation uses explicit exceptions (never `assert`) so behavior is
identical under `python3 -B` and `python3 -BO`.
"""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

MANIFEST_VERSION = "w101_provenance_manifest_v5"
CERT_CONTRACT_VERSION = "w101_certificate_contract_v3"

JOIN_JSON_DEFAULT_PATH = Path("/tmp/w101_join.json")
JOIN_JSON_EXPECTED_SHA256 = (
    "4a648b0ce8b3f5245295536da4e63318488b7a981caab9a285b158ea86f9f582"
)

# Ordered 6-checkpoint lineage chain: BASE -> W96 -> W97 -> W98 -> W99 -> W100
EXPECTED_LINEAGE_SPEC: Tuple[Dict[str, Optional[str]], ...] = (
    {
        "label": "BASE",
        "commit_sha": "b4437020f3761252f5f7538008176fa3496f2009",
        "parent_commit": None,
        "zip_sha256_prefix": None,
        "zip_sha256": None,
    },
    {
        "label": "W96",
        "commit_sha": "817a414600f7f38b698587624d8a4b8406aea408",
        "parent_commit": "b4437020f3761252f5f7538008176fa3496f2009",
        "zip_sha256_prefix": "7cb1b15e",
        "zip_sha256": None,
    },
    {
        "label": "W97",
        "commit_sha": "ea435c8bc3c35a492f63a6b3de8ae385d71ad8a0",
        "parent_commit": "817a414600f7f38b698587624d8a4b8406aea408",
        "zip_sha256_prefix": "f0907018",
        "zip_sha256": None,
    },
    {
        "label": "W98",
        "commit_sha": "38021833ceb0e06531bf9191089b47d2d1738814",
        "parent_commit": "ea435c8bc3c35a492f63a6b3de8ae385d71ad8a0",
        "zip_sha256_prefix": "fe86c028",
        "zip_sha256": None,
    },
    {
        "label": "W99",
        "commit_sha": "98634971af2f17aea98ada06fa72a9f8959e0e5e",
        "parent_commit": "38021833ceb0e06531bf9191089b47d2d1738814",
        "zip_sha256_prefix": "edb4e889",
        "zip_sha256": None,
    },
    {
        "label": "W100",
        "commit_sha": "4f705c30287525af7f9e0d200df6646a1fb057f1",
        "parent_commit": "98634971af2f17aea98ada06fa72a9f8959e0e5e",
        "zip_sha256_prefix": "f3808476",
        "zip_sha256": "f380847656d3a1056d7cf947a09ea72ed4987b04a6bb66eb2e35890b8844db1b",
    },
)

EXPECTED_GOVERNANCE_LOCK: Dict[str, Any] = {
    "frontier": "160/557",
    "open_count": 397,
    "pr_2": "DRAFT/HOLD",
    "issue_3": "OPEN",
    "issue_4": "OPEN",
    "batch_1b": "NOT_EXECUTED",
    "erdos_203": "OPEN",
}

EXPECTED_ISSUE_3_PROVENANCE: Dict[str, Any] = {
    "original_w87_w88_artifact_present": False,
    "legacy_proxy_748_status": "UNSUBTRACTED",
    "historical_hash_status": "HISTORICAL_HASH_UNKNOWN",
}

_HEX40_RE = r"^[0-9a-f]{40}$"
_HEX64_RE = r"^[0-9a-f]{64}$"
_HEX8_RE = r"^[0-9a-f]{8}$"

# Strict JSON Schema with `additionalProperties: False` at EVERY object level.
MANIFEST_V5_SCHEMA: Dict[str, Any] = {
    "type": "object",
    "additionalProperties": False,
    "required": [
        "manifest_version",
        "certificate_contract_version",
        "lineage_chain",
        "ge100_open_scope_guard",
        "issue_3_historical_provenance",
        "manifest_sha256",
    ],
    "properties": {
        "manifest_version": {"type": "string", "const": MANIFEST_VERSION},
        "certificate_contract_version": {
            "type": "string",
            "const": CERT_CONTRACT_VERSION,
        },
        "lineage_chain": {
            "type": "array",
            "minItems": 6,
            "maxItems": 6,
            "items": {
                "type": "object",
                "additionalProperties": False,
                "required": [
                    "index",
                    "label",
                    "commit_sha",
                    "parent_commit",
                    "zip_sha256_prefix",
                    "zip_sha256",
                ],
                "properties": {
                    "index": {"type": "integer", "minimum": 0, "maximum": 5},
                    "label": {
                        "type": "string",
                        "enum": ["BASE", "W96", "W97", "W98", "W99", "W100"],
                    },
                    "commit_sha": {"type": "string", "pattern": _HEX40_RE},
                    "parent_commit": {
                        "type": ["string", "null"],
                        "pattern": _HEX40_RE,
                    },
                    "zip_sha256_prefix": {
                        "type": ["string", "null"],
                        "pattern": _HEX8_RE,
                    },
                    "zip_sha256": {
                        "type": ["string", "null"],
                        "pattern": _HEX64_RE,
                    },
                },
            },
        },
        "ge100_open_scope_guard": {
            "type": "object",
            "additionalProperties": False,
            "required": [
                "join_json_sha256",
                "canonical_count",
                "finite_union_count",
                "remaining_count",
                "candidate_new_ge100_exclusions",
                "governance_lock",
            ],
            "properties": {
                "join_json_sha256": {"type": "string", "pattern": _HEX64_RE},
                "canonical_count": {"type": "integer", "const": 557},
                "finite_union_count": {"type": "integer", "const": 160},
                "remaining_count": {"type": "integer", "const": 397},
                "candidate_new_ge100_exclusions": {
                    "type": "array",
                    "uniqueItems": True,
                    "items": {"type": "integer", "minimum": 1},
                },
                "governance_lock": {
                    "type": "object",
                    "additionalProperties": False,
                    "required": [
                        "frontier",
                        "open_count",
                        "pr_2",
                        "issue_3",
                        "issue_4",
                        "batch_1b",
                        "erdos_203",
                    ],
                    "properties": {
                        "frontier": {"type": "string", "const": "160/557"},
                        "open_count": {"type": "integer", "const": 397},
                        "pr_2": {"type": "string", "const": "DRAFT/HOLD"},
                        "issue_3": {"type": "string", "const": "OPEN"},
                        "issue_4": {"type": "string", "const": "OPEN"},
                        "batch_1b": {"type": "string", "const": "NOT_EXECUTED"},
                        "erdos_203": {"type": "string", "const": "OPEN"},
                    },
                },
            },
        },
        "issue_3_historical_provenance": {
            "type": "object",
            "additionalProperties": False,
            "required": [
                "original_w87_w88_artifact_present",
                "legacy_proxy_748_status",
                "historical_hash_status",
            ],
            "properties": {
                "original_w87_w88_artifact_present": {
                    "type": "boolean",
                    "const": False,
                },
                "legacy_proxy_748_status": {
                    "type": "string",
                    "const": "UNSUBTRACTED",
                },
                "historical_hash_status": {
                    "type": "string",
                    "const": "HISTORICAL_HASH_UNKNOWN",
                },
            },
        },
        "manifest_sha256": {"type": "string", "pattern": _HEX64_RE},
    },
}


class ManifestValidationError(ValueError):
    """Raised when a Wave 101 v5 provenance manifest fails validation."""


def _is_strict_int(value: Any) -> bool:
    return type(value) is int


def _is_strict_bool(value: Any) -> bool:
    return type(value) is bool


def assert_schema_no_additional_properties(
    schema: Dict[str, Any], path: str = "$"
) -> None:
    """Verify every object schema node sets `additionalProperties: False`."""
    if not isinstance(schema, dict):
        raise ManifestValidationError(f"{path}: schema node must be a dict")
    node_type = schema.get("type")
    if node_type == "object" or (
        isinstance(node_type, list) and "object" in node_type
    ):
        if schema.get("additionalProperties") is not False:
            raise ManifestValidationError(
                f"{path}: object schema missing additionalProperties: False"
            )
        props = schema.get("properties", {})
        if not isinstance(props, dict):
            raise ManifestValidationError(f"{path}: properties must be a dict")
        for key, sub_schema in props.items():
            assert_schema_no_additional_properties(sub_schema, f"{path}.{key}")
    elif node_type == "array":
        items = schema.get("items")
        if isinstance(items, dict):
            assert_schema_no_additional_properties(items, f"{path}[]")


def _matches_type(value: Any, expected: Any) -> bool:
    if isinstance(expected, list):
        return any(_matches_type(value, t) for t in expected)
    if expected == "object":
        return type(value) is dict
    if expected == "array":
        return type(value) is list
    if expected == "string":
        return type(value) is str
    if expected == "integer":
        return _is_strict_int(value)
    if expected == "boolean":
        return _is_strict_bool(value)
    if expected == "null":
        return value is None
    raise ManifestValidationError(f"Unsupported schema type: {expected!r}")


def validate_against_schema(
    instance: Any, schema: Dict[str, Any], path: str = "$"
) -> None:
    """Strict recursive validator enforcing `additionalProperties: False`."""
    expected_type = schema.get("type")
    if expected_type is not None and not _matches_type(instance, expected_type):
        raise ManifestValidationError(
            f"{path}: expected type {expected_type!r}, got {type(instance).__name__}"
        )

    if "const" in schema:
        expected_const = schema["const"]
        if type(instance) is not type(expected_const) or instance != expected_const:
            raise ManifestValidationError(
                f"{path}: expected const {expected_const!r}, got {instance!r}"
            )

    if "enum" in schema:
        allowed = schema["enum"]
        if not any(type(instance) is type(a) and instance == a for a in allowed):
            raise ManifestValidationError(
                f"{path}: value {instance!r} not in enum {allowed!r}"
            )

    if type(instance) is str and "pattern" in schema:
        if re.fullmatch(schema["pattern"], instance) is None:
            raise ManifestValidationError(
                f"{path}: string {instance!r} does not match pattern {schema['pattern']!r}"
            )

    if _is_strict_int(instance):
        if "minimum" in schema and instance < schema["minimum"]:
            raise ManifestValidationError(
                f"{path}: integer {instance} < minimum {schema['minimum']}"
            )
        if "maximum" in schema and instance > schema["maximum"]:
            raise ManifestValidationError(
                f"{path}: integer {instance} > maximum {schema['maximum']}"
            )

    if type(instance) is list:
        if "minItems" in schema and len(instance) < schema["minItems"]:
            raise ManifestValidationError(
                f"{path}: array length {len(instance)} < minItems {schema['minItems']}"
            )
        if "maxItems" in schema and len(instance) > schema["maxItems"]:
            raise ManifestValidationError(
                f"{path}: array length {len(instance)} > maxItems {schema['maxItems']}"
            )
        if schema.get("uniqueItems") is True:
            seen: List[Any] = []
            for item in instance:
                if any(type(item) is type(s) and item == s for s in seen):
                    raise ManifestValidationError(
                        f"{path}: duplicate item {item!r} violates uniqueItems"
                    )
                seen.append(item)
        item_schema = schema.get("items")
        if isinstance(item_schema, dict):
            for idx, item in enumerate(instance):
                validate_against_schema(item, item_schema, f"{path}[{idx}]")

    if type(instance) is dict:
        props = schema.get("properties", {})
        if schema.get("additionalProperties") is False:
            extra_keys = set(instance.keys()) - set(props.keys())
            if extra_keys:
                raise ManifestValidationError(
                    f"{path}: unexpected extra keys {sorted(extra_keys)} "
                    f"(additionalProperties: false)"
                )
        for req_key in schema.get("required", []):
            if req_key not in instance:
                raise ManifestValidationError(
                    f"{path}: missing required key {req_key!r}"
                )
        for key, value in instance.items():
            if key in props:
                validate_against_schema(value, props[key], f"{path}.{key}")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def load_and_verify_join_json(
    join_json_path: Path = JOIN_JSON_DEFAULT_PATH,
    expected_sha256: str = JOIN_JSON_EXPECTED_SHA256,
) -> Tuple[str, set, set, set]:
    """Load `join.json`, verify its SHA-256, and return partition sets."""
    if not join_json_path.is_file():
        raise ManifestValidationError(f"join.json not found at {join_json_path}")
    actual_sha = sha256_file(join_json_path)
    if actual_sha != expected_sha256:
        raise ManifestValidationError(
            f"join.json SHA-256 mismatch: expected {expected_sha256}, got {actual_sha}"
        )
    data = json.loads(join_json_path.read_text(encoding="utf-8"))
    if not isinstance(data, dict) or "ids" not in data or "counts" not in data:
        raise ManifestValidationError("join.json missing required 'ids'/'counts' keys")

    ids = data["ids"]
    counts = data["counts"]
    canonical = set(ids["canonical"])
    finite_union = set(ids["finite_union"])
    remaining = set(ids["remaining"])

    if len(canonical) != 557 or counts.get("canonical") != 557:
        raise ManifestValidationError("join.json canonical cohort size must be 557")
    if len(finite_union) != 160 or counts.get("finite_union") != 160:
        raise ManifestValidationError("join.json finite_union size must be 160")
    if len(remaining) != 397 or counts.get("remaining") != 397:
        raise ManifestValidationError("join.json remaining size must be 397")
    if finite_union & remaining:
        raise ManifestValidationError(
            "join.json finite_union and remaining sets are not disjoint"
        )
    if (finite_union | remaining) != canonical:
        raise ManifestValidationError(
            "join.json finite_union U remaining does not equal canonical"
        )
    return actual_sha, canonical, finite_union, remaining


def canonical_json_bytes(obj: Dict[str, Any]) -> bytes:
    return json.dumps(
        obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True
    ).encode("utf-8")


def compute_manifest_sha256(manifest_without_hash: Dict[str, Any]) -> str:
    payload = {k: v for k, v in manifest_without_hash.items() if k != "manifest_sha256"}
    return hashlib.sha256(canonical_json_bytes(payload)).hexdigest()


def build_manifest_v5(
    candidate_new_ge100_exclusions: Optional[List[int]] = None,
    join_json_path: Path = JOIN_JSON_DEFAULT_PATH,
) -> Dict[str, Any]:
    """Build and verify a Wave 101 Provenance Manifest v5 dictionary."""
    candidates = (
        [] if candidate_new_ge100_exclusions is None else list(candidate_new_ge100_exclusions)
    )
    join_sha, _, _, _ = load_and_verify_join_json(join_json_path)

    lineage_chain = [
        {
            "index": idx,
            "label": spec["label"],
            "commit_sha": spec["commit_sha"],
            "parent_commit": spec["parent_commit"],
            "zip_sha256_prefix": spec["zip_sha256_prefix"],
            "zip_sha256": spec["zip_sha256"],
        }
        for idx, spec in enumerate(EXPECTED_LINEAGE_SPEC)
    ]

    payload: Dict[str, Any] = {
        "manifest_version": MANIFEST_VERSION,
        "certificate_contract_version": CERT_CONTRACT_VERSION,
        "lineage_chain": lineage_chain,
        "ge100_open_scope_guard": {
            "join_json_sha256": join_sha,
            "canonical_count": 557,
            "finite_union_count": 160,
            "remaining_count": 397,
            "candidate_new_ge100_exclusions": candidates,
            "governance_lock": dict(EXPECTED_GOVERNANCE_LOCK),
        },
        "issue_3_historical_provenance": dict(EXPECTED_ISSUE_3_PROVENANCE),
    }
    payload["manifest_sha256"] = compute_manifest_sha256(payload)
    verify_manifest_v5(payload, join_json_path=join_json_path)
    return payload


def verify_lineage_chain(lineage_chain: List[Dict[str, Any]]) -> None:
    if len(lineage_chain) != len(EXPECTED_LINEAGE_SPEC):
        raise ManifestValidationError(
            f"lineage_chain must have exactly {len(EXPECTED_LINEAGE_SPEC)} checkpoints"
        )
    prev_commit: Optional[str] = None
    for idx, (entry, expected) in enumerate(zip(lineage_chain, EXPECTED_LINEAGE_SPEC)):
        if entry["index"] != idx:
            raise ManifestValidationError(
                f"lineage_chain[{idx}]: expected index {idx}, got {entry['index']!r}"
            )
        if entry["label"] != expected["label"]:
            raise ManifestValidationError(
                f"lineage_chain[{idx}]: expected label {expected['label']!r}, got {entry['label']!r}"
            )
        if entry["commit_sha"] != expected["commit_sha"]:
            raise ManifestValidationError(
                f"lineage_chain[{idx}] ({expected['label']}): commit_sha mismatch: "
                f"expected {expected['commit_sha']}, got {entry['commit_sha']}"
            )
        if entry["parent_commit"] != prev_commit:
            raise ManifestValidationError(
                f"lineage_chain[{idx}] ({expected['label']}): broken parent link: "
                f"expected {prev_commit!r}, got {entry['parent_commit']!r}"
            )
        if entry["zip_sha256_prefix"] != expected["zip_sha256_prefix"]:
            raise ManifestValidationError(
                f"lineage_chain[{idx}] ({expected['label']}): zip_sha256_prefix mismatch"
            )
        if entry["zip_sha256"] != expected["zip_sha256"]:
            raise ManifestValidationError(
                f"lineage_chain[{idx}] ({expected['label']}): zip_sha256 mismatch"
            )
        if entry["zip_sha256"] is not None and entry["zip_sha256_prefix"] is not None:
            if not entry["zip_sha256"].startswith(entry["zip_sha256_prefix"]):
                raise ManifestValidationError(
                    f"lineage_chain[{idx}] ({expected['label']}): zip_sha256 does not match prefix"
                )
        prev_commit = entry["commit_sha"]


def verify_ge100_open_scope_guard(
    guard: Dict[str, Any], join_json_path: Path = JOIN_JSON_DEFAULT_PATH
) -> None:
    join_sha, _, finite_union, remaining = load_and_verify_join_json(join_json_path)
    if guard["join_json_sha256"] != join_sha:
        raise ManifestValidationError(
            f"ge100_open_scope_guard.join_json_sha256 mismatch: "
            f"expected {join_sha}, got {guard['join_json_sha256']}"
        )
    for period in guard["candidate_new_ge100_exclusions"]:
        if not _is_strict_int(period):
            raise ManifestValidationError(
                f"candidate_new_ge100_exclusions entry must be strict int, got {type(period).__name__}"
            )
        if period in finite_union:
            raise ManifestValidationError(
                f"candidate period {period} is already in finite_union (closed set), not eligible"
            )
        if period not in remaining:
            raise ManifestValidationError(
                f"candidate period {period} is not in the 397 remaining open GE100 set"
            )
    if guard["governance_lock"] != EXPECTED_GOVERNANCE_LOCK:
        raise ManifestValidationError("governance_lock does not match official locked state")


def verify_manifest_v5(
    manifest: Dict[str, Any],
    join_json_path: Path = JOIN_JSON_DEFAULT_PATH,
    verify_hash: bool = True,
) -> None:
    """Run full schema, lineage, GE100 scope guard, issue #3, and digest checks."""
    assert_schema_no_additional_properties(MANIFEST_V5_SCHEMA)
    validate_against_schema(manifest, MANIFEST_V5_SCHEMA)
    verify_lineage_chain(manifest["lineage_chain"])
    verify_ge100_open_scope_guard(
        manifest["ge100_open_scope_guard"], join_json_path=join_json_path
    )
    if manifest["issue_3_historical_provenance"] != EXPECTED_ISSUE_3_PROVENANCE:
        raise ManifestValidationError("issue_3_historical_provenance mismatch")
    if verify_hash:
        expected = compute_manifest_sha256(manifest)
        if manifest["manifest_sha256"] != expected:
            raise ManifestValidationError(
                f"manifest_sha256 mismatch: expected {expected}, got {manifest['manifest_sha256']}"
            )


def main() -> int:
    manifest = build_manifest_v5()
    out_path = Path("/tmp/w101_subagent9/w101_provenance_manifest_v5.json")
    out_path.write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(f"manifest_sha256={manifest['manifest_sha256']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
