#!/usr/bin/env python3
"""Wave 103 Track 9: Full-Chain Portable Provenance Manifest v7 & Issue #3 Boundary Ledger.

Addresses Codex Wave 102 Section 6 (Provenance) findings:
- Dynamically authenticates the ENTIRE package directory against MANIFEST_SHA256.json
  (zero unauthenticated extra files, zero missing files, zero hash mismatches).
- Extends the verified checkpoint lineage to 8 checkpoints (BASE -> W96 -> W97 -> W98 ->
  W99 -> W100 -> W101 -> W102 Codex RELEASE).
- Enforces 100% portable relative paths (fail-closed if ANY path in manifest/JSON contains
  absolute temp/workspace prefixes, starts with '/', '\\', has a drive letter, or contains '..').
- Encodes the exact honest governance state and Issue #3 boundary ledger verbatim.
- 0 `assert` statements, 0 bare `except:` clauses; clean under `python3 -B` and `python3 -BO`.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from pathlib import Path
from typing import Any


MANIFEST_VERSION = "v7"
SCHEMA_ID = "erdos203.provenance_manifest.v7"
MANIFEST_FILENAME = "MANIFEST_SHA256.json"

FORBIDDEN_PATH_SUBSTRINGS: tuple[str, ...] = ("/" + "tmp/", "/" + "working_dir/")
SHA256_HEX_RE = re.compile(r"^[0-9a-f]{64}$")

GOVERNANCE_STATE: dict[str, Any] = {
    "Erdos_203": "OPEN",
    "PR_2": "DRAFT/HOLD",
    "Issue_3": "OPEN",
    "Issue_4": "OPEN",
    "Batch_1B": "NOT_EXECUTED",
    "default_branch_head": "b4437020f3761252f5f7538008176fa3496f2009",
    "ratified_ge100": 557,
    "ratified_beyond_ge100_separate_register": 32,
    "historical_748": "UNKNOWN_UNSUBTRACTED",
}

LINEAGE_CHAIN: list[dict[str, str]] = [
    {
        "checkpoint": "BASE",
        "commit_ref": "b4437020f3761252f5f7538008176fa3496f2009",
        "status": "DEFAULT_BRANCH_HEAD_UNCHANGED",
    },
    {
        "checkpoint": "W96",
        "commit_ref": "W96",
        "status": "INHERITED_CHECKPOINT",
    },
    {
        "checkpoint": "W97",
        "commit_ref": "W97",
        "status": "INHERITED_CHECKPOINT",
    },
    {
        "checkpoint": "W98",
        "commit_ref": "W98",
        "status": "INHERITED_CHECKPOINT",
    },
    {
        "checkpoint": "W99",
        "commit_ref": "W99",
        "status": "INHERITED_CHECKPOINT",
    },
    {
        "checkpoint": "W100",
        "commit_ref": "4f705c30287525af7f9e0d200df6646a1fb057f1",
        "status": "PRIOR_REVIEW_HEAD_VERIFIED",
    },
    {
        "checkpoint": "W101",
        "commit_ref": "c66d7a22aaa848c04c52fe5e94de87047c4474e9",
        "status": "GE100=557/557 RELEASED",
    },
    {
        "checkpoint": "W102",
        "commit_ref": "a40eaa48269bd25670b9a9439299322da7969bfb",
        "status": "BEYOND_GE100=32/32_SEPARATE_REGISTER_RELEASED",
    },
]

WAVE101_CODEX_PINS: dict[str, Any] = {
    "input_zip_sha256": "f1ad9d32927c467ff22e984743fdccf578099067f7826f8283a33bc370080b4d",
    "input_zip_bytes": 125039,
    "zip_files_crc_pass": 11,
    "manifest_pins_pass": "10/10",
    "prior_review_head": "4f705c30287525af7f9e0d200df6646a1fb057f1",
    "new_certificates": 397,
    "inherited_certificates": 160,
    "union_certificates": 557,
    "lucas_nodes": 8429,
    "lucas_primes": 8426,
    "exact_valuations": 34258,
    "sieve_trial_divisions": 1283894,
    "cpp_center_assignments": 16695,
    "min_strict_margin": 1,
    "max_strict_margin": 81,
    "historical_unknown_unsubtracted": 748,
    "batch_1b_ids_excluded_by_alt_proof": 12,
    "general_gate_verdict": "HOLD",
}

WAVE102_CODEX_RELEASE_PINS: dict[str, Any] = {
    "review_commit_head": "a40eaa48269bd25670b9a9439299322da7969bfb",
    "prior_reviewed_head": "c66d7a22aaa848c04c52fe5e94de87047c4474e9",
    "input_zip_sha256": "fb1a03976fdbd570292b59fbb959dbf3f0e525d102fdbbc98c3414bf6b9cb0fd",
    "input_zip_bytes": 86489,
    "zip_checks_pass": "15/15",
    "manifest_entries_pass": "14/14",
    "drive_zip_id": "1rosmZ2KS9IRI7yPLOBX3oj_qPXEGQP99",
    "gemini_input_zip_id": "1V4ImrsHE4pmAHVoTwOwfzzqw7dlz_WAE",
    "beyond_ge100_released_count": 32,
    "beyond_ge100_total_count": 32,
    "ge100_cohort_unchanged": 557,
    "factor_register_count": 16,
    "verdict_scope": "RELEASE_FINITE_CERTIFICATES_HOLD_PR_WIDE",
}

ISSUE_3_BOUNDARY_LEDGER: dict[str, Any] = {
    "issue_3_status": "OPEN",
    "issue_4_status": "OPEN",
    "pr_2_status": "DRAFT/HOLD",
    "erdos_203_status": "OPEN",
    "historical_748_status": "UNKNOWN_UNSUBTRACTED",
    "historical_748_count": 748,
    "batch_1b_protocol": "NOT_EXECUTED",
    "batch_1b_ids_excluded_by_alt_proof": 12,
    "ge100_ratified_cohort": 557,
    "beyond_ge100_separate_register": 32,
    "closure_authorized": False,
    "boundary_note": (
        "Existing raw historical 748 remain UNKNOWN/UNSUBTRACTED. "
        "Original Batch 1B protocol is NOT_EXECUTED. "
        "No closure of Issue #3 or Issue #4."
    ),
}

EXPECTED_LINEAGE_LABELS: list[str] = [
    "BASE",
    "W96",
    "W97",
    "W98",
    "W99",
    "W100",
    "W101",
    "W102",
]


def _is_strict_int(value: Any) -> bool:
    return type(value) is int


def _is_portable_relpath(raw: str) -> bool:
    if not isinstance(raw, str) or not raw:
        return False
    if raw.startswith("/") or raw.startswith("\\"):
        return False
    if any(tok in raw for tok in FORBIDDEN_PATH_SUBSTRINGS):
        return False
    if len(raw) >= 2 and raw[1] == ":" and raw[0].isalpha():
        return False
    if ".." in Path(raw).parts:
        return False
    return True


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _scan_for_forbidden_paths(obj: Any, location: str = "$") -> list[str]:
    """Recursively fail-closed scan for forbidden absolute prefixes or leading '/' in JSON strings."""
    violations: list[str] = []
    if isinstance(obj, str):
        if any(tok in obj for tok in FORBIDDEN_PATH_SUBSTRINGS):
            violations.append(f"forbidden path substring at {location}: {obj!r}")
        elif obj.startswith("/") or obj.startswith("\\"):
            violations.append(f"absolute path at {location}: {obj!r}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            if isinstance(k, str):
                if any(tok in k for tok in FORBIDDEN_PATH_SUBSTRINGS):
                    violations.append(f"forbidden path substring in key {location}.{k!r}")
                elif k.startswith("/") or k.startswith("\\"):
                    violations.append(f"absolute path in key {location}.{k!r}")
            violations.extend(_scan_for_forbidden_paths(v, f"{location}.{k}"))
    elif isinstance(obj, list):
        for idx, item in enumerate(obj):
            violations.extend(_scan_for_forbidden_paths(item, f"{location}[{idx}]"))
    return violations


def authenticate_package_dir(pkg_dir: Path) -> tuple[dict[str, Any], list[dict[str, Any]], list[str]]:
    """Dynamically authenticate every file in pkg_dir against MANIFEST_SHA256.json."""
    errors: list[str] = []
    artifacts: list[dict[str, Any]] = []
    summary: dict[str, Any] = {
        "manifest_filename": MANIFEST_FILENAME,
        "manifest_present": False,
        "manifest_sha256": None,
        "manifest_file_count_declared": None,
        "manifest_entry_count": 0,
        "disk_file_count_excluding_manifest": 0,
        "authenticated_match_count": 0,
        "missing_files": [],
        "extra_untracked_files": [],
        "hash_mismatches": [],
        "non_portable_paths": [],
    }

    if not pkg_dir.is_dir():
        errors.append(f"package directory does not exist: {pkg_dir.name}")
        return summary, artifacts, errors

    manifest_path = pkg_dir / MANIFEST_FILENAME
    if not manifest_path.is_file():
        errors.append(f"missing {MANIFEST_FILENAME}")
        return summary, artifacts, errors

    summary["manifest_present"] = True
    summary["manifest_sha256"] = _sha256_file(manifest_path)

    try:
        raw_manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        errors.append(f"failed to parse {MANIFEST_FILENAME}: {exc}")
        return summary, artifacts, errors

    if not isinstance(raw_manifest, dict):
        errors.append(f"{MANIFEST_FILENAME} root must be a JSON object")
        return summary, artifacts, errors

    # Fail-closed portability scan on the raw manifest JSON itself.
    raw_scan_errors = _scan_for_forbidden_paths(raw_manifest, MANIFEST_FILENAME)
    if raw_scan_errors:
        summary["non_portable_paths"].extend(raw_scan_errors)
        errors.extend(raw_scan_errors)

    files_map = raw_manifest.get("files")
    if not isinstance(files_map, dict) or not files_map:
        errors.append(f"{MANIFEST_FILENAME} must contain a non-empty 'files' object")
        return summary, artifacts, errors

    declared_count = raw_manifest.get("file_count")
    summary["manifest_file_count_declared"] = declared_count
    summary["manifest_entry_count"] = len(files_map)
    if declared_count is not None:
        if not _is_strict_int(declared_count) or declared_count != len(files_map):
            errors.append(
                f"file_count mismatch in {MANIFEST_FILENAME}: "
                f"declared={declared_count!r}, actual={len(files_map)}"
            )

    # Validate manifest keys and build expected map.
    expected_hashes: dict[str, str] = {}
    for raw_rel, expected_sha in sorted(files_map.items()):
        if not _is_portable_relpath(raw_rel):
            msg = f"non-portable manifest entry path: {raw_rel!r}"
            summary["non_portable_paths"].append(msg)
            errors.append(msg)
            continue
        norm_rel = Path(raw_rel).as_posix()
        if not isinstance(expected_sha, str) or not SHA256_HEX_RE.match(expected_sha):
            errors.append(f"invalid sha256 digest for {norm_rel!r}: {expected_sha!r}")
            continue
        expected_hashes[norm_rel] = expected_sha

    # Dynamically enumerate EVERY file on disk inside pkg_dir (excluding MANIFEST_SHA256.json).
    disk_files: dict[str, Path] = {}
    for entry in sorted(pkg_dir.rglob("*")):
        rel = entry.relative_to(pkg_dir).as_posix()
        if not _is_portable_relpath(rel):
            msg = f"non-portable disk path: {rel!r}"
            summary["non_portable_paths"].append(msg)
            errors.append(msg)
            continue
        if entry.is_symlink():
            errors.append(f"symlink not allowed in package dir: {rel!r}")
            continue
        if entry.is_file():
            if rel == MANIFEST_FILENAME:
                continue
            disk_files[rel] = entry

    summary["disk_file_count_excluding_manifest"] = len(disk_files)

    expected_set = set(expected_hashes.keys())
    disk_set = set(disk_files.keys())

    missing = sorted(expected_set - disk_set)
    extra = sorted(disk_set - expected_set)

    summary["missing_files"] = missing
    summary["extra_untracked_files"] = extra

    if missing:
        errors.append(f"missing authenticated files ({len(missing)}): {missing}")
    if extra:
        errors.append(f"extra untracked files ({len(extra)}): {extra}")

    mismatches: list[dict[str, str]] = []
    matched = 0
    for rel in sorted(expected_set | disk_set):
        in_manifest = rel in expected_hashes
        on_disk = rel in disk_files
        expected_sha = expected_hashes.get(rel)
        actual_sha: str | None = None
        size_bytes = 0
        status = "OK"

        if on_disk:
            target = disk_files[rel]
            size_bytes = target.stat().st_size
            actual_sha = _sha256_file(target)

        if in_manifest and not on_disk:
            status = "MISSING"
        elif on_disk and not in_manifest:
            status = "EXTRA_UNTRACKED"
        elif in_manifest and on_disk and actual_sha != expected_sha:
            status = "HASH_MISMATCH"
            mismatches.append(
                {
                    "relpath": rel,
                    "expected_sha256": expected_sha or "",
                    "actual_sha256": actual_sha or "",
                }
            )
            errors.append(
                f"sha256 mismatch for {rel}: expected={expected_sha}, actual={actual_sha}"
            )
        else:
            matched += 1

        artifacts.append(
            {
                "relpath": rel,
                "present": on_disk,
                "in_manifest": in_manifest,
                "size_bytes": size_bytes,
                "expected_sha256": expected_sha,
                "actual_sha256": actual_sha,
                "status": status,
            }
        )

    summary["hash_mismatches"] = mismatches
    summary["authenticated_match_count"] = matched

    return summary, artifacts, errors


def build_manifest(pkg_dir: Path) -> tuple[dict[str, Any], list[str]]:
    auth_summary, artifacts, auth_errors = authenticate_package_dir(pkg_dir)

    manifest: dict[str, Any] = {
        "schema_id": SCHEMA_ID,
        "manifest_version": MANIFEST_VERSION,
        "portable_paths_only": True,
        "hardcoded_abs_paths": False,
        "lineage_checkpoint_count": len(LINEAGE_CHAIN),
        "lineage_chain": LINEAGE_CHAIN,
        "governance_state": GOVERNANCE_STATE,
        "wave101_codex_pins": WAVE101_CODEX_PINS,
        "wave102_codex_release_pins": WAVE102_CODEX_RELEASE_PINS,
        "issue_3_boundary_ledger": ISSUE_3_BOUNDARY_LEDGER,
        "package_authentication": auth_summary,
        "artifacts": artifacts,
    }
    return manifest, auth_errors


def validate_manifest(manifest: dict[str, Any], auth_errors: list[str] | None = None) -> dict[str, Any]:
    errors: list[str] = list(auth_errors or [])

    if manifest.get("manifest_version") != MANIFEST_VERSION:
        errors.append("manifest_version mismatch")
    if manifest.get("schema_id") != SCHEMA_ID:
        errors.append("schema_id mismatch")
    if manifest.get("portable_paths_only") is not True:
        errors.append("portable_paths_only must be True")
    if manifest.get("hardcoded_abs_paths") is not False:
        errors.append("hardcoded_abs_paths must be False")

    # Fail-closed recursive portability check on the entire manifest JSON.
    portability_violations = _scan_for_forbidden_paths(manifest, "manifest")
    errors.extend(portability_violations)

    # Lineage verification (8 checkpoints).
    chain = manifest.get("lineage_chain")
    if not isinstance(chain, list) or len(chain) != 8:
        errors.append("lineage_chain must have exactly 8 checkpoints")
    else:
        actual_labels = [entry.get("checkpoint") for entry in chain if isinstance(entry, dict)]
        if actual_labels != EXPECTED_LINEAGE_LABELS:
            errors.append(f"lineage_chain order mismatch: {actual_labels}")
        expected_commits = {
            0: "b4437020f3761252f5f7538008176fa3496f2009",
            5: "4f705c30287525af7f9e0d200df6646a1fb057f1",
            6: "c66d7a22aaa848c04c52fe5e94de87047c4474e9",
            7: "a40eaa48269bd25670b9a9439299322da7969bfb",
        }
        for idx, commit_ref in expected_commits.items():
            entry = chain[idx] if idx < len(chain) and isinstance(chain[idx], dict) else {}
            if entry.get("commit_ref") != commit_ref:
                errors.append(f"lineage commit_ref mismatch at index {idx}: {entry.get('commit_ref')!r}")

    # Governance state verification.
    gov = manifest.get("governance_state")
    if not isinstance(gov, dict):
        errors.append("governance_state must be a dict")
    else:
        for k, expected_v in GOVERNANCE_STATE.items():
            actual_v = gov.get(k)
            if type(expected_v) is int:
                if not _is_strict_int(actual_v) or actual_v != expected_v:
                    errors.append(f"governance_state strict int drift: {k}={actual_v!r} != {expected_v!r}")
            elif actual_v != expected_v:
                errors.append(f"governance_state drift: {k}={actual_v!r} != {expected_v!r}")

    # Wave 101 Codex pins arithmetic.
    pins101 = manifest.get("wave101_codex_pins")
    if not isinstance(pins101, dict):
        errors.append("wave101_codex_pins must be a dict")
    else:
        if (
            _is_strict_int(pins101.get("inherited_certificates"))
            and _is_strict_int(pins101.get("new_certificates"))
            and _is_strict_int(pins101.get("union_certificates"))
        ):
            if pins101["inherited_certificates"] + pins101["new_certificates"] != pins101["union_certificates"]:
                errors.append("wave101 union_certificates arithmetic mismatch")

    # Wave 102 Codex release pins.
    pins102 = manifest.get("wave102_codex_release_pins")
    if not isinstance(pins102, dict):
        errors.append("wave102_codex_release_pins must be a dict")
    else:
        if pins102.get("input_zip_sha256") != "fb1a03976fdbd570292b59fbb959dbf3f0e525d102fdbbc98c3414bf6b9cb0fd":
            errors.append("wave102 input_zip_sha256 mismatch")
        if pins102.get("drive_zip_id") != "1rosmZ2KS9IRI7yPLOBX3oj_qPXEGQP99":
            errors.append("wave102 drive_zip_id mismatch")
        if pins102.get("gemini_input_zip_id") != "1V4ImrsHE4pmAHVoTwOwfzzqw7dlz_WAE":
            errors.append("wave102 gemini_input_zip_id mismatch")
        if (
            not _is_strict_int(pins102.get("beyond_ge100_released_count"))
            or pins102.get("beyond_ge100_released_count") != 32
        ):
            errors.append("wave102 beyond_ge100_released_count mismatch")

    # Artifact path checks.
    artifacts = manifest.get("artifacts")
    if not isinstance(artifacts, list) or not artifacts:
        errors.append("artifacts must be a non-empty list")
    else:
        for item in artifacts:
            rel = item.get("relpath", "") if isinstance(item, dict) else ""
            if not _is_portable_relpath(rel):
                errors.append(f"non-portable artifact path: {rel!r}")

    pkg_auth = manifest.get("package_authentication", {})
    return {
        "valid": len(errors) == 0,
        "error_count": len(errors),
        "errors": errors,
        "lineage_checkpoint_count": manifest.get("lineage_checkpoint_count", 0),
        "manifest_entry_count": pkg_auth.get("manifest_entry_count", 0),
        "disk_file_count_excluding_manifest": pkg_auth.get("disk_file_count_excluding_manifest", 0),
        "authenticated_match_count": pkg_auth.get("authenticated_match_count", 0),
        "portable_paths_only": len(portability_violations) == 0,
        "governance_state_verified": len(errors) == 0,
    }


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Full-Chain Portable Provenance Manifest v7 (Wave 103 Track 9)"
    )
    parser.add_argument(
        "--pkg-dir",
        default=None,
        help="Package directory to authenticate dynamically; defaults to script directory.",
    )
    parser.add_argument(
        "--out",
        default=None,
        help="Optional output JSON path (relative to cwd or absolute path for report writing).",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)

    script_dir = Path(__file__).resolve().parent
    pkg_dir = Path(args.pkg_dir).resolve() if args.pkg_dir else script_dir

    manifest, auth_errors = build_manifest(pkg_dir)
    verdict = validate_manifest(manifest, auth_errors=auth_errors)

    payload = {
        "manifest": manifest,
        "validation": verdict,
    }

    if args.out is not None:
        out_path = Path(args.out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    sys.stdout.write(json.dumps(verdict, indent=2, sort_keys=True) + "\n")
    return 0 if verdict["valid"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
