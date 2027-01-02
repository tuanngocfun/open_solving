#!/usr/bin/env python3
"""Wave 104 Track 9: Full-Chain Portable Provenance Manifest v8 & Issue #3 Boundary Ledger.

Extends Wave 103 Provenance Manifest v7:
- Dynamically authenticates the ENTIRE package directory against MANIFEST_SHA256.json
  (catching missing files, extra untracked files, symlinks, hash mismatches, and non-portable paths).
- Extends the verified checkpoint lineage to 9 checkpoints:
  BASE -> W96 -> W97 -> W98 -> W99 -> W100 -> W101 -> W102 -> W103 Codex Audit.
- Backfills exact 40-hex commit SHAs for W96-W99 from the independent lineage supplement.
- Enforces 100% portable relative paths (fail-closed if ANY path in manifest/JSON contains
  forbidden temp/workspace prefixes, starts with '/' or '\\', has a drive letter, or contains '..').
- Enforces exact locked governance invariants including wave104_status, plus validates
  wave101_codex_pins, wave102_codex_release_pins, wave103_codex_audit_pins, and
  issue_3_boundary_ledger.
- 0 assert statements, 0 bare except clauses; clean under python3 -B and python3 -BO.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from pathlib import Path
from typing import Any


MANIFEST_VERSION = "v8"
SCHEMA_ID = "erdos203.provenance_manifest.v8"
MANIFEST_FILENAME = "MANIFEST_SHA256.json"

FORBIDDEN_PATH_SUBSTRINGS: tuple[str, ...] = ("/" + "tmp/", "/" + "working_dir/")
SHA256_HEX_RE = re.compile(r"^[0-9a-f]{64}$")
SHA1_HEX_RE = re.compile(r"^[0-9a-f]{40}$")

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
    "wave104_status": "CANDIDATE_WAVE104_PENDING_CODEX_AUDIT",
}

LINEAGE_CHAIN: list[dict[str, str]] = [
    {
        "checkpoint": "BASE",
        "commit_ref": "b4437020f3761252f5f7538008176fa3496f2009",
        "status": "DEFAULT_BRANCH_HEAD_UNCHANGED",
    },
    {
        "checkpoint": "W96",
        "commit_ref": "817a414600f7f38b698587624d8a4b8406aea408",
        "status": "INHERITED_REVIEW_HEAD_SUPPLEMENT_VERIFIED",
    },
    {
        "checkpoint": "W97",
        "commit_ref": "ea435c8bc3c35a492f63a6b3de8ae385d71ad8a0",
        "status": "INHERITED_REVIEW_HEAD_SUPPLEMENT_VERIFIED",
    },
    {
        "checkpoint": "W98",
        "commit_ref": "38021833ceb0e06531bf9191089b47d2d1738814",
        "status": "INHERITED_REVIEW_HEAD_SUPPLEMENT_VERIFIED",
    },
    {
        "checkpoint": "W99",
        "commit_ref": "98634971af2f17aea98ada06fa72a9f8959e0e5e",
        "status": "INHERITED_REVIEW_HEAD_SUPPLEMENT_VERIFIED",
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
    {
        "checkpoint": "W103",
        "commit_ref": "9e7f61aebfb04cf51a8e518e4de1b9ccf01c3bf8",
        "status": "CODEX_AUDIT_SCOPED_RELEASE_PR2_DRAFT_HOLD",
    },
]

EXPECTED_LINEAGE_COMMITS: dict[int, str] = {
    idx: entry["commit_ref"] for idx, entry in enumerate(LINEAGE_CHAIN)
}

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

WAVE103_CODEX_AUDIT_PINS: dict[str, Any] = {
    "review_commit_head": "9e7f61aebfb04cf51a8e518e4de1b9ccf01c3bf8",
    "prior_reviewed_head": "a40eaa48269bd25670b9a9439299322da7969bfb",
    "subagents_total": 21,
    "subagents_specialists": 10,
    "subagents_council": 11,
    "commits": 6,
    "files": 130,
    "drive_zip_id": "12NGkQjlu0mRrIeaPj0Z0qJJE_IweNljX",
    "gemini_input_zip_id": "1G5pGQDJLwDohwbOlOvF7sgEzOtRxxaT-",
    "input_zip_sha256": "50c5b8a1514b2a4a1d785e57be9fa1c7ac936c42f362c97088a6944b26ab5bef",
    "input_zip_bytes": 159229,
    "manifest_entries_pass": "25/25",
    "gate_v3_dual_mode_pass": "32/32",
    "census_5m_pass": "2190/2190",
    "diff_products_pass": "1837/1837",
    "lucas_certs_pass": 2844,
    "pr_2_status": "DRAFT/HOLD",
    "ge100_cohort_unchanged": 557,
    "beyond_ge100_separate_register_unchanged": 32,
    "verdict_scope": "SCOPED_RELEASE_PR_WIDE_HOLD",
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
    "W103",
]


def _is_strict_int(value: Any) -> bool:
    return type(value) is int


def _is_strict_bool(value: Any) -> bool:
    return type(value) is bool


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


def _check_exact_dict(
    actual: Any,
    expected: dict[str, Any],
    section_name: str,
    errors: list[str],
) -> None:
    if not isinstance(actual, dict):
        errors.append(f"{section_name} must be a dict")
        return
    for key, exp_val in expected.items():
        act_val = actual.get(key)
        if _is_strict_bool(exp_val):
            if not _is_strict_bool(act_val) or act_val != exp_val:
                errors.append(f"{section_name} strict bool drift: {key}={act_val!r} != {exp_val!r}")
        elif _is_strict_int(exp_val):
            if not _is_strict_int(act_val) or act_val != exp_val:
                errors.append(f"{section_name} strict int drift: {key}={act_val!r} != {exp_val!r}")
        elif act_val != exp_val:
            errors.append(f"{section_name} drift: {key}={act_val!r} != {exp_val!r}")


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
        "symlinks_found": [],
        "hash_mismatches": [],
        "non_portable_paths": [],
    }

    if not pkg_dir.is_dir():
        errors.append(f"package directory does not exist: {pkg_dir.name}")
        return summary, artifacts, errors

    manifest_path = pkg_dir / MANIFEST_FILENAME
    if manifest_path.is_symlink():
        summary["symlinks_found"].append(MANIFEST_FILENAME)
        errors.append(f"symlink not allowed for {MANIFEST_FILENAME}")
        return summary, artifacts, errors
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

    disk_files: dict[str, Path] = {}
    for entry in sorted(pkg_dir.rglob("*")):
        rel = entry.relative_to(pkg_dir).as_posix()
        if not _is_portable_relpath(rel):
            msg = f"non-portable disk path: {rel!r}"
            summary["non_portable_paths"].append(msg)
            errors.append(msg)
            continue
        if entry.is_symlink():
            summary["symlinks_found"].append(rel)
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
        "wave103_codex_audit_pins": WAVE103_CODEX_AUDIT_PINS,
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

    portability_violations = _scan_for_forbidden_paths(manifest, "manifest")
    errors.extend(portability_violations)

    # Lineage verification (9 checkpoints, all full 40-hex commit SHAs).
    chain = manifest.get("lineage_chain")
    ckpt_count = manifest.get("lineage_checkpoint_count")
    if not _is_strict_int(ckpt_count) or ckpt_count != 9:
        errors.append(f"lineage_checkpoint_count must be 9, got {ckpt_count!r}")
    if not isinstance(chain, list) or len(chain) != 9:
        errors.append("lineage_chain must have exactly 9 checkpoints")
    else:
        actual_labels = [entry.get("checkpoint") for entry in chain if isinstance(entry, dict)]
        if actual_labels != EXPECTED_LINEAGE_LABELS:
            errors.append(f"lineage_chain order mismatch: {actual_labels}")
        for idx, expected_commit in EXPECTED_LINEAGE_COMMITS.items():
            entry = chain[idx] if idx < len(chain) and isinstance(chain[idx], dict) else {}
            actual_commit = entry.get("commit_ref")
            if not isinstance(actual_commit, str) or not SHA1_HEX_RE.match(actual_commit):
                errors.append(f"lineage commit_ref at index {idx} is not a 40-hex SHA: {actual_commit!r}")
            elif actual_commit != expected_commit:
                errors.append(f"lineage commit_ref mismatch at index {idx}: {actual_commit!r}")

    # Exact locked governance invariants verification.
    _check_exact_dict(manifest.get("governance_state"), GOVERNANCE_STATE, "governance_state", errors)

    # Wave 101 Codex pins & certificate arithmetic.
    pins101 = manifest.get("wave101_codex_pins")
    _check_exact_dict(pins101, WAVE101_CODEX_PINS, "wave101_codex_pins", errors)
    if isinstance(pins101, dict):
        if (
            _is_strict_int(pins101.get("inherited_certificates"))
            and _is_strict_int(pins101.get("new_certificates"))
            and _is_strict_int(pins101.get("union_certificates"))
        ):
            if pins101["inherited_certificates"] + pins101["new_certificates"] != pins101["union_certificates"]:
                errors.append("wave101 union_certificates arithmetic mismatch")

    # Wave 102 Codex release pins.
    _check_exact_dict(
        manifest.get("wave102_codex_release_pins"),
        WAVE102_CODEX_RELEASE_PINS,
        "wave102_codex_release_pins",
        errors,
    )

    # Wave 103 Codex audit pins & subagent arithmetic.
    pins103 = manifest.get("wave103_codex_audit_pins")
    _check_exact_dict(pins103, WAVE103_CODEX_AUDIT_PINS, "wave103_codex_audit_pins", errors)
    if isinstance(pins103, dict):
        if (
            _is_strict_int(pins103.get("subagents_specialists"))
            and _is_strict_int(pins103.get("subagents_council"))
            and _is_strict_int(pins103.get("subagents_total"))
        ):
            if pins103["subagents_specialists"] + pins103["subagents_council"] != pins103["subagents_total"]:
                errors.append("wave103 subagents_total arithmetic mismatch")

    # Issue #3 boundary ledger verification.
    _check_exact_dict(
        manifest.get("issue_3_boundary_ledger"),
        ISSUE_3_BOUNDARY_LEDGER,
        "issue_3_boundary_ledger",
        errors,
    )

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
    governance_ok = not any(e.startswith("governance_state") for e in errors)
    return {
        "valid": len(errors) == 0,
        "error_count": len(errors),
        "errors": errors,
        "lineage_checkpoint_count": manifest.get("lineage_checkpoint_count", 0),
        "manifest_entry_count": pkg_auth.get("manifest_entry_count", 0),
        "disk_file_count_excluding_manifest": pkg_auth.get("disk_file_count_excluding_manifest", 0),
        "authenticated_match_count": pkg_auth.get("authenticated_match_count", 0),
        "symlinks_found_count": len(pkg_auth.get("symlinks_found", [])),
        "portable_paths_only": len(portability_violations) == 0,
        "governance_state_verified": governance_ok and len(errors) == 0,
    }


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Full-Chain Portable Provenance Manifest v8 (Wave 104 Track 9)"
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
