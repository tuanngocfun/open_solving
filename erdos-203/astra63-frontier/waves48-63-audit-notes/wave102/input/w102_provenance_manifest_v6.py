#!/usr/bin/env python3
"""Wave 102 Track 10/10: Portable Provenance Manifest v6.

Fixes Codex Wave 101 finding: "hardcoded provenance CLI paths".
- 0 `assert` statements (safe under `python3 -B` and `python3 -BO`).
- 100% portable relative paths anchored to the script directory (or --base-dir).
- 7-checkpoint lineage chain: BASE -> W96 -> W97 -> W98 -> W99 -> W100 -> W101.
- Preserves all governance locks verbatim.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path
from typing import Any


MANIFEST_VERSION = "v6"
SCHEMA_ID = "erdos203.provenance_manifest.v6"

GOVERNANCE_LOCKS: dict[str, str] = {
    "Erdos_203": "OPEN",
    "PR_2": "DRAFT/HOLD",
    "Issue_3": "OPEN",
    "Issue_4": "OPEN",
    "Batch_1B_protocol": "NOT_EXECUTED",
    "ge100_finite_cohort": "557/557 RATIFIED",
}

LINEAGE_CHAIN: list[dict[str, str]] = [
    {
        "checkpoint": "BASE",
        "commit_ref": "b4437020...",
        "status": "LINEAGE_ANCHOR_PREFIX",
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

WAVE102_DIRECTION3_AUDIT_LOCKS: dict[str, Any] = {
    "beta11_h3_48_48_certificate": "HOLD",
    "all_k_step_2_unconditional": "HOLD",
    "source_relpath": "src/wave_63/w63_s6_beta11_h3_complete/complete_beta11_h3_47_48_and_cofactors.py",
    "blockers": [
        "P0-1 incompatible branch intersections (gcd instead of lcm)",
        "P0-2 wrong projective root ((1, -cq/bq) instead of (-cq/bq, 1))",
        "P0-3 repeated-factor term in RHS5 (i2 == i3)",
        "All-k Step 2 singular locus (p | r(2r+1)) and matrix reduction",
    ],
}

DEFAULT_TRACKED_RELPATHS: list[str] = [
    "w102_provenance_manifest_v6.py",
    "w102_redteam_gate_v2.py",
]


def _is_strict_int(value: Any) -> bool:
    return type(value) is int


def _is_portable_relpath(raw: str) -> bool:
    if not isinstance(raw, str) or not raw:
        return False
    if raw.startswith("/") or raw.startswith("\\"):
        return False
    if len(raw) >= 2 and raw[1] == ":" and raw[0].isalpha():
        return False
    parts = Path(raw).parts
    if ".." in parts:
        return False
    return True


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            digest.update(chunk)
    return digest.hexdigest()


def build_manifest(base_dir: Path, tracked_relpaths: list[str]) -> dict[str, Any]:
    artifacts: list[dict[str, Any]] = []
    for rel in sorted(dict.fromkeys(tracked_relpaths)):
        if not _is_portable_relpath(rel):
            raise ValueError(f"W102_PROV_NON_PORTABLE_PATH: {rel}")
        target = base_dir / rel
        if target.is_file():
            artifacts.append(
                {
                    "relpath": Path(rel).as_posix(),
                    "present": True,
                    "size_bytes": target.stat().st_size,
                    "sha256": _sha256_file(target),
                }
            )
        else:
            artifacts.append(
                {
                    "relpath": Path(rel).as_posix(),
                    "present": False,
                    "size_bytes": 0,
                    "sha256": None,
                }
            )

    manifest: dict[str, Any] = {
        "schema_id": SCHEMA_ID,
        "manifest_version": MANIFEST_VERSION,
        "portable_paths_only": True,
        "hardcoded_abs_paths": False,
        "lineage_checkpoint_count": len(LINEAGE_CHAIN),
        "lineage_chain": LINEAGE_CHAIN,
        "governance_locks": GOVERNANCE_LOCKS,
        "wave101_codex_pins": WAVE101_CODEX_PINS,
        "wave102_direction3_audit_locks": WAVE102_DIRECTION3_AUDIT_LOCKS,
        "artifacts": artifacts,
    }
    return manifest


def validate_manifest(manifest: dict[str, Any]) -> dict[str, Any]:
    errors: list[str] = []

    if manifest.get("manifest_version") != MANIFEST_VERSION:
        errors.append("manifest_version mismatch")
    if manifest.get("schema_id") != SCHEMA_ID:
        errors.append("schema_id mismatch")
    if manifest.get("portable_paths_only") is not True:
        errors.append("portable_paths_only must be True")
    if manifest.get("hardcoded_abs_paths") is not False:
        errors.append("hardcoded_abs_paths must be False")

    chain = manifest.get("lineage_chain")
    if not isinstance(chain, list) or len(chain) != 7:
        errors.append("lineage_chain must have exactly 7 checkpoints")
    else:
        expected_labels = ["BASE", "W96", "W97", "W98", "W99", "W100", "W101"]
        actual_labels = [entry.get("checkpoint") for entry in chain if isinstance(entry, dict)]
        if actual_labels != expected_labels:
            errors.append(f"lineage_chain order mismatch: {actual_labels}")
        w100 = chain[5] if len(chain) > 5 and isinstance(chain[5], dict) else {}
        w101 = chain[6] if len(chain) > 6 and isinstance(chain[6], dict) else {}
        if w100.get("commit_ref") != "4f705c30287525af7f9e0d200df6646a1fb057f1":
            errors.append("W100 commit_ref mismatch")
        if w101.get("commit_ref") != "c66d7a22aaa848c04c52fe5e94de87047c4474e9":
            errors.append("W101 commit_ref mismatch")

    locks = manifest.get("governance_locks")
    if not isinstance(locks, dict):
        errors.append("governance_locks must be a dict")
    else:
        for k, expected_v in GOVERNANCE_LOCKS.items():
            if locks.get(k) != expected_v:
                errors.append(f"governance lock drift: {k}={locks.get(k)!r} != {expected_v!r}")

    pins = manifest.get("wave101_codex_pins")
    if not isinstance(pins, dict):
        errors.append("wave101_codex_pins must be a dict")
    else:
        for int_key in (
            "input_zip_bytes",
            "zip_files_crc_pass",
            "new_certificates",
            "inherited_certificates",
            "union_certificates",
            "lucas_nodes",
            "lucas_primes",
            "exact_valuations",
            "sieve_trial_divisions",
            "cpp_center_assignments",
            "min_strict_margin",
            "max_strict_margin",
            "historical_unknown_unsubtracted",
            "batch_1b_ids_excluded_by_alt_proof",
        ):
            if not _is_strict_int(pins.get(int_key)):
                errors.append(f"strict int violation in pins.{int_key}")
        if (
            _is_strict_int(pins.get("inherited_certificates"))
            and _is_strict_int(pins.get("new_certificates"))
            and _is_strict_int(pins.get("union_certificates"))
        ):
            if pins["inherited_certificates"] + pins["new_certificates"] != pins["union_certificates"]:
                errors.append("union_certificates arithmetic mismatch")

    artifacts = manifest.get("artifacts")
    if not isinstance(artifacts, list) or not artifacts:
        errors.append("artifacts must be a non-empty list")
    else:
        for item in artifacts:
            rel = item.get("relpath", "") if isinstance(item, dict) else ""
            if not _is_portable_relpath(rel):
                errors.append(f"non-portable artifact path: {rel!r}")

    return {
        "valid": len(errors) == 0,
        "error_count": len(errors),
        "errors": errors,
        "lineage_checkpoint_count": manifest.get("lineage_checkpoint_count", 0),
        "governance_locks_verified": len(errors) == 0,
        "portable_paths_only": True,
    }


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Portable Provenance Manifest v6 (Wave 102 Track 10/10)"
    )
    parser.add_argument(
        "--base-dir",
        default=None,
        help="Optional base directory; defaults to the script's own directory.",
    )
    parser.add_argument(
        "--track",
        action="append",
        default=None,
        help="Relative path to include in manifest artifacts (repeatable).",
    )
    parser.add_argument(
        "--out",
        default=None,
        help="Optional relative output JSON path (resolved under base-dir).",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)

    script_dir = Path(__file__).resolve().parent
    base_dir = Path(args.base_dir).resolve() if args.base_dir else script_dir
    tracked = args.track if args.track else list(DEFAULT_TRACKED_RELPATHS)

    manifest = build_manifest(base_dir, tracked)
    verdict = validate_manifest(manifest)

    payload = {
        "manifest": manifest,
        "validation": verdict,
    }

    if args.out is not None:
        if not _is_portable_relpath(args.out):
            sys.stderr.write(f"ERROR: --out must be a portable relative path: {args.out}\n")
            return 2
        out_path = base_dir / args.out
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    sys.stdout.write(json.dumps(verdict, indent=2, sort_keys=True) + "\n")
    return 0 if verdict["valid"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
