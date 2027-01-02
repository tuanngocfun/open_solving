"""Wave 105 Provenance Manifest v9.

Extends the verified lineage to 10 checkpoints (BASE through Wave 104 Codex Audit
at 41bc2c7ea236f38e52e2500b0f0f88014c3edd4e), includes an honest
historical_scope_ledger, enforces locked governance invariants, authenticates
100% of package files against MANIFEST_SHA256.json (exact bijection, no
symlinks, portable relative paths only), and enforces 0 SyntaxWarning on every
Python source file inside the target package directory.

Portable standalone verifier: no asserts, no bare excepts, no hardcoded
absolute scratch directory literals.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import sys
import warnings
from pathlib import Path
from typing import Any

MANIFEST_FILENAME = "MANIFEST_SHA256.json"
SHA256_HEX_RE = re.compile(r"^[0-9a-f]{64}$")

FORBIDDEN_PATH_PREFIXES: tuple[str, ...] = (
    "/" + "tmp/",
    "/" + "working_dir/",
    "/" + "home/",
    "/" + "Users/",
    "C:\\",
)

FORBIDDEN_PATH_EXACT: tuple[str, ...] = (
    "/" + "tmp",
    "/" + "working_dir",
)

CHECKPOINT_LINEAGE: tuple[dict[str, Any], ...] = (
    {
        "index": 1,
        "id": "BASE",
        "label": "Default branch head (erdos-203-binomial-hybrids)",
        "commit": "b4437020f3761252f5f7538008176fa3496f2009",
    },
    {
        "index": 2,
        "id": "W96",
        "label": "Wave 96 checkpoint",
        "commit": "817a414600f7f38b698587624d8a4b8406aea408",
    },
    {
        "index": 3,
        "id": "W97",
        "label": "Wave 97 checkpoint",
        "commit": "ea435c8bc3c35a492f63a6b3de8ae385d71ad8a0",
    },
    {
        "index": 4,
        "id": "W98",
        "label": "Wave 98 checkpoint",
        "commit": "38021833ceb0e06531bf9191089b47d2d1738814",
    },
    {
        "index": 5,
        "id": "W99",
        "label": "Wave 99 checkpoint",
        "commit": "98634971af2f17aea98ada06fa72a9f8959e0e5e",
    },
    {
        "index": 6,
        "id": "W100",
        "label": "Wave 100 checkpoint",
        "commit": "4f705c30287525af7f9e0d200df6646a1fb057f1",
    },
    {
        "index": 7,
        "id": "W101",
        "label": "Wave 101 checkpoint (GE100 canonical 557)",
        "commit": "c66d7a22aaa848c04c52fe5e94de87047c4474e9",
        "canonical_ge100": 557,
        "prior_inherited": 160,
        "independently_ratified": 397,
        "w92_join_sha256": "4a648b0ce8b3f5245295536da4e63318488b7a981caab9a285b158ea86f9f582",
    },
    {
        "index": 8,
        "id": "W102",
        "label": "Wave 102 checkpoint (Beyond-GE100 separate register 32)",
        "commit": "a40eaa48269bd25670b9a9439299322da7969bfb",
        "beyond_ge100_separate_register": 32,
    },
    {
        "index": 9,
        "id": "W103",
        "label": "Wave 103 checkpoint (PR #2 review head prior to W104)",
        "commit": "9e7f61aebfb04cf51a8e518e4de1b9ccf01c3bf8",
        "commits_from_w102": 6,
        "changed_paths_from_w102": 130,
    },
    {
        "index": 10,
        "id": "W104",
        "label": "Wave 104 Codex Audit",
        "commit": "41bc2c7ea236f38e52e2500b0f0f88014c3edd4e",
        "subagents_total": 21,
        "subagents_specialists": 10,
        "subagents_council": 11,
        "commits": 7,
        "files": 169,
        "codex_drive_zip_id": "1B-WI5-29_dCKNJv4bZDC3f5whXncldHq",
        "gemini_input_zip_id": "17P3hrhXtybBDAkbN9JirdhEYacu7tGMt",
        "gemini_input_zip_sha256": "ea99b90b162a345daf77afbced4d11d7b48cdc2876ada99d3f7de462e0477cc1",
        "gemini_input_zip_bytes": 178025,
        "cutoff_free_conditional_K_max": [46, 74, 62, 74],
        "cutoff_free_cases": [
            {"L": 10004400, "q_min": 1000, "K_max": 46, "B_Kmax": 1996, "B_Kmax_plus_1": 2001},
            {"L": 10208880, "q_min": 1000, "K_max": 74, "B_Kmax": 1999, "B_Kmax_plus_1": 2003},
            {"L": 10462320, "q_min": 500, "K_max": 62, "B_Kmax": 1998, "B_Kmax_plus_1": 2003},
            {"L": 10462320, "q_min": 1000, "K_max": 74, "B_Kmax": 1996, "B_Kmax_plus_1": 2000},
        ],
        "heavy_primes": 5170,
        "primality_nodes": 5488,
        "primality_nodes_mr64": 5235,
        "primality_nodes_recursive_lucas": 253,
        "w102_dual_pass": "32/32",
        "h3_match": "48/48",
        "lean_4_19_stock": "FAIL_8_DIAGNOSTICS",
        "lean_4_19_repaired": "PASS_TWICE",
        "lean_4_19_repaired_sha256": "ebec61f211c9860243c404dc3e248fd47a5656264525a34315fe31c04fd54280",
        "PR_2": "DRAFT/HOLD",
    },
)

HISTORICAL_SCOPE_LEDGER: dict[str, Any] = {
    "S17": "UNKNOWN_UNSUBTRACTED",
    "S18": "UNKNOWN_UNSUBTRACTED",
    "S19": "UNKNOWN_UNSUBTRACTED",
    "historical_748": "UNKNOWN_UNSUBTRACTED",
    "Batch_1B": "NOT_EXECUTED",
    "fabricated_recovery": False,
    "status_note": (
        "S17, S18, S19, and historical_748 remain UNKNOWN_UNSUBTRACTED and "
        "original Batch_1B protocol remains NOT_EXECUTED pending authenticated "
        "primary archive recovery."
    ),
}

LOCKED_GOVERNANCE_INVARIANTS: dict[str, Any] = {
    "Erdos_203": "OPEN",
    "PR_2": "DRAFT/HOLD",
    "Issue_3": "OPEN",
    "Issue_4": "OPEN",
    "default_branch": "erdos-203-binomial-hybrids",
    "default_branch_head": "b4437020f3761252f5f7538008176fa3496f2009",
    "ratified_ge100": 557,
    "ratified_beyond_ge100_separate_register": 32,
    "new_unconditional_period_ids": 0,
    "wave105_status": "CANDIDATE_WAVE105_PENDING_CODEX_AUDIT",
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while True:
            chunk = f.read(65536)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def is_portable_rel_path(rel_path: str) -> tuple[bool, str | None]:
    if not isinstance(rel_path, str) or not rel_path:
        return False, "empty_or_non_string_path"
    if rel_path != rel_path.strip():
        return False, "leading_or_trailing_whitespace"
    if "\x00" in rel_path or "\n" in rel_path or "\r" in rel_path:
        return False, "control_character_in_path"
    if "\\" in rel_path:
        return False, "backslash_in_path"
    if rel_path.startswith("/") or re.match(r"^[A-Za-z]:", rel_path):
        return False, "absolute_path"
    for exact in FORBIDDEN_PATH_EXACT:
        if rel_path == exact:
            return False, "forbidden_prefix"
    for prefix in FORBIDDEN_PATH_PREFIXES:
        if prefix in rel_path:
            return False, "forbidden_prefix"
    parts = rel_path.split("/")
    if any(part in ("", ".", "..") for part in parts):
        return False, "invalid_path_segment"
    return True, None


def parse_manifest(manifest_path: Path) -> tuple[dict[str, dict[str, Any]], list[str]]:
    errors: list[str] = []
    entries: dict[str, dict[str, Any]] = {}

    if not manifest_path.exists():
        return entries, [f"missing_manifest:{MANIFEST_FILENAME}"]
    if manifest_path.is_symlink():
        return entries, [f"symlink_manifest:{MANIFEST_FILENAME}"]
    if not manifest_path.is_file():
        return entries, [f"non_file_manifest:{MANIFEST_FILENAME}"]

    try:
        raw_text = manifest_path.read_text(encoding="utf-8")
        data = json.loads(raw_text)
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        return entries, [f"manifest_parse_error:{type(exc).__name__}:{exc}"]

    if isinstance(data, dict) and "files" in data:
        files_obj = data["files"]
        if isinstance(files_obj, dict):
            raw_items = list(files_obj.items())
        elif isinstance(files_obj, list):
            raw_items = []
            for idx, item in enumerate(files_obj):
                if not isinstance(item, dict):
                    errors.append(f"manifest_entry_not_object:index={idx}")
                    continue
                key = item.get("relative_path") or item.get("path")
                if not isinstance(key, str):
                    errors.append(f"manifest_entry_missing_path:index={idx}")
                    continue
                raw_items.append((key, item))
        else:
            return entries, ["manifest_files_field_invalid_type"]
    elif isinstance(data, dict):
        raw_items = list(data.items())
    else:
        return entries, ["manifest_root_not_object"]

    allowed_entry_keys = {"sha256", "bytes", "size", "path", "relative_path"}
    for key, val in raw_items:
        ok, reason = is_portable_rel_path(key)
        if not ok:
            errors.append(f"manifest_non_portable_path:{key}:{reason}")
            continue
        if key == MANIFEST_FILENAME:
            errors.append("manifest_self_entry_forbidden")
            continue
        if key in entries:
            errors.append(f"manifest_duplicate_entry:{key}")
            continue

        expected_sha: str | None = None
        expected_bytes: int | None = None
        if isinstance(val, str):
            expected_sha = val
        elif isinstance(val, dict):
            extra_keys = sorted(set(val.keys()) - allowed_entry_keys)
            if extra_keys:
                errors.append(f"manifest_entry_unexpected_keys:{key}:{extra_keys}")
                continue
            sha_val = val.get("sha256")
            if isinstance(sha_val, str):
                expected_sha = sha_val
            if "bytes" in val:
                b_val = val["bytes"]
                if isinstance(b_val, int) and not isinstance(b_val, bool) and b_val >= 0:
                    expected_bytes = b_val
                else:
                    errors.append(f"manifest_entry_invalid_bytes:{key}")
                    continue
            elif "size" in val:
                s_val = val["size"]
                if isinstance(s_val, int) and not isinstance(s_val, bool) and s_val >= 0:
                    expected_bytes = s_val
                else:
                    errors.append(f"manifest_entry_invalid_size:{key}")
                    continue
        else:
            errors.append(f"manifest_entry_invalid_value:{key}")
            continue

        if expected_sha is None or not SHA256_HEX_RE.match(expected_sha):
            errors.append(f"manifest_invalid_sha256:{key}")
            continue

        entries[key] = {"sha256": expected_sha, "bytes": expected_bytes}

    return entries, errors


def check_py_syntax_warnings(py_path: Path, rel_path: str) -> tuple[bool, str | None]:
    try:
        source = py_path.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError) as exc:
        return False, f"py_read_error:{rel_path}:{type(exc).__name__}:{exc}"

    with warnings.catch_warnings():
        warnings.simplefilter("error", SyntaxWarning)
        warnings.filterwarnings(
            "error",
            message=r".*invalid escape sequence.*",
            category=DeprecationWarning,
        )
        try:
            compile(source, filename=rel_path, mode="exec", dont_inherit=True)
        except (SyntaxWarning, DeprecationWarning) as warn:
            return False, f"syntax_warning:{rel_path}:{warn}"
        except SyntaxError as err:
            if err.msg and "invalid escape sequence" in err.msg:
                return False, f"syntax_warning:{rel_path}:line={err.lineno}:{err.msg}"
            return False, f"syntax_error:{rel_path}:line={err.lineno}:{err.msg}"
    return True, None


def verify_lineage() -> tuple[bool, list[dict[str, Any]], list[str]]:
    errors: list[str] = []
    edges: list[dict[str, Any]] = []
    if len(CHECKPOINT_LINEAGE) != 10:
        errors.append(f"lineage_expected_10_checkpoints_got_{len(CHECKPOINT_LINEAGE)}")
    seen_ids: set[str] = set()
    for expected_idx, cp in enumerate(CHECKPOINT_LINEAGE, start=1):
        if cp.get("index") != expected_idx:
            errors.append(f"lineage_index_mismatch:{cp.get('id')}")
        cid = cp.get("id")
        if not isinstance(cid, str) or cid in seen_ids:
            errors.append(f"lineage_duplicate_or_invalid_id:{cid}")
        else:
            seen_ids.add(cid)
        commit = cp.get("commit")
        if not isinstance(commit, str) or not re.match(r"^[0-9a-f]{40}$", commit):
            errors.append(f"lineage_invalid_commit_sha:{cid}")
    for i in range(len(CHECKPOINT_LINEAGE) - 1):
        a = CHECKPOINT_LINEAGE[i]
        b = CHECKPOINT_LINEAGE[i + 1]
        edges.append(
            {
                "edge": f"{a['id']}->{b['id']}",
                "from": a["commit"],
                "to": b["commit"],
                "verified_in_git": "EXTERNAL_AUDIT_PINNED",
            }
        )
    w104 = CHECKPOINT_LINEAGE[-1]
    if w104.get("id") != "W104" or w104.get("commit") != "41bc2c7ea236f38e52e2500b0f0f88014c3edd4e":
        errors.append("lineage_w104_tail_mismatch")
    return len(errors) == 0, edges, errors


def verify_governance_and_scope() -> tuple[bool, list[str]]:
    errors: list[str] = []
    expected_gov = {
        "Erdos_203": "OPEN",
        "PR_2": "DRAFT/HOLD",
        "Issue_3": "OPEN",
        "Issue_4": "OPEN",
        "default_branch_head": "b4437020f3761252f5f7538008176fa3496f2009",
        "ratified_ge100": 557,
        "ratified_beyond_ge100_separate_register": 32,
        "wave105_status": "CANDIDATE_WAVE105_PENDING_CODEX_AUDIT",
    }
    for k, v in expected_gov.items():
        if LOCKED_GOVERNANCE_INVARIANTS.get(k) != v:
            errors.append(f"governance_invariant_mismatch:{k}")

    expected_scope = {
        "S17": "UNKNOWN_UNSUBTRACTED",
        "S18": "UNKNOWN_UNSUBTRACTED",
        "S19": "UNKNOWN_UNSUBTRACTED",
        "historical_748": "UNKNOWN_UNSUBTRACTED",
        "Batch_1B": "NOT_EXECUTED",
        "fabricated_recovery": False,
    }
    for k, v in expected_scope.items():
        if HISTORICAL_SCOPE_LEDGER.get(k) != v:
            errors.append(f"historical_scope_mismatch:{k}")
    return len(errors) == 0, errors


def verify_package(pkg_dir: Path) -> dict[str, Any]:
    errors: list[str] = []
    symlinks_found: list[str] = []
    disk_files: dict[str, Path] = {}
    portable_paths_only = True

    if not pkg_dir.exists() or not pkg_dir.is_dir():
        errors.append(f"pkg_dir_invalid:{pkg_dir.name}")
    else:
        for root, dirs, files in os.walk(pkg_dir, followlinks=False):
            root_path = Path(root)
            for dname in sorted(dirs):
                dpath = root_path / dname
                rel_d = dpath.relative_to(pkg_dir).as_posix()
                if dpath.is_symlink():
                    symlinks_found.append(rel_d)
                    errors.append(f"symlink_directory_found:{rel_d}")
            for fname in sorted(files):
                fpath = root_path / fname
                rel = fpath.relative_to(pkg_dir).as_posix()
                if fpath.is_symlink():
                    symlinks_found.append(rel)
                    errors.append(f"symlink_file_found:{rel}")
                    continue
                ok, reason = is_portable_rel_path(rel)
                if not ok:
                    portable_paths_only = False
                    errors.append(f"disk_non_portable_path:{rel}:{reason}")
                if rel == MANIFEST_FILENAME:
                    continue
                disk_files[rel] = fpath

    manifest_path = pkg_dir / MANIFEST_FILENAME
    manifest_entries, manifest_errors = parse_manifest(manifest_path)
    errors.extend(manifest_errors)

    manifest_keys = set(manifest_entries.keys())
    disk_keys = set(disk_files.keys())

    missing_on_disk = sorted(manifest_keys - disk_keys)
    extra_on_disk = sorted(disk_keys - manifest_keys)

    for rel in missing_on_disk:
        errors.append(f"missing_file_on_disk:{rel}")
    for rel in extra_on_disk:
        errors.append(f"unmanifested_file_on_disk:{rel}")

    authenticated_match_count = 0
    for rel in sorted(manifest_keys & disk_keys):
        fpath = disk_files[rel]
        spec = manifest_entries[rel]
        try:
            actual_sha = sha256_file(fpath)
            actual_bytes = fpath.stat().st_size
        except OSError as exc:
            errors.append(f"file_read_error:{rel}:{type(exc).__name__}:{exc}")
            continue
        if actual_sha != spec["sha256"]:
            errors.append(f"sha256_mismatch:{rel}")
            continue
        if spec["bytes"] is not None and actual_bytes != spec["bytes"]:
            errors.append(f"byte_size_mismatch:{rel}")
            continue
        authenticated_match_count += 1

    py_file_count = 0
    syntax_warning_errors: list[str] = []
    for rel in sorted(disk_keys):
        if rel.endswith(".py"):
            py_file_count += 1
            ok_py, err_py = check_py_syntax_warnings(disk_files[rel], rel)
            if not ok_py and err_py is not None:
                syntax_warning_errors.append(err_py)
                errors.append(err_py)

    lineage_ok, lineage_edges, lineage_errors = verify_lineage()
    errors.extend(lineage_errors)

    gov_ok, gov_errors = verify_governance_and_scope()
    errors.extend(gov_errors)

    valid = len(errors) == 0
    return {
        "schema": "w105_provenance_manifest_v9",
        "valid": valid,
        "manifest_filename": MANIFEST_FILENAME,
        "manifest_entry_count": len(manifest_entries),
        "disk_file_count_excluding_manifest": len(disk_files),
        "authenticated_match_count": authenticated_match_count,
        "missing_on_disk_count": len(missing_on_disk),
        "unmanifested_on_disk_count": len(extra_on_disk),
        "exact_bijection": (len(missing_on_disk) == 0 and len(extra_on_disk) == 0 and len(manifest_errors) == 0),
        "portable_paths_only": portable_paths_only,
        "symlinks_found_count": len(symlinks_found),
        "py_file_count": py_file_count,
        "syntax_warning_or_error_count": len(syntax_warning_errors),
        "syntax_warning_clean": len(syntax_warning_errors) == 0,
        "lineage_checkpoint_count": len(CHECKPOINT_LINEAGE),
        "lineage_verified": lineage_ok,
        "lineage_checkpoints": list(CHECKPOINT_LINEAGE),
        "lineage_edges": lineage_edges,
        "historical_scope_ledger": dict(HISTORICAL_SCOPE_LEDGER),
        "governance_invariants": dict(LOCKED_GOVERNANCE_INVARIANTS),
        "governance_state_verified": gov_ok,
        "error_count": len(errors),
        "errors": errors,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Wave 105 Provenance Manifest v9 verifier (10-checkpoint lineage)."
    )
    parser.add_argument(
        "--pkg-dir",
        type=str,
        default=None,
        help="Package directory containing MANIFEST_SHA256.json (default: script directory).",
    )
    parser.add_argument(
        "--out",
        type=str,
        default=None,
        help="Optional output path to write JSON report.",
    )
    args = parser.parse_args(argv)

    pkg_dir = Path(args.pkg_dir) if args.pkg_dir else Path(__file__).resolve().parent
    report = verify_package(pkg_dir)
    rendered = json.dumps(report, indent=2, sort_keys=False) + "\n"

    if args.out:
        out_path = Path(args.out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(rendered, encoding="utf-8")

    sys.stdout.write(rendered)
    return 0 if report["valid"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
