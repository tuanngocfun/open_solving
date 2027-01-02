#!/usr/bin/env python3
"""Wave 107 Production Fail-Closed Master Gate (v2).

Stdlib-only, zero-assert, zero-bare-except, zero-exec/eval enforcement gate
implementing Codex PREFLIGHT.md item 6 (commit 86c9cfd00251509ea422f7da2655eb4b1c2336b9)
and Wave 106 council_gate.md (commit 8fe3586c3dde19ea56c2dbac2525bb12e5bdc358).
"""

from __future__ import annotations

import argparse
import ast
import hashlib
import json
import math
import os
import re
import stat
import subprocess
import sys
import tempfile
import warnings
import zipfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

GATE_SCHEMA = "w107_failclosed_gate_report_v2"
HEX64_RE = re.compile(r"^[0-9a-f]{64}$")
RATIONAL_RE = re.compile(r"^(0|[1-9][0-9]*)/([1-9][0-9]*)$")
LEAN_FORBIDDEN_RE = re.compile(r"\b(sorry|admit|unsafe|partial)\b")
LEAN_AXIOM_RE = re.compile(r"^\s*axiom\s+", re.MULTILINE)

# Distinct non-zero exit codes per failure class
RC_OK = 0
RC_CLI_OR_PATH = 10
RC_MANIFEST_MISSING_OR_EMPTY = 11
RC_MANIFEST_DUPLICATE_OR_MALFORMED = 12
RC_EXTERNAL_PIN_MISMATCH = 13
RC_MANIFEST_HASH_OR_COVERAGE = 14
RC_INVALID_PATH_OR_SYMLINK = 15
RC_ZIP_HYGIENE = 16
RC_PY_AST_HYGIENE = 17
RC_JSON_SCHEMA_OR_STRICT_INT = 18
RC_CPP_COMPILE_FAIL = 19
RC_CHILD_EXEC_FAIL = 20
RC_CHILD_TIMEOUT = 21
RC_OPTIMIZE_FLAG_OR_DUAL_MODE = 22
RC_FORGED_OR_INVALID_CHILD_JSON = 23
RC_LEAN_REQUIRED_OR_FAILED = 24

MANIFEST_JSON_NAME = "MANIFEST_SHA256.json"
MANIFEST_TXT_NAME = "MANIFEST_SHA256.txt"
MANIFEST_FILES = {MANIFEST_JSON_NAME, MANIFEST_TXT_NAME}

# Full coverage allowlist: NO SKIPPED_* categories. Any unexpected extension fails closed.
COVERED_EXTENSIONS = {
    ".py",
    ".cpp",
    ".cc",
    ".cxx",
    ".hpp",
    ".h",
    ".lean",
    ".json",
    ".md",
    ".txt",
    ".tsv",
    ".patch",
}

FORBIDDEN_ZIP_PARTS = {"__pycache__", ".git"}
FORBIDDEN_ZIP_SUFFIXES = {".pyc", ".pyo", ".so", ".dll", ".dylib", ".exe", ".bin"}
ELF_MAGIC = b"\x7fELF"
PE_MAGIC = b"MZ"
MACHO_MAGICS = (
    b"\xfe\xed\xfa\xce",
    b"\xfe\xed\xfa\xcf",
    b"\xce\xfa\xed\xfe",
    b"\xcf\xfa\xed\xfe",
    b"\xca\xfe\xba\xbe",
)

REQUIRED_CHILD_SEMANTIC_FIELDS = (
    "schema",
    "status",
    "verifier_kind",
    "optimize_flag",
    "witness_count",
    "exact_rational",
    "computed_sha256",
    "proof_scope",
    "strict_types_verified",
)

REQUIRED_CERT_STRICT_INT_FIELDS = (
    "witness_count",
    "prime_limit",
    "orbit_count",
    "anchor_count",
)


class GateFailure(Exception):
    """Structured fail-closed exception carrying exit code and error code."""

    def __init__(self, exit_code: int, error_code: str, detail: str) -> None:
        super().__init__(detail)
        self.exit_code = exit_code
        self.error_code = error_code
        self.detail = detail


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(65536)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def is_strict_int(value: Any) -> bool:
    return type(value) is int


def is_strict_bool(value: Any) -> bool:
    return type(value) is bool


def reject_json_constant(token: str) -> Any:
    raise GateFailure(
        RC_JSON_SCHEMA_OR_STRICT_INT,
        "json_nan_or_infinity",
        f"forbidden non-standard JSON constant: {token}",
    )


def unique_pairs_hook(pairs: List[Tuple[str, Any]], rc: int, err_code: str) -> Dict[str, Any]:
    obj: Dict[str, Any] = {}
    for key, val in pairs:
        if key in obj:
            raise GateFailure(rc, err_code, f"duplicate JSON key detected: {key!r}")
        obj[key] = val
    return obj


def load_strict_json(
    raw_text: str,
    context: str,
    dup_rc: int = RC_JSON_SCHEMA_OR_STRICT_INT,
    dup_code: str = "duplicate_json_key",
) -> Any:
    if not raw_text.strip():
        raise GateFailure(
            RC_MANIFEST_MISSING_OR_EMPTY if "MANIFEST" in context else RC_JSON_SCHEMA_OR_STRICT_INT,
            "empty_json_file",
            f"empty JSON content in {context}",
        )

    def _pairs(pairs: List[Tuple[str, Any]]) -> Dict[str, Any]:
        return unique_pairs_hook(pairs, dup_rc, dup_code)

    def _const(token: str) -> Any:
        if "MANIFEST" in context:
            raise GateFailure(
                RC_MANIFEST_DUPLICATE_OR_MALFORMED,
                "manifest_nan_or_infinity",
                f"forbidden JSON constant {token!r} in {context}",
            )
        return reject_json_constant(token)

    try:
        return json.loads(raw_text, object_pairs_hook=_pairs, parse_constant=_const)
    except GateFailure:
        raise
    except ValueError as exc:
        rc = RC_MANIFEST_DUPLICATE_OR_MALFORMED if "MANIFEST" in context else RC_JSON_SCHEMA_OR_STRICT_INT
        raise GateFailure(rc, "malformed_json", f"malformed JSON in {context}: {exc}") from exc


def validate_rel_path(rel_path: str, rc: int, code: str, context: str) -> str:
    if not isinstance(rel_path, str) or not rel_path:
        raise GateFailure(rc, code, f"empty or non-string path in {context}")
    if "\x00" in rel_path or "\n" in rel_path or "\r" in rel_path:
        raise GateFailure(rc, code, f"control character in path {rel_path!r} ({context})")
    if "\\" in rel_path:
        raise GateFailure(rc, code, f"backslash path separator forbidden: {rel_path!r} ({context})")
    if rel_path.startswith("/") or re.match(r"^[A-Za-z]:", rel_path):
        raise GateFailure(rc, code, f"absolute path forbidden: {rel_path!r} ({context})")
    parts = rel_path.split("/")
    for part in parts:
        if part in ("", ".", ".."):
            raise GateFailure(rc, code, f"invalid or traversal path component in {rel_path!r} ({context})")
    return rel_path


def validate_canonical_rational(value: Any, context: str) -> Tuple[int, int]:
    if type(value) is not str:
        raise GateFailure(
            RC_JSON_SCHEMA_OR_STRICT_INT,
            "non_string_rational",
            f"rational in {context} must be canonical string 'p/q', got {type(value).__name__}",
        )
    m = RATIONAL_RE.match(value)
    if m is None:
        raise GateFailure(
            RC_JSON_SCHEMA_OR_STRICT_INT,
            "malformed_rational",
            f"malformed rational string {value!r} in {context}",
        )
    num = int(m.group(1))
    den = int(m.group(2))
    if math.gcd(num, den) != 1:
        raise GateFailure(
            RC_JSON_SCHEMA_OR_STRICT_INT,
            "noncanonical_rational",
            f"non-canonical fraction {num}/{den} (gcd={math.gcd(num, den)}) in {context}",
        )
    return num, den


def parse_manifest_json(pkg_dir: Path, external_pin: Optional[str]) -> Tuple[Dict[str, str], str]:
    manifest_path = pkg_dir / MANIFEST_JSON_NAME
    if manifest_path.is_symlink():
        raise GateFailure(RC_INVALID_PATH_OR_SYMLINK, "symlink_detected", f"{MANIFEST_JSON_NAME} is a symlink")
    if not manifest_path.exists() or not manifest_path.is_file():
        raise GateFailure(RC_MANIFEST_MISSING_OR_EMPTY, "manifest_missing", f"missing {MANIFEST_JSON_NAME}")

    raw_bytes = manifest_path.read_bytes()
    actual_sha = sha256_bytes(raw_bytes)
    if not raw_bytes.strip():
        raise GateFailure(RC_MANIFEST_MISSING_OR_EMPTY, "manifest_empty", f"{MANIFEST_JSON_NAME} is empty")

    if external_pin is not None:
        pin = external_pin.strip().lower()
        if HEX64_RE.match(pin) is None:
            raise GateFailure(RC_CLI_OR_PATH, "invalid_external_pin", f"invalid --external-manifest-sha256: {external_pin!r}")
        if actual_sha != pin:
            raise GateFailure(
                RC_EXTERNAL_PIN_MISMATCH,
                "external_pin_mismatch",
                f"{MANIFEST_JSON_NAME} SHA-256 mismatch: actual={actual_sha} pinned={pin}",
            )

    try:
        raw_text = raw_bytes.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise GateFailure(RC_MANIFEST_DUPLICATE_OR_MALFORMED, "manifest_utf8_error", f"{MANIFEST_JSON_NAME}: {exc}") from exc

    data = load_strict_json(
        raw_text,
        MANIFEST_JSON_NAME,
        dup_rc=RC_MANIFEST_DUPLICATE_OR_MALFORMED,
        dup_code="duplicate_json_key",
    )
    if type(data) is not dict:
        raise GateFailure(RC_MANIFEST_DUPLICATE_OR_MALFORMED, "manifest_not_object", f"{MANIFEST_JSON_NAME} root must be object")
    if len(data) == 0:
        raise GateFailure(RC_MANIFEST_MISSING_OR_EMPTY, "manifest_empty", f"{MANIFEST_JSON_NAME} is empty object {{}}")

    files_map: Dict[str, str] = {}
    if "files" in data:
        raw_files = data["files"]
        if type(raw_files) is not dict:
            raise GateFailure(RC_MANIFEST_DUPLICATE_OR_MALFORMED, "manifest_files_not_object", "manifest 'files' field must be object")
        source_map = raw_files
    else:
        source_map = data

    if len(source_map) == 0:
        raise GateFailure(RC_MANIFEST_MISSING_OR_EMPTY, "manifest_empty", f"{MANIFEST_JSON_NAME} has zero file entries")

    for rel_path, digest in source_map.items():
        clean_path = validate_rel_path(rel_path, RC_INVALID_PATH_OR_SYMLINK, "invalid_manifest_path", MANIFEST_JSON_NAME)
        if clean_path in MANIFEST_FILES:
            raise GateFailure(RC_MANIFEST_DUPLICATE_OR_MALFORMED, "manifest_self_entry", f"{MANIFEST_JSON_NAME} must not list {clean_path}")
        if type(digest) is not str or HEX64_RE.match(digest) is None:
            raise GateFailure(
                RC_MANIFEST_DUPLICATE_OR_MALFORMED,
                "invalid_manifest_digest",
                f"invalid SHA-256 digest for {clean_path!r} in {MANIFEST_JSON_NAME}",
            )
        files_map[clean_path] = digest

    return files_map, actual_sha


def parse_manifest_txt(pkg_dir: Path, external_txt_pin: Optional[str]) -> Tuple[Dict[str, str], str]:
    txt_path = pkg_dir / MANIFEST_TXT_NAME
    if txt_path.is_symlink():
        raise GateFailure(RC_INVALID_PATH_OR_SYMLINK, "symlink_detected", f"{MANIFEST_TXT_NAME} is a symlink")
    if not txt_path.exists() or not txt_path.is_file():
        raise GateFailure(RC_MANIFEST_MISSING_OR_EMPTY, "manifest_txt_missing", f"missing {MANIFEST_TXT_NAME}")

    raw_bytes = txt_path.read_bytes()
    actual_sha = sha256_bytes(raw_bytes)
    if not raw_bytes.strip():
        raise GateFailure(RC_MANIFEST_MISSING_OR_EMPTY, "manifest_txt_empty", f"{MANIFEST_TXT_NAME} is empty")

    if external_txt_pin is not None:
        pin = external_txt_pin.strip().lower()
        if HEX64_RE.match(pin) is None:
            raise GateFailure(RC_CLI_OR_PATH, "invalid_external_txt_pin", f"invalid --external-manifest-txt-sha256: {external_txt_pin!r}")
        if actual_sha != pin:
            raise GateFailure(
                RC_EXTERNAL_PIN_MISMATCH,
                "external_txt_pin_mismatch",
                f"{MANIFEST_TXT_NAME} SHA-256 mismatch: actual={actual_sha} pinned={pin}",
            )

    try:
        raw_text = raw_bytes.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise GateFailure(RC_MANIFEST_DUPLICATE_OR_MALFORMED, "manifest_txt_utf8_error", f"{MANIFEST_TXT_NAME}: {exc}") from exc

    entries: Dict[str, str] = {}
    for line_no, raw_line in enumerate(raw_text.splitlines(), 1):
        line = raw_line.strip()
        if not line:
            continue
        m = re.match(r"^([0-9a-f]{64})\s+\*?(.+)$", line)
        if m is None:
            raise GateFailure(
                RC_MANIFEST_DUPLICATE_OR_MALFORMED,
                "manifest_txt_malformed_line",
                f"malformed line {line_no} in {MANIFEST_TXT_NAME}: {raw_line!r}",
            )
        digest = m.group(1)
        rel_path = validate_rel_path(m.group(2).strip(), RC_INVALID_PATH_OR_SYMLINK, "invalid_manifest_path", MANIFEST_TXT_NAME)
        if rel_path in MANIFEST_FILES:
            raise GateFailure(RC_MANIFEST_DUPLICATE_OR_MALFORMED, "manifest_self_entry", f"{MANIFEST_TXT_NAME} must not list {rel_path}")
        if rel_path in entries:
            raise GateFailure(
                RC_MANIFEST_DUPLICATE_OR_MALFORMED,
                "duplicate_manifest_txt_entry",
                f"duplicate entry {rel_path!r} at line {line_no} in {MANIFEST_TXT_NAME}",
            )
        entries[rel_path] = digest

    if len(entries) == 0:
        raise GateFailure(RC_MANIFEST_MISSING_OR_EMPTY, "manifest_txt_empty", f"{MANIFEST_TXT_NAME} has zero file entries")

    return entries, actual_sha


def walk_package_files(pkg_dir: Path) -> List[str]:
    found: List[str] = []
    for root, dirs, files in os.walk(pkg_dir, followlinks=False):
        root_path = Path(root)
        for dname in sorted(dirs):
            dpath = root_path / dname
            rel = dpath.relative_to(pkg_dir).as_posix()
            if dpath.is_symlink():
                raise GateFailure(RC_INVALID_PATH_OR_SYMLINK, "symlink_detected", f"symlink directory detected: {rel}")
            if dname in FORBIDDEN_ZIP_PARTS:
                raise GateFailure(RC_INVALID_PATH_OR_SYMLINK, "forbidden_directory", f"forbidden directory in package: {rel}")
        for fname in sorted(files):
            fpath = root_path / fname
            rel = fpath.relative_to(pkg_dir).as_posix()
            if fpath.is_symlink():
                raise GateFailure(RC_INVALID_PATH_OR_SYMLINK, "symlink_detected", f"symlink file detected: {rel}")
            validate_rel_path(rel, RC_INVALID_PATH_OR_SYMLINK, "invalid_disk_path", "package_dir")
            if rel in MANIFEST_FILES:
                continue
            found.append(rel)
    return found


def verify_manifest_and_coverage(
    pkg_dir: Path,
    manifest_json: Dict[str, str],
    manifest_txt: Dict[str, str],
) -> Dict[str, List[str]]:
    if set(manifest_json.keys()) != set(manifest_txt.keys()):
        only_json = sorted(set(manifest_json.keys()) - set(manifest_txt.keys()))
        only_txt = sorted(set(manifest_txt.keys()) - set(manifest_json.keys()))
        raise GateFailure(
            RC_MANIFEST_HASH_OR_COVERAGE,
            "cross_manifest_mismatch",
            f"JSON/TXT manifest key mismatch: only_json={only_json}, only_txt={only_txt}",
        )
    for rel, digest_j in sorted(manifest_json.items()):
        if manifest_txt[rel] != digest_j:
            raise GateFailure(
                RC_MANIFEST_HASH_OR_COVERAGE,
                "cross_manifest_hash_mismatch",
                f"digest mismatch between JSON and TXT manifest for {rel}",
            )

    disk_files = walk_package_files(pkg_dir)
    disk_set = set(disk_files)
    manifest_set = set(manifest_json.keys())

    missing = sorted(manifest_set - disk_set)
    if missing:
        raise GateFailure(
            RC_MANIFEST_HASH_OR_COVERAGE,
            "missing_file_on_disk",
            f"manifested file(s) missing on disk: {missing}",
        )

    extra = sorted(disk_set - manifest_set)
    if extra:
        raise GateFailure(
            RC_MANIFEST_HASH_OR_COVERAGE,
            "unmanifested_file",
            f"unmanifested file(s) found on disk: {extra}",
        )

    by_ext: Dict[str, List[str]] = {"py": [], "cpp": [], "lean": [], "json": [], "md": [], "other": []}
    for rel in sorted(disk_files):
        fpath = pkg_dir / rel
        actual_sha = sha256_file(fpath)
        expected_sha = manifest_json[rel]
        if actual_sha != expected_sha:
            raise GateFailure(
                RC_MANIFEST_HASH_OR_COVERAGE,
                "file_hash_mismatch",
                f"SHA-256 mismatch for {rel}: actual={actual_sha} expected={expected_sha}",
            )
        suffix = fpath.suffix.lower()
        if suffix not in COVERED_EXTENSIONS:
            raise GateFailure(
                RC_MANIFEST_HASH_OR_COVERAGE,
                "uncovered_file_extension",
                f"uncovered extension {suffix!r} for {rel} (zero SKIPPED_* policy)",
            )
        if suffix == ".py":
            by_ext["py"].append(rel)
        elif suffix in (".cpp", ".cc", ".cxx"):
            by_ext["cpp"].append(rel)
        elif suffix == ".lean":
            by_ext["lean"].append(rel)
        elif suffix == ".json":
            by_ext["json"].append(rel)
        elif suffix == ".md":
            by_ext["md"].append(rel)
        else:
            by_ext["other"].append(rel)

    return by_ext


def is_executable_binary(data: bytes) -> bool:
    if len(data) >= 4 and data[:4] == ELF_MAGIC:
        return True
    if len(data) >= 2 and data[:2] == PE_MAGIC:
        return True
    if len(data) >= 4 and data[:4] in MACHO_MAGICS:
        return True
    return False


def audit_zip_archive(zip_path: Path, expected_hashes: Dict[str, str], manifest_json_sha: str, manifest_txt_sha: str) -> int:
    if zip_path.is_symlink() or not zip_path.exists() or not zip_path.is_file():
        raise GateFailure(RC_ZIP_HYGIENE, "zip_missing_or_symlink", f"invalid --zip-path: {zip_path}")

    seen_names = set()
    zip_hashes: Dict[str, str] = {}
    with zipfile.ZipFile(zip_path, "r") as zf:
        for info in zf.infolist():
            name = info.filename
            if name in seen_names:
                raise GateFailure(RC_ZIP_HYGIENE, "zip_duplicate_member", f"duplicate ZIP member: {name!r}")
            seen_names.add(name)

            # Check symlink mode bit in Unix external_attr
            mode = (info.external_attr >> 16) & 0o170000
            if mode == stat.S_IFLNK:
                raise GateFailure(RC_ZIP_HYGIENE, "zip_symlink_member", f"symlink member forbidden in ZIP: {name!r}")

            if info.is_dir():
                clean_dir = name.rstrip("/")
                validate_rel_path(clean_dir, RC_ZIP_HYGIENE, "zip_invalid_path", str(zip_path))
                for part in clean_dir.split("/"):
                    if part in FORBIDDEN_ZIP_PARTS:
                        raise GateFailure(RC_ZIP_HYGIENE, "zip_forbidden_member", f"forbidden directory in ZIP: {name!r}")
                continue

            clean_name = validate_rel_path(name, RC_ZIP_HYGIENE, "zip_invalid_path", str(zip_path))
            parts = clean_name.split("/")
            for part in parts:
                if part in FORBIDDEN_ZIP_PARTS:
                    raise GateFailure(RC_ZIP_HYGIENE, "zip_forbidden_member", f"forbidden path component in ZIP: {clean_name!r}")
            suffix = Path(clean_name).suffix.lower()
            if suffix in FORBIDDEN_ZIP_SUFFIXES:
                raise GateFailure(RC_ZIP_HYGIENE, "zip_forbidden_member", f"forbidden suffix {suffix!r} in ZIP: {clean_name!r}")

            data = zf.read(info)
            if is_executable_binary(data):
                raise GateFailure(RC_ZIP_HYGIENE, "zip_executable_binary", f"executable binary detected in ZIP: {clean_name!r}")
            zip_hashes[clean_name] = sha256_bytes(data)

    expected_all = dict(expected_hashes)
    expected_all[MANIFEST_JSON_NAME] = manifest_json_sha
    expected_all[MANIFEST_TXT_NAME] = manifest_txt_sha

    if set(zip_hashes.keys()) != set(expected_all.keys()):
        only_zip = sorted(set(zip_hashes.keys()) - set(expected_all.keys()))
        missing_zip = sorted(set(expected_all.keys()) - set(zip_hashes.keys()))
        raise GateFailure(
            RC_ZIP_HYGIENE,
            "zip_manifest_mismatch",
            f"ZIP member mismatch: only_zip={only_zip}, missing_zip={missing_zip}",
        )

    for rel, exp_sha in sorted(expected_all.items()):
        if zip_hashes[rel] != exp_sha:
            raise GateFailure(
                RC_ZIP_HYGIENE,
                "zip_member_hash_mismatch",
                f"ZIP member SHA-256 mismatch for {rel}: zip={zip_hashes[rel]} expected={exp_sha}",
            )

    return len(zip_hashes)


def audit_python_ast_hygiene(pkg_dir: Path, py_files: List[str]) -> int:
    for rel in py_files:
        fpath = pkg_dir / rel
        source = fpath.read_text(encoding="utf-8")
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            try:
                tree = ast.parse(source, filename=rel)
                compile(tree, filename=rel, mode="exec")
            except SyntaxError as exc:
                raise GateFailure(RC_PY_AST_HYGIENE, "python_syntax_error", f"syntax error in {rel}: {exc}") from exc

        for w in caught:
            if issubclass(w.category, (SyntaxWarning, DeprecationWarning)):
                raise GateFailure(
                    RC_PY_AST_HYGIENE,
                    "python_syntax_warning",
                    f"{w.category.__name__} in {rel}:line={w.lineno}:{w.message}",
                )

        for node in ast.walk(tree):
            if isinstance(node, ast.Assert):
                raise GateFailure(
                    RC_PY_AST_HYGIENE,
                    "ast_assert_forbidden",
                    f"forbidden assert statement in {rel}:line={node.lineno}",
                )
            if isinstance(node, ast.ExceptHandler) and node.type is None:
                raise GateFailure(
                    RC_PY_AST_HYGIENE,
                    "bare_except_forbidden",
                    f"forbidden bare except handler in {rel}:line={node.lineno}",
                )
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
                if node.func.id in ("exec", "eval", "__import__"):
                    raise GateFailure(
                        RC_PY_AST_HYGIENE,
                        "dynamic_exec_forbidden",
                        f"forbidden {node.func.id}() call in {rel}:line={node.lineno}",
                    )
    return len(py_files)


def audit_json_certificates(pkg_dir: Path, json_files: List[str]) -> int:
    for rel in json_files:
        fpath = pkg_dir / rel
        raw_text = fpath.read_text(encoding="utf-8")
        data = load_strict_json(raw_text, rel)
        if type(data) is not dict:
            raise GateFailure(
                RC_JSON_SCHEMA_OR_STRICT_INT,
                "json_root_not_object",
                f"JSON certificate {rel} root must be an object",
            )
        if data.get("schema") == "w107_certificate_v1":
            for key in REQUIRED_CERT_STRICT_INT_FIELDS:
                if key not in data:
                    raise GateFailure(
                        RC_JSON_SCHEMA_OR_STRICT_INT,
                        "cert_missing_field",
                        f"certificate {rel} missing required int field {key!r}",
                    )
                if not is_strict_int(data[key]):
                    raise GateFailure(
                        RC_JSON_SCHEMA_OR_STRICT_INT,
                        "strict_int_type_violation",
                        f"certificate {rel} field {key!r} must be strict int (not {type(data[key]).__name__}): {data[key]!r}",
                    )
            if "exact_rational" in data:
                validate_canonical_rational(data["exact_rational"], f"{rel}.exact_rational")
            if "stats" in data and type(data["stats"]) is not dict:
                raise GateFailure(
                    RC_JSON_SCHEMA_OR_STRICT_INT,
                    "json_stats_not_object",
                    f"certificate {rel} field 'stats' must be an object, got {type(data['stats']).__name__}",
                )
    return len(json_files)


def validate_semantic_child_payload(raw_stdout: str, label: str, expected_opt_flag: Optional[int]) -> Dict[str, Any]:
    if not raw_stdout.strip():
        raise GateFailure(
            RC_FORGED_OR_INVALID_CHILD_JSON,
            "empty_child_output",
            f"child {label} produced empty stdout",
        )
    data = load_strict_json(raw_stdout, f"child:{label}")
    if type(data) is not dict:
        raise GateFailure(
            RC_FORGED_OR_INVALID_CHILD_JSON,
            "child_json_not_object",
            f"child {label} JSON output must be an object",
        )
    missing = [k for k in REQUIRED_CHILD_SEMANTIC_FIELDS if k not in data]
    if missing:
        raise GateFailure(
            RC_FORGED_OR_INVALID_CHILD_JSON,
            "forged_child_json_missing_fields",
            f"child {label} JSON missing required semantic witness fields: {missing}",
        )
    if data["status"] != "PASS":
        raise GateFailure(
            RC_FORGED_OR_INVALID_CHILD_JSON,
            "child_status_not_pass",
            f"child {label} reported non-PASS status: {data['status']!r}",
        )
    if not is_strict_int(data["witness_count"]) or data["witness_count"] <= 0:
        raise GateFailure(
            RC_JSON_SCHEMA_OR_STRICT_INT,
            "strict_int_type_violation",
            f"child {label} witness_count must be positive strict int, got {type(data['witness_count']).__name__}:{data['witness_count']!r}",
        )
    if not is_strict_bool(data["strict_types_verified"]) or data["strict_types_verified"] is not True:
        raise GateFailure(
            RC_FORGED_OR_INVALID_CHILD_JSON,
            "child_strict_types_false",
            f"child {label} strict_types_verified must be boolean true",
        )
    if type(data["computed_sha256"]) is not str or HEX64_RE.match(data["computed_sha256"]) is None:
        raise GateFailure(
            RC_FORGED_OR_INVALID_CHILD_JSON,
            "child_invalid_computed_sha256",
            f"child {label} computed_sha256 is not a valid 64-hex digest",
        )
    validate_canonical_rational(data["exact_rational"], f"child:{label}.exact_rational")
    if not is_strict_int(data["optimize_flag"]):
        raise GateFailure(
            RC_OPTIMIZE_FLAG_OR_DUAL_MODE,
            "optimize_flag_not_strict_int",
            f"child {label} optimize_flag must be strict int",
        )
    if expected_opt_flag is not None and data["optimize_flag"] != expected_opt_flag:
        raise GateFailure(
            RC_OPTIMIZE_FLAG_OR_DUAL_MODE,
            "optimize_flag_mismatch",
            f"child {label} reported optimize_flag={data['optimize_flag']}, expected {expected_opt_flag}",
        )
    return data


def run_subprocess_checked(cmd: List[str], cwd: Path, timeout_s: int, label: str, fail_rc: int, fail_code: str) -> str:
    try:
        proc = subprocess.run(
            cmd,
            cwd=str(cwd),
            capture_output=True,
            text=True,
            timeout=timeout_s,
            check=False,
        )
    except subprocess.TimeoutExpired as exc:
        raise GateFailure(
            RC_CHILD_TIMEOUT,
            "child_timeout",
            f"subprocess {label} timed out after {timeout_s}s",
        ) from exc
    except OSError as exc:
        raise GateFailure(
            fail_rc,
            fail_code,
            f"subprocess {label} failed to launch: {exc}",
        ) from exc

    if proc.returncode != 0:
        snippet = (proc.stderr or proc.stdout).strip().replace("\n", " ")[:400]
        raise GateFailure(
            fail_rc,
            fail_code,
            f"subprocess {label} exited with code {proc.returncode}: {snippet}",
        )
    return proc.stdout


def run_python_verifiers(
    pkg_dir: Path,
    py_files: List[str],
    dual_mode: bool,
    timeout_s: int,
) -> Dict[str, Any]:
    verifiers = [rel for rel in py_files if Path(rel).name.startswith("verify_")]
    if not verifiers:
        raise GateFailure(
            RC_CHILD_EXEC_FAIL,
            "no_python_verifier_found",
            "package contains no verify_*.py semantic verifier",
        )

    modes: List[Tuple[str, List[str], int]] = [("-B", ["-B"], 0)]
    if dual_mode:
        modes.append(("-BO", ["-BO"], 1))

    results: Dict[str, Any] = {}
    for rel in verifiers:
        mode_outputs: Dict[str, str] = {}
        mode_payloads: Dict[str, Dict[str, Any]] = {}
        for mode_label, flags, expected_opt in modes:
            cmd = [sys.executable] + flags + [str(pkg_dir / rel)]
            stdout = run_subprocess_checked(
                cmd,
                pkg_dir,
                timeout_s,
                f"py:{rel}:{mode_label}",
                RC_CHILD_EXEC_FAIL,
                "child_python_failed",
            )
            payload = validate_semantic_child_payload(stdout, f"{rel}:{mode_label}", expected_opt)
            norm = dict(payload)
            norm.pop("optimize_flag", None)
            mode_outputs[mode_label] = json.dumps(norm, sort_keys=True, separators=(",", ":"))
            mode_payloads[mode_label] = payload

        if dual_mode and mode_outputs["-B"] != mode_outputs["-BO"]:
            raise GateFailure(
                RC_OPTIMIZE_FLAG_OR_DUAL_MODE,
                "dual_mode_output_mismatch",
                f"dual-mode byte mismatch for {rel}: -B != -BO",
            )
        results[rel] = {
            "modes_checked": [m[0] for m in modes],
            "byte_identical": True if dual_mode else None,
            "witness_count": mode_payloads["-B"]["witness_count"],
            "exact_rational": mode_payloads["-B"]["exact_rational"],
        }
    return results


def run_cpp_verifiers(pkg_dir: Path, cpp_files: List[str], timeout_s: int) -> Dict[str, Any]:
    if not cpp_files:
        return {}
    results: Dict[str, Any] = {}
    with tempfile.TemporaryDirectory(prefix="w107_cpp_") as tmpdir:
        tmp = Path(tmpdir)
        for rel in cpp_files:
            src = pkg_dir / rel
            bin_path = tmp / (src.stem + "_bin")
            compile_cmd = [
                "g++",
                "-O3",
                "-std=c++17",
                "-Wall",
                "-Wextra",
                "-Werror",
                str(src),
                "-o",
                str(bin_path),
            ]
            run_subprocess_checked(
                compile_cmd,
                pkg_dir,
                timeout_s,
                f"cpp_compile:{rel}",
                RC_CPP_COMPILE_FAIL,
                "cpp_compile_failed",
            )
            stdout = run_subprocess_checked(
                [str(bin_path)],
                pkg_dir,
                timeout_s,
                f"cpp_run:{rel}",
                RC_CHILD_EXEC_FAIL,
                "child_cpp_failed",
            )
            payload = validate_semantic_child_payload(stdout, f"cpp:{rel}", None)
            results[rel] = {
                "compiled_flags": "-O3 -std=c++17 -Wall -Wextra -Werror",
                "witness_count": payload["witness_count"],
                "exact_rational": payload["exact_rational"],
            }
    return results


def strip_lean_comments(text: str) -> str:
    # Remove nested Lean block comments /- ... -/ and line comments -- ...
    out: List[str] = []
    i = 0
    n = len(text)
    depth = 0
    while i < n:
        if depth == 0 and text[i:i + 2] == "--":
            while i < n and text[i] != "\n":
                i += 1
            continue
        if text[i:i + 2] == "/-":
            depth += 1
            i += 2
            continue
        if depth > 0 and text[i:i + 2] == "-/":
            depth -= 1
            i += 2
            continue
        if depth == 0:
            out.append(text[i])
        elif text[i] == "\n":
            out.append("\n")
        i += 1
    return "".join(out)


def check_lean_sources(pkg_dir: Path, lean_files: List[str], require_lean: bool, timeout_s: int) -> Dict[str, Any]:
    for rel in lean_files:
        text = strip_lean_comments((pkg_dir / rel).read_text(encoding="utf-8"))
        m_forb = LEAN_FORBIDDEN_RE.search(text)
        if m_forb is not None:
            raise GateFailure(
                RC_LEAN_REQUIRED_OR_FAILED,
                "lean_forbidden_token",
                f"forbidden Lean token {m_forb.group(1)!r} found in {rel}",
            )
        if LEAN_AXIOM_RE.search(text) is not None:
            raise GateFailure(
                RC_LEAN_REQUIRED_OR_FAILED,
                "lean_forbidden_axiom",
                f"forbidden top-level axiom declaration found in {rel}",
            )

    if not lean_files:
        return {"status": "NO_LEAN_FILES", "files": []}

    lean_bin = subprocess.run(["which", "lean"], capture_output=True, text=True, check=False).stdout.strip()
    if not lean_bin:
        if require_lean:
            raise GateFailure(
                RC_LEAN_REQUIRED_OR_FAILED,
                "lean_toolchain_absent",
                "--require-lean was specified, but local lean binary is not installed",
            )
        return {
            "status": "LEAN_TOOLCHAIN_ABSENT",
            "static_scan": "PASS",
            "files": lean_files,
        }

    for rel in lean_files:
        run_subprocess_checked(
            [lean_bin, str(pkg_dir / rel)],
            pkg_dir,
            timeout_s,
            f"lean_check:{rel}",
            RC_LEAN_REQUIRED_OR_FAILED,
            "lean_compile_failed",
        )
    return {
        "status": "LEAN_KERNEL_VERIFIED",
        "lean_bin": lean_bin,
        "files": lean_files,
    }


def parse_args(argv: List[str]) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Wave 107 Fail-Closed Master Gate v2")
    parser.add_argument("--pkg-dir", required=True, help="Path to Wave 107 package directory")
    parser.add_argument("--external-manifest-sha256", required=True, help="Pinned SHA-256 of MANIFEST_SHA256.json")
    parser.add_argument("--external-manifest-txt-sha256", default=None, help="Optional pinned SHA-256 of MANIFEST_SHA256.txt")
    parser.add_argument("--zip-path", default=None, help="Optional ZIP archive to audit for hygiene and manifest equivalence")
    parser.add_argument("--dual-mode", action="store_true", help="Run Python verifiers under both -B and -BO and verify byte-identical output")
    parser.add_argument("--timeout", type=int, default=30, help="Per-subprocess timeout in seconds (default: 30)")
    parser.add_argument("--require-lean", action="store_true", help="Fail closed if local Lean binary is absent")
    parser.add_argument("--report-out", default=None, help="Optional path to write structured JSON report")
    return parser.parse_args(argv)


def execute_gate(args: argparse.Namespace) -> Dict[str, Any]:
    if not is_strict_int(args.timeout) or args.timeout <= 0:
        raise GateFailure(RC_CLI_OR_PATH, "invalid_timeout", f"--timeout must be positive int, got {args.timeout!r}")

    pkg_dir = Path(args.pkg_dir)
    if pkg_dir.is_symlink():
        raise GateFailure(RC_INVALID_PATH_OR_SYMLINK, "symlink_pkg_dir", f"--pkg-dir must not be a symlink: {pkg_dir}")
    if not pkg_dir.exists() or not pkg_dir.is_dir():
        raise GateFailure(RC_CLI_OR_PATH, "pkg_dir_missing", f"--pkg-dir does not exist or is not a directory: {pkg_dir}")

    manifest_json, manifest_json_sha = parse_manifest_json(pkg_dir, args.external_manifest_sha256)
    manifest_txt, manifest_txt_sha = parse_manifest_txt(pkg_dir, args.external_manifest_txt_sha256)
    by_ext = verify_manifest_and_coverage(pkg_dir, manifest_json, manifest_txt)

    zip_member_count = None
    if args.zip_path is not None:
        zip_member_count = audit_zip_archive(Path(args.zip_path), manifest_json, manifest_json_sha, manifest_txt_sha)

    py_count = audit_python_ast_hygiene(pkg_dir, by_ext["py"])
    json_count = audit_json_certificates(pkg_dir, by_ext["json"])
    py_results = run_python_verifiers(pkg_dir, by_ext["py"], args.dual_mode, args.timeout)
    cpp_results = run_cpp_verifiers(pkg_dir, by_ext["cpp"], args.timeout)
    lean_result = check_lean_sources(pkg_dir, by_ext["lean"], args.require_lean, args.timeout)

    return {
        "schema": GATE_SCHEMA,
        "status": "PASS",
        "exit_code": RC_OK,
        "manifest_json_sha256": manifest_json_sha,
        "manifest_txt_sha256": manifest_txt_sha,
        "manifest_entry_count": len(manifest_json),
        "zip_member_count": zip_member_count,
        "ast_hygiene_files_checked": py_count,
        "json_certificates_checked": json_count,
        "dual_mode": bool(args.dual_mode),
        "gate_optimize_flag": sys.flags.optimize,
        "python_verifiers": py_results,
        "cpp_verifiers": cpp_results,
        "lean": lean_result,
    }


def main(argv: Optional[List[str]] = None) -> int:
    args = parse_args(sys.argv[1:] if argv is None else argv)
    try:
        report = execute_gate(args)
        exit_code = RC_OK
    except GateFailure as exc:
        report = {
            "schema": GATE_SCHEMA,
            "status": "FAIL",
            "exit_code": exc.exit_code,
            "error_code": exc.error_code,
            "detail": exc.detail,
        }
        exit_code = exc.exit_code

    rendered = json.dumps(report, indent=2, sort_keys=True)
    if args.report_out:
        Path(args.report_out).write_text(rendered + "\n", encoding="utf-8")
    sys.stdout.write(rendered + "\n")
    return exit_code


if __name__ == "__main__":
    raise SystemExit(main())
