#!/usr/bin/env python3
"""Wave 73 hardened bijective ZIP archive verifier + 13/13 specific-error negative tamper tests.

AST 0/0/0 compliant: zero float literals, zero assert, zero ast.Div.
"""

import argparse
import hashlib
import os
import stat
import sys
import tempfile
import zipfile
from pathlib import Path

MANIFEST_NAME = "SHA256SUMS.txt"
HEX_CHARS = frozenset("0123456789abcdef")
TEXT_SUFFIXES = frozenset({".py", ".md", ".json", ".jsonl", ".txt", ".tsv", ".csv"})
FORBIDDEN_PATH_TOKENS = (
    "/working_" + "dir/",
    "private_" + "queue_688",
    "w62_private_" + "queue",
)
FORBIDDEN_TEXT_TOKENS = (
    "/working_" + "dir/",
    "private_" + "queue_688",
    "w62_private_" + "queue",
    "artifacts/file_" + "generation/ttl=",
)


def is_safe_posix_path(name: str) -> bool:
    if not name or name.startswith("/") or "\\" in name:
        return False
    if any(ord(ch) < 32 for ch in name):
        return False
    parts = name.split("/")
    for part in parts:
        if part in ("", ".", ".."):
            return False
    return True


def is_valid_sha256(digest: str) -> bool:
    if len(digest) != 64:
        return False
    return all(ch in HEX_CHARS for ch in digest)


def parse_manifest(raw: bytes):
    if b"\r" in raw:
        return None, "CRLF_DETECTED"
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError:
        return None, "BAD_MANIFEST_ENCODING"
    mapping = {}
    for line in text.splitlines():
        if not line.strip():
            continue
        if "  " not in line:
            return None, "BAD_DIGEST_FORMAT"
        digest, rel = line.split("  ", 1)
        if not is_valid_sha256(digest):
            return None, "BAD_DIGEST_FORMAT"
        if not is_safe_posix_path(rel):
            return None, "UNSAFE_PATH"
        if rel in mapping:
            return None, "DUP_MANIFEST_PATH"
        mapping[rel] = digest
    return mapping, None


def verify_zip_archive(zip_path: Path):
    if not zip_path.is_file():
        return False, "ZIP_NOT_FOUND", f"Missing zip file: {zip_path}"
    try:
        zf = zipfile.ZipFile(zip_path, "r")
    except zipfile.BadZipFile as exc:
        return False, "BAD_ZIP", str(exc)

    with zf:
        infos = zf.infolist()
        seen_names = set()
        member_names = []
        for info in infos:
            name = info.filename
            if name in seen_names:
                return False, "DUP_ZIP_ENTRY", f"Duplicate zip entry: {name}"
            seen_names.add(name)
            if name.endswith("/"):
                return False, "NON_REGULAR_MEMBER", f"Directory entry not allowed: {name}"
            mode = (info.external_attr >> 16) & 0o170000
            if mode == stat.S_IFLNK:
                return False, "SYMLINK_MEMBER", f"Symlink entry not allowed: {name}"
            if mode != 0 and mode != stat.S_IFREG:
                return False, "NON_REGULAR_MEMBER", f"Non-regular file mode for {name}"
            if not is_safe_posix_path(name):
                return False, "UNSAFE_PATH", f"Unsafe member path: {name}"
            lower_name = name.lower()
            if "__pycache__" in lower_name or lower_name.endswith(".pyc") or lower_name.endswith(".pyo"):
                return False, "BYTECODE_MEMBER", f"Forbidden bytecode member: {name}"
            for tok in FORBIDDEN_PATH_TOKENS:
                if tok in lower_name:
                    return False, "PRIVATE_QUEUE_LEAK", f"Forbidden path token in {name}"
            member_names.append(name)

        if MANIFEST_NAME not in seen_names:
            return False, "MISSING_MANIFEST", f"Missing {MANIFEST_NAME}"

        manifest_raw = zf.read(MANIFEST_NAME)
        manifest_map, err = parse_manifest(manifest_raw)
        if err is not None:
            return False, err, f"Manifest parse error: {err}"

        payload_set = set(member_names) - {MANIFEST_NAME}
        manifest_set = set(manifest_map.keys())

        missing_members = sorted(manifest_set - payload_set)
        if missing_members:
            return False, "MISSING_MEMBER", f"Manifest lists missing member: {missing_members[0]}"

        extra_members = sorted(payload_set - manifest_set)
        if extra_members:
            return False, "EXTRA_MEMBER", f"Archive contains unlisted member: {extra_members[0]}"

        for name in sorted(payload_set):
            data = zf.read(name)
            actual = hashlib.sha256(data).hexdigest()
            expected = manifest_map[name]
            if actual != expected:
                return False, "DIGEST_MISMATCH", f"Digest mismatch on {name}"
            suffix = Path(name).suffix.lower()
            if suffix in TEXT_SUFFIXES:
                if b"\r\n" in data or b"\r" in data:
                    return False, "CRLF_DETECTED", f"CRLF detected in {name}"
                try:
                    decoded = data.decode("utf-8")
                except UnicodeDecodeError:
                    return False, "BAD_TEXT_ENCODING", f"Non-UTF8 text in {name}"
                for tok in FORBIDDEN_TEXT_TOKENS:
                    if tok in decoded:
                        return False, "TOKEN_LEAK", f"Forbidden token in {name}"

    return True, "OK", f"Bijective archive verified ({len(payload_set)} payload files + {MANIFEST_NAME})"


def build_manifest_bytes(entries):
    lines = []
    for name in sorted(entries.keys()):
        if name == MANIFEST_NAME:
            continue
        digest = hashlib.sha256(entries[name]).hexdigest()
        lines.append(f"{digest}  {name}\n")
    return "".join(lines).encode("utf-8")


def write_zip_from_entries(out_path: Path, entries_list):
    with zipfile.ZipFile(out_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for name, data, ext_attr in entries_list:
            zi = zipfile.ZipInfo(name, date_time=(2026, 12, 28, 0, 0, 0))
            zi.compress_type = zipfile.ZIP_DEFLATED
            zi.external_attr = ext_attr
            zf.writestr(zi, data)


def run_negative_tamper_tests(good_zip: Path) -> int:
    base_entries = {}
    with zipfile.ZipFile(good_zip, "r") as zf:
        for info in zf.infolist():
            base_entries[info.filename] = zf.read(info.filename)

    reg_attr = (stat.S_IFREG | 0o644) << 16
    first_text = None
    for k in sorted(base_entries.keys()):
        if k != MANIFEST_NAME and Path(k).suffix.lower() in TEXT_SUFFIXES:
            first_text = k
            break
    if first_text is None:
        print("FAIL: no text file found in archive for tamper tests")
        return 1

    cases = []

    # 1. MISSING_MANIFEST
    e1 = [(k, v, reg_attr) for k, v in sorted(base_entries.items()) if k != MANIFEST_NAME]
    cases.append(("MISSING_MANIFEST", e1))

    # 2. MISSING_MEMBER
    e2 = [(k, v, reg_attr) for k, v in sorted(base_entries.items()) if k != first_text]
    cases.append(("MISSING_MEMBER", e2))

    # 3. EXTRA_MEMBER
    e3 = [(k, v, reg_attr) for k, v in sorted(base_entries.items())]
    e3.append(("extra_unlisted.txt", b"surprise\n", reg_attr))
    cases.append(("EXTRA_MEMBER", e3))

    # 4. DIGEST_MISMATCH
    e4 = []
    for k, v in sorted(base_entries.items()):
        if k == first_text:
            e4.append((k, v + b"\n# tampered\n", reg_attr))
        else:
            e4.append((k, v, reg_attr))
    cases.append(("DIGEST_MISMATCH", e4))

    # 5. DUP_ZIP_ENTRY
    e5 = [(k, v, reg_attr) for k, v in sorted(base_entries.items())]
    e5.append((first_text, base_entries[first_text], reg_attr))
    cases.append(("DUP_ZIP_ENTRY", e5))

    # 6. DUP_MANIFEST_PATH
    e6_map = dict(base_entries)
    first_line = base_entries[MANIFEST_NAME].splitlines(keepends=True)[0]
    e6_map[MANIFEST_NAME] = base_entries[MANIFEST_NAME] + first_line
    cases.append(("DUP_MANIFEST_PATH", [(k, v, reg_attr) for k, v in sorted(e6_map.items())]))

    # 7. BAD_DIGEST_FORMAT
    e7_map = dict(base_entries)
    e7_map[MANIFEST_NAME] = b"not_a_64_hex_digest  " + first_text.encode("utf-8") + b"\n"
    cases.append(("BAD_DIGEST_FORMAT", [(k, v, reg_attr) for k, v in sorted(e7_map.items())]))

    # 8. SYMLINK_MEMBER
    e8 = []
    for k, v in sorted(base_entries.items()):
        attr = ((stat.S_IFLNK | 0o777) << 16) if k == first_text else reg_attr
        e8.append((k, v, attr))
    cases.append(("SYMLINK_MEMBER", e8))

    # 9. NON_REGULAR_MEMBER
    e9 = [(k, v, reg_attr) for k, v in sorted(base_entries.items())]
    e9.append(("rogue_dir/", b"", (stat.S_IFDIR | 0o755) << 16))
    cases.append(("NON_REGULAR_MEMBER", e9))

    # 10. UNSAFE_PATH
    e10 = [(k, v, reg_attr) for k, v in sorted(base_entries.items())]
    e10.append(("../escape.txt", b"escape\n", reg_attr))
    cases.append(("UNSAFE_PATH", e10))

    # 11. BYTECODE_MEMBER
    e11_map = dict(base_entries)
    e11_map["__pycache__/evil.pyc"] = b"\x00\x00"
    e11_map[MANIFEST_NAME] = build_manifest_bytes(e11_map)
    cases.append(("BYTECODE_MEMBER", [(k, v, reg_attr) for k, v in sorted(e11_map.items())]))

    # 12. CRLF_DETECTED (with rebuilt manifest so digest passes and CRLF check catches it!)
    e12_map = dict(base_entries)
    e12_map[first_text] = base_entries[first_text].replace(b"\n", b"\r\n", 1)
    if b"\r\n" not in e12_map[first_text]:
        e12_map[first_text] = base_entries[first_text] + b"\r\n"
    e12_map[MANIFEST_NAME] = build_manifest_bytes(e12_map)
    cases.append(("CRLF_DETECTED", [(k, v, reg_attr) for k, v in sorted(e12_map.items())]))

    # 13. TOKEN_LEAK (with rebuilt manifest so digest passes and token check catches it!)
    e13_map = dict(base_entries)
    leak_line = ("# leak /working_" + "dir/secret\n").encode("utf-8")
    e13_map[first_text] = base_entries[first_text] + leak_line
    e13_map[MANIFEST_NAME] = build_manifest_bytes(e13_map)
    cases.append(("TOKEN_LEAK", [(k, v, reg_attr) for k, v in sorted(e13_map.items())]))

    passed = 0
    with tempfile.TemporaryDirectory(prefix="w73_neg_") as tmpdir:
        tmp_path = Path(tmpdir)
        for idx, (expected_code, entries_list) in enumerate(cases, 1):
            tzip = tmp_path.joinpath(f"tamper_{idx:02d}.zip")
            write_zip_from_entries(tzip, entries_list)
            ok, code, msg = verify_zip_archive(tzip)
            if ok or code != expected_code:
                print(f"FAIL NEG_{idx:02d}: expected={expected_code}, got ok={ok} code={code} ({msg})")
                return 1
            passed += 1
            print(f"OK NEG_{idx:02d}: rejected with exact code {code}")

    print(f"PASS: W73_NEGATIVE_TAMPER_SUITE {passed}/{len(cases)} exact-code rejections")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Wave 73 hardened bijective ZIP verifier")
    parser.add_argument("--zip-path", required=True, help="Path to Wave 73 release ZIP")
    parser.add_argument("--skip-neg", action="store_true", help="Skip negative tamper tests")
    args = parser.parse_args()

    zip_path = Path(args.zip_path)
    ok, code, msg = verify_zip_archive(zip_path)
    if not ok:
        print(f"FAIL ARCHIVE_CHECK: {code} ({msg})")
        return 1
    print(f"OK ARCHIVE_CHECK: {msg}")

    if not args.skip_neg:
        rc = run_negative_tamper_tests(zip_path)
        if rc != 0:
            return rc

    print("PASS: W73_ARCHIVE_COMPLETENESS_VERIFIED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
