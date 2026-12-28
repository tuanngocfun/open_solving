#!/usr/bin/env python3
"""Wave 71 bijective archive completeness verifier + 7 negative tamper tests."""
import argparse
import hashlib
import os
import re
import sys
import tempfile
import zipfile
from pathlib import Path

HEX64_RE = re.compile(r"^[0-9a-f]{64}$")
MANIFEST_NAME = "SHA256SUMS.txt"


def parse_manifest(text: str) -> dict:
    entries = {}
    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        parts = line.split(None, 1)
        if len(parts) != 2:
            raise RuntimeError(f"MALFORMED_MANIFEST_LINE: {line}")
        digest, rel = parts[0].strip(), parts[1].strip()
        if not HEX64_RE.match(digest):
            raise RuntimeError(f"INVALID_HEX64: {digest}")
        if rel == MANIFEST_NAME or rel.endswith("/" + MANIFEST_NAME):
            raise RuntimeError(f"SELF_HASH_FORBIDDEN: {rel}")
        if rel in entries:
            raise RuntimeError(f"DUPLICATE_MANIFEST_LINE: {rel}")
        entries[rel] = digest
    return entries


def check_zip(zip_path: Path, pkg_dir: Path | None = None) -> int:
    if not zip_path.is_file():
        raise RuntimeError(f"ZIP_NOT_FOUND: {zip_path}")
    seen = set()
    members = {}
    with zipfile.ZipFile(zip_path, "r") as zf:
        for info in zf.infolist():
            name = info.filename
            if name.endswith("/"):
                continue
            if name in seen:
                raise RuntimeError(f"DUPLICATE_ZIP_ENTRY: {name}")
            seen.add(name)
            if name.endswith(".pyc") or "__pycache__/" in name:
                raise RuntimeError(f"BYTECODE_IN_ZIP: {name}")
            members[name] = zf.read(name)

    if MANIFEST_NAME not in members:
        raise RuntimeError(f"MISSING_MANIFEST: {MANIFEST_NAME}")
    manifest = parse_manifest(members[MANIFEST_NAME].decode("utf-8"))
    actual_non_manifest = set(members.keys()) - {MANIFEST_NAME}
    manifest_keys = set(manifest.keys())
    if actual_non_manifest != manifest_keys:
        extra = sorted(actual_non_manifest - manifest_keys)
        missing = sorted(manifest_keys - actual_non_manifest)
        raise RuntimeError(f"BIJECTION_MISMATCH extra={extra} missing={missing}")

    for rel, expected in sorted(manifest.items()):
        got = hashlib.sha256(members[rel]).hexdigest()
        if got != expected:
            raise RuntimeError(f"SHA256_MISMATCH for {rel}: got={got} expected={expected}")

    if pkg_dir is not None:
        disk_files = {}
        for root, _, files in os.walk(pkg_dir):
            for fn in files:
                fp = Path(root).joinpath(fn)
                rel = fp.relative_to(pkg_dir).as_posix()
                disk_files[rel] = fp.read_bytes()
        if set(disk_files.keys()) != set(members.keys()):
            raise RuntimeError("DISK_ZIP_FILE_SET_MISMATCH")
        for rel, data in members.items():
            if disk_files[rel] != data:
                raise RuntimeError(f"DISK_ZIP_BYTE_MISMATCH: {rel}")

    return len(manifest)


def run_negative_tests(src_zip: Path) -> None:
    with zipfile.ZipFile(src_zip, "r") as zf:
        base_items = [(i.filename, zf.read(i.filename)) for i in zf.infolist() if not i.filename.endswith("/")]

    def make_zip(path: Path, items: list) -> None:
        with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED) as zout:
            for name, data in items:
                zout.writestr(name, data)

    cases = []
    with tempfile.TemporaryDirectory(prefix="w71_neg_") as td:
        tdir = Path(td)
        cases.append(("extra_unhashed_file", base_items + [("evil.txt", b"x")]))
        first_non = next(n for n, _ in base_items if n != MANIFEST_NAME)
        cases.append(("missing_manifest_file", [(n, d) for n, d in base_items if n != first_non]))
        cases.append(("byte_tamper", [(n, (d + b"!") if n == first_non else d) for n, d in base_items]))
        cases.append(("duplicate_zip_entry", base_items + [(first_non, dict(base_items)[first_non])]))
        cases.append(("pyc_bytecode_injection", base_items + [("bad.pyc", b"pyc")]))
        man_bytes = dict(base_items)[MANIFEST_NAME].decode("utf-8")
        first_man_line = next(ln for ln in man_bytes.splitlines() if ln.strip())
        dup_man = (man_bytes.rstrip("\n") + "\n" + first_man_line + "\n").encode("utf-8")
        cases.append(("duplicate_manifest_line", [(n, dup_man if n == MANIFEST_NAME else d) for n, d in base_items]))
        cases.append(("missing_manifest", [(n, d) for n, d in base_items if n != MANIFEST_NAME]))

        passed = 0
        for label, items in cases:
            zp = tdir.joinpath(f"{label}.zip")
            make_zip(zp, items)
            rejected = False
            try:
                check_zip(zp)
            except RuntimeError:
                rejected = True
            if not rejected:
                raise RuntimeError(f"NEGATIVE_TEST_FAILED_TO_REJECT: {label}")
            passed += 1
        print(f"ZIP_NEGATIVE_TESTS: {passed}/7 REJECTED PASS")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--zip-path", required=True)
    ap.add_argument("--pkg-dir", default="")
    ap.add_argument("--run-neg", action="store_true")
    args = ap.parse_args()

    pkg_dir = Path(args.pkg_dir) if args.pkg_dir else None
    count = check_zip(Path(args.zip_path), pkg_dir=pkg_dir)
    print(f"MANIFEST_BIJECTION: {count}/{count} PASS")
    if pkg_dir is not None:
        print(f"DISK_ZIP_BYTE_IDENTITY: {count + 1}/{count + 1} PASS")
    if args.run_neg:
        run_negative_tests(Path(args.zip_path))
    print("PASS: ARCHIVE_COMPLETENESS_W71_VERIFIED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
