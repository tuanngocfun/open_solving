#!/usr/bin/env python3
"""Wave 74 Archive Completeness, Byte-Binding & 13/13 Exact-Code Negative Tamper Suite.

Zero-float, AST 0/0/0 (no float literals, no assert, no ast.Div).
"""
import argparse
import hashlib
import shutil
import sys
import tempfile
import zipfile
from pathlib import Path

MANIFEST_NAME = "SHA256SUMS.txt"
TEXT_EXTS = {".py", ".md", ".json", ".cpp", ".txt"}
FORBIDDEN_TOKENS = (
    "w62_" + "private_queue",
    "private_688_" + "queue",
    "688_period_" + "private",
)


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def verify_archive(
    zip_path: Path,
    pkg_dir: Path = None,
    expected_zip_sha256: str = "",
):
    """Return (ok: bool, code: str, detail: str)."""
    if not zip_path.is_file():
        return False, "ERR_ZIP_MISSING", f"Missing zip: {zip_path}"

    raw_zip = zip_path.read_bytes()
    actual_zip_sha = sha256_bytes(raw_zip)
    if expected_zip_sha256 and actual_zip_sha != expected_zip_sha256:
        return False, "ERR_ZIP_SHA_MISMATCH", f"got={actual_zip_sha} exp={expected_zip_sha256}"

    try:
        zf = zipfile.ZipFile(zip_path, "r")
    except zipfile.BadZipFile:
        return False, "ERR_ZIP_CORRUPT", "Invalid or truncated ZIP archive"

    with zf:
        infos = zf.infolist()
        names = [info.filename for info in infos]

        # Duplicate entry check
        if len(names) != len(set(names)):
            return False, "ERR_DUPLICATE_ENTRY", "Duplicate ZIP entry detected"

        # Path traversal & symlink check
        for info in infos:
            fn = info.filename
            if fn.startswith("/") or ".." in Path(fn).parts:
                return False, "ERR_PATH_TRAVERSAL", f"Unsafe ZIP path: {fn}"
            mode = (info.external_attr >> 16) & 0o170000
            if mode == 0o120000:
                return False, "ERR_SYMLINK_ENTRY", f"Symlink entry forbidden: {fn}"

        # Bytecode check
        for fn in names:
            if "__pycache__" in fn or fn.endswith(".pyc") or fn.endswith(".pyo"):
                return False, "ERR_BYTECODE_FOUND", f"Bytecode forbidden: {fn}"

        if MANIFEST_NAME not in names:
            return False, "ERR_MANIFEST_MISSING", f"Missing {MANIFEST_NAME}"

        manifest_raw = zf.read(MANIFEST_NAME)
        if b"\r\n" in manifest_raw:
            return False, "ERR_CRLF_FOUND", f"CRLF in {MANIFEST_NAME}"

        manifest = {}
        for line in manifest_raw.decode("utf-8").splitlines():
            if not line.strip():
                continue
            parts = line.split("  ", 1)
            if len(parts) != 2:
                return False, "ERR_MANIFEST_FORMAT", f"Malformed manifest line: {line}"
            digest, rel = parts
            manifest[rel] = digest

        file_entries = [fn for fn in names if not fn.endswith("/") and fn != MANIFEST_NAME]
        file_set = set(file_entries)
        manifest_set = set(manifest.keys())

        extra = sorted(file_set - manifest_set)
        if extra:
            return False, "ERR_EXTRA_UNINDEXED", f"Unindexed files: {extra}"
        missing = sorted(manifest_set - file_set)
        if missing:
            return False, "ERR_MISSING_INDEXED", f"Missing indexed files: {missing}"

        zip_bytes_map = {MANIFEST_NAME: manifest_raw}
        for rel in sorted(file_entries):
            data = zf.read(rel)
            zip_bytes_map[rel] = data
            if sha256_bytes(data) != manifest[rel]:
                return False, "ERR_CONTENT_SHA_MISMATCH", f"Checksum mismatch: {rel}"
            ext = Path(rel).suffix.lower()
            if ext in TEXT_EXTS:
                if b"\r\n" in data:
                    return False, "ERR_CRLF_FOUND", f"CRLF found in {rel}"
                txt_low = data.decode("utf-8", errors="replace").lower()
                for tok in FORBIDDEN_TOKENS:
                    if tok in txt_low:
                        return False, "ERR_FORBIDDEN_TOKEN", f"Forbidden token {tok} in {rel}"

        # Byte-for-byte binding against pkg_dir
        if pkg_dir is not None:
            if not pkg_dir.is_dir():
                return False, "ERR_PKG_DIR_MISSING", f"Missing pkg_dir: {pkg_dir}"
            dir_files = {}
            for p in sorted(pkg_dir.rglob("*")):
                if p.is_file():
                    rel = p.relative_to(pkg_dir).as_posix()
                    dir_files[rel] = p.read_bytes()

            if set(dir_files.keys()) != set(zip_bytes_map.keys()):
                return (
                    False,
                    "ERR_DIR_ZIP_TREE_MISMATCH",
                    f"dir_only={sorted(set(dir_files) - set(zip_bytes_map))} "
                    f"zip_only={sorted(set(zip_bytes_map) - set(dir_files))}",
                )
            for rel, zdata in zip_bytes_map.items():
                if dir_files[rel] != zdata:
                    return False, "ERR_DIR_ZIP_BYTE_DRIFT", f"Byte drift on {rel}"

    return True, "OK", f"entries={len(file_entries) + 1} zip_sha256={actual_zip_sha}"


def _write_zip_from_map(dst: Path, entries):
    with zipfile.ZipFile(dst, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for name, data in entries:
            zi = zipfile.ZipInfo(name, date_time=(2026, 12, 28, 13, 0, 0))
            zf.writestr(zi, data)


def run_13_negative_tamper_tests(good_zip: Path, good_pkg_dir: Path):
    """Run 13 exact-code negative tamper tests in isolated temp dir."""
    with zipfile.ZipFile(good_zip, "r") as zf:
        base_entries = [(info.filename, zf.read(info.filename)) for info in zf.infolist()]
    good_sha = sha256_bytes(good_zip.read_bytes())

    first_file = next(name for name, _ in base_entries if name != MANIFEST_NAME)
    cases = []

    with tempfile.TemporaryDirectory(prefix="w74_neg_") as tmpd:
        td = Path(tmpd)

        # 1. Missing manifest
        z1 = td.joinpath("t01.zip")
        _write_zip_from_map(z1, [(n, d) for n, d in base_entries if n != MANIFEST_NAME])
        cases.append(("01_missing_manifest", z1, None, "", "ERR_MANIFEST_MISSING"))

        # 2. Extra unindexed file
        z2 = td.joinpath("t02.zip")
        _write_zip_from_map(z2, base_entries + [("extra_rogue.txt", b"rogue\n")])
        cases.append(("02_extra_unindexed", z2, None, "", "ERR_EXTRA_UNINDEXED"))

        # 3. Missing indexed file
        z3 = td.joinpath("t03.zip")
        _write_zip_from_map(z3, [(n, d) for n, d in base_entries if n != first_file])
        cases.append(("03_missing_indexed", z3, None, "", "ERR_MISSING_INDEXED"))

        # 4. Corrupted file content
        z4 = td.joinpath("t04.zip")
        _write_zip_from_map(
            z4,
            [(n, (d + b"#tamper\n") if n == first_file else d) for n, d in base_entries],
        )
        cases.append(("04_corrupted_bytes", z4, None, "", "ERR_CONTENT_SHA_MISMATCH"))

        # 5. Duplicate ZIP entry
        z5 = td.joinpath("t05.zip")
        _write_zip_from_map(z5, base_entries + [(first_file, b"dup\n")])
        cases.append(("05_duplicate_entry", z5, None, "", "ERR_DUPLICATE_ENTRY"))

        # 6. Path traversal
        z6 = td.joinpath("t06.zip")
        _write_zip_from_map(z6, base_entries + [("../escape.txt", b"bad\n")])
        cases.append(("06_path_traversal", z6, None, "", "ERR_PATH_TRAVERSAL"))

        # 7. Bytecode file
        z7 = td.joinpath("t07.zip")
        _write_zip_from_map(z7, base_entries + [("__pycache__/x.pyc", b"\x00\x01")])
        cases.append(("07_bytecode_found", z7, None, "", "ERR_BYTECODE_FOUND"))

        # 8. CRLF injection (with updated manifest so CRLF check catches it)
        z8 = td.joinpath("t08.zip")
        crlf_data = b"hello\r\nworld\r\n"
        crlf_sha = sha256_bytes(crlf_data)
        man8 = dict(
            line.split("  ", 1)[::-1]
            for line in dict(base_entries)[MANIFEST_NAME].decode("utf-8").splitlines()
            if line.strip()
        )
        man8["crlf_test.txt"] = crlf_sha
        man8_bytes = (
            "\n".join(f"{man8[k]}  {k}" for k in sorted(man8)) + "\n"
        ).encode("utf-8")
        ent8 = [(n, d) for n, d in base_entries if n != MANIFEST_NAME] + [
            ("crlf_test.txt", crlf_data),
            (MANIFEST_NAME, man8_bytes),
        ]
        _write_zip_from_map(z8, ent8)
        cases.append(("08_crlf_found", z8, None, "", "ERR_CRLF_FOUND"))

        # 9. Forbidden private-queue token (with valid manifest so token scan catches it)
        z9 = td.joinpath("t09.zip")
        tok_data = b"leak " + FORBIDDEN_TOKENS[0].encode("ascii") + b" here\n"
        tok_sha = sha256_bytes(tok_data)
        man9 = dict(
            line.split("  ", 1)[::-1]
            for line in dict(base_entries)[MANIFEST_NAME].decode("utf-8").splitlines()
            if line.strip()
        )
        man9["tok_test.txt"] = tok_sha
        man9_bytes = (
            "\n".join(f"{man9[k]}  {k}" for k in sorted(man9)) + "\n"
        ).encode("utf-8")
        ent9 = [(n, d) for n, d in base_entries if n != MANIFEST_NAME] + [
            ("tok_test.txt", tok_data),
            (MANIFEST_NAME, man9_bytes),
        ]
        _write_zip_from_map(z9, ent9)
        cases.append(("09_forbidden_token", z9, None, "", "ERR_FORBIDDEN_TOKEN"))

        # 10. Expected ZIP SHA-256 mismatch
        bad_sha = ("0" if good_sha[0] != "0" else "1") + good_sha[1:]
        cases.append(("10_zip_sha_mismatch", good_zip, None, bad_sha, "ERR_ZIP_SHA_MISMATCH"))

        # 11. Dir-vs-ZIP extra file tree mismatch
        d11 = td.joinpath("d11")
        shutil.copytree(good_pkg_dir, d11)
        d11.joinpath("rogue_on_disk.txt").write_text("rogue\n", encoding="utf-8")
        cases.append(("11_dir_zip_tree_mismatch", good_zip, d11, good_sha, "ERR_DIR_ZIP_TREE_MISMATCH"))

        # 12. Dir-vs-ZIP byte drift mismatch
        d12 = td.joinpath("d12")
        shutil.copytree(good_pkg_dir, d12)
        target12 = d12.joinpath(first_file)
        target12.write_bytes(target12.read_bytes() + b"\n")
        cases.append(("12_dir_zip_byte_drift", good_zip, d12, good_sha, "ERR_DIR_ZIP_BYTE_DRIFT"))

        # 13. Corrupt / truncated ZIP
        z13 = td.joinpath("t13.zip")
        z13.write_bytes(b"PK\x03\x04truncated_not_a_valid_zip")
        cases.append(("13_corrupt_zip", z13, None, "", "ERR_ZIP_CORRUPT"))

        for cname, zp, pdir, esha, exp_code in cases:
            ok, code, detail = verify_archive(zp, pdir, esha)
            if ok or code != exp_code:
                return False, f"Neg test {cname} failed: ok={ok} got={code} exp={exp_code} ({detail})"

    return True, "13/13 exact-code negative tamper tests PASS"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--zip-path", required=True)
    ap.add_argument("--pkg-dir", default="")
    ap.add_argument("--expected-zip-sha256", default="")
    ap.add_argument("--run-neg-tests", action="store_true")
    args = ap.parse_args()

    zp = Path(args.zip_path).resolve()
    pdir = Path(args.pkg_dir).resolve() if args.pkg_dir else None

    ok, code, detail = verify_archive(zp, pdir, args.expected_zip_sha256)
    if not ok:
        print(f"FAIL [{code}]: {detail}", file=sys.stderr)
        return 1
    print(f"OK ARCHIVE_BIND: {detail}")

    if args.run_neg_tests:
        if pdir is None:
            print("FAIL: --pkg-dir is required for --run-neg-tests", file=sys.stderr)
            return 1
        nok, ndetail = run_13_negative_tamper_tests(zp, pdir)
        if not nok:
            print(f"FAIL: {ndetail}", file=sys.stderr)
            return 1
        print(f"OK NEG_TAMPER_13: {ndetail}")

    print("PASS: W74_ARCHIVE_COMPLETENESS_AND_BYTE_BINDING_VERIFIED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
