#!/usr/bin/env python3
"""Wave 72 bijective ZIP manifest + disk-ZIP byte match + 7/7 negative tamper tests.
AST 0/0/0 compliant.
"""
import argparse
import hashlib
import shutil
import tempfile
import zipfile
from pathlib import Path

FORBIDDEN_BYTES = [b"/working_dir", b"/root/", b"api_key", b"ghp_", b"xoxb-"]


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def verify_zip_against_dir(zip_path: Path, pkg_dir: Path) -> int:
    with zipfile.ZipFile(zip_path, "r") as zf:
        names = zf.namelist()
        if len(names) != len(set(names)):
            raise RuntimeError("ZIP_DUPLICATE_MEMBER")
        zip_map = {n: zf.read(n) for n in names}

    if "SHA256SUMS.txt" not in zip_map:
        raise RuntimeError("ZIP_MISSING_MANIFEST")

    disk_files = {}
    for fp in sorted(pkg_dir.rglob("*")):
        if fp.is_file():
            rel = fp.relative_to(pkg_dir).as_posix()
            disk_files[rel] = fp.read_bytes()

    if set(zip_map.keys()) != set(disk_files.keys()):
        raise RuntimeError("ZIP_DISK_FILE_SET_MISMATCH")

    for rel, raw in disk_files.items():
        if zip_map[rel] != raw:
            raise RuntimeError(f"ZIP_DISK_BYTE_MISMATCH: {rel}")

    manifest_lines = zip_map["SHA256SUMS.txt"].decode("utf-8").splitlines()
    manifest_map = {}
    for ln in manifest_lines:
        if not ln.strip():
            continue
        parts = ln.split("  ", 1)
        if len(parts) != 2:
            raise RuntimeError(f"MANIFEST_BAD_LINE: {ln}")
        manifest_map[parts[1]] = parts[0]

    expected_keys = set(zip_map.keys()) - {"SHA256SUMS.txt"}
    if set(manifest_map.keys()) != expected_keys:
        raise RuntimeError("MANIFEST_NOT_BIJECTIVE")

    for rel, expected_sha in manifest_map.items():
        raw = zip_map[rel]
        if sha256_bytes(raw) != expected_sha:
            raise RuntimeError(f"MANIFEST_SHA_MISMATCH: {rel}")
        if raw.count(b"\r\n") != 0:
            raise RuntimeError(f"CRLF_DETECTED: {rel}")
        if Path(rel).name != "run_w72_unified_gate.py" and Path(rel).name != "check_archive_completeness_w72.py":
            for tok in FORBIDDEN_BYTES:
                if tok in raw:
                    raise RuntimeError(f"FORBIDDEN_TOKEN_IN_ZIP: {rel}")

    return len(zip_map)


def run_negative_tests(zip_path: Path, pkg_dir: Path) -> int:
    def expect_fail(label: str, mutator) -> None:
        with tempfile.TemporaryDirectory() as td:
            tdir = Path(td).joinpath("pkg")
            shutil.copytree(pkg_dir, tdir)
            tzip = Path(td).joinpath("tampered.zip")
            mutator(tdir, tzip)
            failed = False
            try:
                verify_zip_against_dir(tzip, tdir)
            except Exception:
                failed = True
            if not failed:
                raise RuntimeError(f"NEG_TEST_DID_NOT_REJECT: {label}")
            print(f"OK NEG_REJECT {label}")

    def pack(src: Path, dst: Path) -> None:
        with zipfile.ZipFile(dst, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            for fp in sorted(src.rglob("*")):
                if fp.is_file():
                    zf.write(fp, arcname=fp.relative_to(src).as_posix())

    # 1. Missing file in ZIP
    def m1(tdir: Path, tzip: Path) -> None:
        pack(tdir, tzip)
        tdir.joinpath("extra_on_disk.txt").write_text("x\n", encoding="utf-8")

    # 2. Extra file in ZIP
    def m2(tdir: Path, tzip: Path) -> None:
        with zipfile.ZipFile(tzip, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            for fp in sorted(tdir.rglob("*")):
                if fp.is_file():
                    zf.write(fp, arcname=fp.relative_to(tdir).as_posix())
            zf.writestr("rogue.txt", b"rogue\n")

    # 3. Corrupted byte in ZIP
    def m3(tdir: Path, tzip: Path) -> None:
        with zipfile.ZipFile(tzip, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            for fp in sorted(tdir.rglob("*")):
                if fp.is_file():
                    rel = fp.relative_to(tdir).as_posix()
                    raw = fp.read_bytes()
                    if rel.endswith(".json"):
                        raw = raw + b" "
                    zf.writestr(rel, raw)

    # 4. Manifest SHA mismatch
    def m4(tdir: Path, tzip: Path) -> None:
        mf = tdir.joinpath("SHA256SUMS.txt")
        mf.write_text(mf.read_text(encoding="utf-8").replace("a", "b", 1), encoding="utf-8")
        pack(tdir, tzip)

    # 5. Missing manifest entry
    def m5(tdir: Path, tzip: Path) -> None:
        mf = tdir.joinpath("SHA256SUMS.txt")
        lines = mf.read_text(encoding="utf-8").splitlines()
        mf.write_text("\n".join(lines[1:]) + "\n", encoding="utf-8")
        pack(tdir, tzip)

    # 6. CRLF injection
    def m6(tdir: Path, tzip: Path) -> None:
        target = tdir.joinpath("05_issue4_support_and_ledger", "ISSUE4_251_LEDGER_FEASIBILITY.md")
        raw = target.read_bytes().replace(b"\n", b"\r\n", 1)
        target.write_bytes(raw)
        pack(tdir, tzip)

    # 7. Forbidden token injection
    def m7(tdir: Path, tzip: Path) -> None:
        target = tdir.joinpath("05_issue4_support_and_ledger", "ISSUE4_251_LEDGER_FEASIBILITY.md")
        target.write_bytes(target.read_bytes() + b"/working_dir/leak\n")
        mf = tdir.joinpath("SHA256SUMS.txt")
        lines = []
        for fp in sorted(tdir.rglob("*")):
            if fp.is_file() and fp.name != "SHA256SUMS.txt":
                rel = fp.relative_to(tdir).as_posix()
                lines.append(f"{sha256_bytes(fp.read_bytes())}  {rel}")
        mf.write_text("\n".join(lines) + "\n", encoding="utf-8")
        pack(tdir, tzip)

    for label, fn in [
        ("missing_in_zip", m1),
        ("extra_in_zip", m2),
        ("corrupted_byte", m3),
        ("manifest_sha_mismatch", m4),
        ("manifest_missing_entry", m5),
        ("crlf_injection", m6),
        ("forbidden_token", m7),
    ]:
        expect_fail(label, fn)
    return 7


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--zip-path", required=True)
    ap.add_argument("--pkg-dir", required=True)
    ap.add_argument("--run-neg", action="store_true")
    args = ap.parse_args()

    zip_path = Path(args.zip_path).resolve()
    pkg_dir = Path(args.pkg_dir).resolve()
    count = verify_zip_against_dir(zip_path, pkg_dir)
    print(f"OK ARCHIVE_BIJECTIVE_AND_BYTE_MATCH entries={count}/{count}")
    if args.run_neg:
        neg = run_negative_tests(zip_path, pkg_dir)
        print(f"OK NEGATIVE_TAMPER_TESTS {neg}/7 rejected")
    print("PASS: W72_ARCHIVE_COMPLETENESS_VERIFIED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
