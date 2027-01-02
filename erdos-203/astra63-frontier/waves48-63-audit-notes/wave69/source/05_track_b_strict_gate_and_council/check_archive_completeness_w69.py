#!/usr/bin/env python3
"""
Wave 69 Track B3: Bijective ZIP Completeness & Integrity Verifier.

Enforces strict 1-to-1 bijection between every member in the ZIP archive (excluding
SHA256SUMS.txt itself) and SHA256SUMS.txt, rejecting:
  1. extra_unhashed_file
  2. missing_manifest_file
  3. byte_tamper
  4. duplicate_zip_entry
  5. pyc_bytecode_injection
  6. duplicate_manifest_line
  7. missing_manifest
AST 0/0/0 compliant.
"""

import argparse
import hashlib
import tempfile
import zipfile
from pathlib import Path


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def verify_zip_bijection(zip_path: Path) -> dict:
    require(zip_path.is_file(), f"Archive not found: {zip_path}")
    with zipfile.ZipFile(zip_path, "r") as zf:
        infos = [info for info in zf.infolist() if not info.is_dir()]
        names = [info.filename for info in infos]
        require(len(names) == len(set(names)), "Duplicate ZIP member entry detected")

        for name in names:
            if name.endswith(".pyc") or "__pycache__" in name.split("/"):
                raise ValueError(f"Bytecode entry forbidden in archive: {name}")

        require("SHA256SUMS.txt" in names, "Missing SHA256SUMS.txt manifest in archive")
        manifest_raw = zf.read("SHA256SUMS.txt").decode("utf-8")
        manifest_map = {}
        for lineno, line in enumerate(manifest_raw.splitlines(), start=1):
            stripped = line.strip()
            if not stripped:
                continue
            parts = stripped.split(None, 1)
            require(len(parts) == 2, f"Malformed manifest line {lineno}")
            digest, relpath = parts[0].lower(), parts[1].strip()
            require(len(digest) == 64 and all(c in "0123456789abcdef" for c in digest),
                    f"Invalid SHA-256 hex on line {lineno}")
            require(relpath not in manifest_map, f"Duplicate manifest entry: {relpath}")
            require(relpath != "SHA256SUMS.txt", "Manifest must not self-hash SHA256SUMS.txt")
            manifest_map[relpath] = digest

        require(len(manifest_map) > 0, "Empty SHA256SUMS.txt manifest")
        archive_files = {n for n in names if n != "SHA256SUMS.txt"}

        extra = sorted(archive_files - set(manifest_map.keys()))
        missing = sorted(set(manifest_map.keys()) - archive_files)
        require(not extra, f"Extra unhashed file(s) in ZIP: {extra}")
        require(not missing, f"Manifest file(s) missing from ZIP: {missing}")

        for relpath, expected_sha in sorted(manifest_map.items()):
            actual_sha = hashlib.sha256(zf.read(relpath)).hexdigest()
            require(actual_sha == expected_sha, f"SHA-256 mismatch for {relpath}: {actual_sha} != {expected_sha}")

    return {"members_verified": len(manifest_map), "total_zip_entries": len(names)}


def run_negative_tamper_tests(base_zip: Path) -> int:
    """Runs 7/7 negative ZIP tamper tests against cloned temporary archives."""
    with zipfile.ZipFile(base_zip, "r") as zf:
        orig_entries = [(info.filename, zf.read(info.filename)) for info in zf.infolist() if not info.is_dir()]

    def write_entries(target: Path, entries):
        with zipfile.ZipFile(target, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            for name, data in entries:
                zf.writestr(name, data)

    def expect_fail(label: str, path: Path):
        try:
            verify_zip_bijection(path)
        except ValueError as err:
            print(f"  [ZIP NEG PASS] {label}: rejected ({str(err)[:96]})")
            return
        raise RuntimeError(f"[ZIP NEG FAIL] {label} was NOT rejected!")

    with tempfile.TemporaryDirectory() as tmpd:
        tp = Path(tmpd)
        # 1. extra_unhashed_file
        p1 = tp.joinpath("neg1_extra.zip")
        write_entries(p1, orig_entries + [("unhashed_rogue.txt", b"rogue")])
        expect_fail("extra_unhashed_file", p1)

        # 2. missing_manifest_file
        p2 = tp.joinpath("neg2_missing_file.zip")
        first_non_manifest = next(n for n, _ in orig_entries if n != "SHA256SUMS.txt")
        write_entries(p2, [(n, d) for n, d in orig_entries if n != first_non_manifest])
        expect_fail("missing_manifest_file", p2)

        # 3. byte_tamper
        p3 = tp.joinpath("neg3_byte_tamper.zip")
        tampered = [(n, (d + b"X") if n == first_non_manifest else d) for n, d in orig_entries]
        write_entries(p3, tampered)
        expect_fail("byte_tamper", p3)

        # 4. duplicate_zip_entry
        p4 = tp.joinpath("neg4_dup_entry.zip")
        dup_item = next((n, d) for n, d in orig_entries if n == first_non_manifest)
        write_entries(p4, orig_entries + [dup_item])
        expect_fail("duplicate_zip_entry", p4)

        # 5. pyc_bytecode_injection
        p5 = tp.joinpath("neg5_pyc.zip")
        pyc_data = b"bytecode"
        pyc_sha = hashlib.sha256(pyc_data).hexdigest()
        man_plus = []
        for n, d in orig_entries:
            if n == "SHA256SUMS.txt":
                man_plus.append((n, d + f"{pyc_sha}  __pycache__/x.pyc\n".encode("utf-8")))
            else:
                man_plus.append((n, d))
        man_plus.append(("__pycache__/x.pyc", pyc_data))
        write_entries(p5, man_plus)
        expect_fail("pyc_bytecode_injection", p5)

        # 6. duplicate_manifest_line
        p6 = tp.joinpath("neg6_dup_manifest.zip")
        dup_man = []
        for n, d in orig_entries:
            if n == "SHA256SUMS.txt":
                first_line = d.decode("utf-8").splitlines()[0]
                dup_man.append((n, d + (first_line + "\n").encode("utf-8")))
            else:
                dup_man.append((n, d))
        write_entries(p6, dup_man)
        expect_fail("duplicate_manifest_line", p6)

        # 7. missing_manifest
        p7 = tp.joinpath("neg7_no_manifest.zip")
        write_entries(p7, [(n, d) for n, d in orig_entries if n != "SHA256SUMS.txt"])
        expect_fail("missing_manifest", p7)

    return 7


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("zip_path", help="Path to Wave 69 ZIP archive")
    ap.add_argument("--run-neg", action="store_true", help="Run 7/7 negative ZIP tamper tests")
    args = ap.parse_args()

    zp = Path(args.zip_path)
    res = verify_zip_bijection(zp)
    print(f"BIJECTIVE_ZIP_CHECK: {res['members_verified']}/{res['members_verified']} members PASS "
          f"(total_entries={res['total_zip_entries']})")
    if args.run_neg:
        neg = run_negative_tamper_tests(zp)
        print(f"ZIP_NEGATIVE_TESTS: {neg}/7 REJECTED PASS")
    print("PASS: ARCHIVE_COMPLETENESS_W69_VERIFIED")


if __name__ == "__main__":
    main()
