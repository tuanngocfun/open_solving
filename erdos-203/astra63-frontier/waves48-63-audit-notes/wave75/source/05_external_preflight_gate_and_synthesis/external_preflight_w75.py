#!/usr/bin/env python3
"""Wave 75 External Preflight, Byte-Binding, Live Git/Transitive-Pin Verifier & 17/17 Negative Tamper Suite.

Designed to run externally BEFORE invoking any script inside --pkg-dir, and also
reused as the exact schema specification for inline Step 0.
Zero-float, AST 0/0/0 (no float literals, no assert, no ast.Div).
"""
import argparse
import hashlib
import os
import re
import shutil
import stat
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

MANIFEST_NAME = "SHA256SUMS.txt"
EXPECTED_REPO_HEAD = "d2f356e74a7061ca528047696392e9efad368655"
AUDIT_BASE_PARTS = ("erdos-203", "astra63-frontier", "waves48-63-audit-notes")
TEXT_EXTS = {".py", ".md", ".json", ".cpp", ".txt", ".tsv", ".jsonl"}
HEX64_RE = re.compile(r"^[0-9a-f]{64}$")
FORBIDDEN_TOKENS = (
    "w62_" + "private_queue",
    "private_688_" + "queue",
    "688_period_" + "private",
)

TRANSITIVE_PINS = (
    ("wave65/review/derived-h3/certify_beta11_h3_all_minors.py", "69e502a9421bd3ee49f93fc7ab90af40e154787abad5921e55d15cc5145569cd"),
    ("wave67/review/derived-ecpp/historical_cache_w66.json", "b336a3e54c91337dcce98030817fc76f7dd3decb2ac91f72fae2bf1c98d938bd"),
    ("wave67/review/derived-h3/verify_small_geometry.cpp", "7d7ba5c4dd7946c2deeaf1e0046f352e25c4bc5e18868ac35c2771564c4965ac"),
    ("wave67/review/derived-h3/check_large_q_remainders.py", "1c8b65f90a4d9e4d245b70511b5634ba49aa803dd0ee01db0a8b6217536be9c7"),
    ("wave72/review/tail/low_order_certificate.json", "175f0087d175b63138d2f715924dc36c6583a7f51f0a91804493e09bcd7106eb"),
    ("wave72/review/tail/verify_low_order.py", "60f05e7bdf9d3ed19b7870453bb8180c228456557b3f2eff2d3baeea1f26884e"),
    ("wave73/review/h3/verify_all48_scope.py", "199b38ea529fa348bbe69430e2590f4d5453cdf1ade83a2829f54673f4832c74"),
    ("wave73/review/h3/replay_factor_inputs.py", "03c87d0d3297bd49f7dce8b888ba3094613985f5598c2fecde4635f912fc9576"),
    ("wave73/review/h3/test_scope_regressions.py", "09130c535e6d026bcc664019f3fac87f7a7fee4811c6cc8771b71304573d97e6"),
    ("wave73/source/01_h3_full_48_support_ledger/h3_support_all48.jsonl", "92bf70ce21ebb023e5b9b467d39a933efc3917f71b61f6cc0221f9facb4138b2"),
    ("wave73/review/peeling/mixed_floor_corrections.json", "1f5a9a888b2377e404f70ba11639c559cc5c484d6ad404e812e441453f313032"),
    ("wave73/source/04_locked_upstream_tracks/run_w73_upstream_scoped_checks.py", "433c9d04f4cc309f587b597988c15682dde1ec3a364d94c3ceba76d00c665b54"),
    ("wave74/review/algebra/check_reciprocal_branch.py", "4f59d00d7dc3ee96e23bb9178a3256a7f5ceab05256ac7d1e7ace5251c53a89a"),
    ("wave74/review/algebra/check_h3_det_content.py", "c37b90f723046310e677405968727faa8feccba365be8e03379dbea20d373061"),
    ("wave74/review/algebra/check_d2_extra_case.py", "d7ef02255a0e59d04aedcbf069db6165b23c7ad04ebce62f77623bcf6fc3d29a"),
    ("wave74/review/cutoff/independent_cutoff.py", "9255797fca8eb513da837d89773be70e63e673fd4984c6bd9f1fa0a196ed6a99"),
    ("wave74/review/local/check_partition.py", "8fa5d38a03b31a3e625a54ac8e5f5539b01eefddd69960eb07518bff1e284255"),
    ("wave74/review/geometry/verify_geometry_independent.py", "235160256a9c0b0af6ee9fb4011852617954011485cbf04f9c5ca0ff2127e3ad"),
    ("wave74/review/census/verify_output.py", "6d9c9afc5355daec5b19b96d4b0055f026d452c7869124a0335c84a948ad4162"),
    ("wave74/review/census/run_any_d2.py", "1ec59d8e439af3ed0c4b107e148b939bfd16af7a97ffc7d8095b389e6c101925"),
    ("wave74/review/census/verify_toy.py", "4ff2f3720f48b3535660fe9ac460d4c0d6c000bea5197bde2037465a608d3ec6"),
    ("wave74/review/root/verify_pinned_archive.py", "531ea1def8d0201ec0e54e8fda9b448ac211a32ab20f58502a99644b9d4cf420"),
    ("wave74/review/gate/GATE_AUDIT.md", "e991f311780be797faa89c0d28a35e43340f02425bd55aea4ec4112ca4f74a12"),
    ("wave74/source/05_byte_bound_gate_and_synthesis/check_archive_completeness_w74.py", "214cdaee19787933dcd0ecd5ed98f32754a244c99d4fe03e431e1c5a27056a8f"),
    ("wave74/source/05_byte_bound_gate_and_synthesis/run_w74_unified_gate.py", "2033eb2a932458d3d35db2b5ea70781316ab741dbed59c155b51034fa0c1ad27"),
    ("wave74/source/02_incidence_peeling_and_escape/w74_mixed_pools.cpp", "a1e7fce86a60b393cbe4a3a28007e9f892531b208b8261e210a45057ee4195c1"),
    ("wave67/source/02_ecpp_strict_and_cache/verify_ecpp_strict_w67.py", "b891a90ca71aff3119f829b7862d40b41b2f82cd743f5bb1b9e214e1d7a40318"),
    ("wave65/review/derived-primality/verify_max_primes.py", "4ffe600fc7151e1caad409a936777bdf4d98cbe41443ef92f57f56c9cab1f49d"),
    ("wave65/review/derived-h3/h3_full_pinned.tsv", "62cac62ccee61cf23342d1f0a6ad64cf7ffa816eddcb8f292d2dee8e19285b50"),
    ("wave65/review/derived-primality/max_primes.json", "28d5a54e1b21d05242cdca5a40e5ff754d52c7ca8ff15447ea90caec591ac0fd"),
    ("wave66/source/01_issue4_live_and_primality/p173_ecpp_cert.json", "d91701512bcea764d73354a96bf83516817b93f6be6a50cfa0650c1736b7b65e"),
    ("wave70/source/02_track_a_consolidated_strict_primality_and_geometry/run_w70_strict_primality_and_geometry.py", "ad399279a1ee7d72680b5d450d8629bb1142c97d6cfb026bdd28002c615a26ac"),
    ("wave67/review/derived-finite/d1_strict_corrected_w66_250.tsv", "af115f8341cbb0c9097883f286fecd8fe0db6913ade2c67e1659186a2f96f22e"),
    ("wave66/source/03_dir1_2m_2p5m_14col/gl_2M_2p5M_w66_250_14col.tsv", "bea5052c7f2ec7c2b96bf7059c4958fb5225e9dce37576387fc7c46e0fb057d5"),
    ("wave66/source/03_dir1_2m_2p5m_14col/gl_2M_2p5M_w66_250_raw.tsv", "2bf30c797151dde559f3b5e443c15c01ed1d5fe3e249b9f18ed0ba33b9830111"),
    ("wave66/source/03_dir1_2m_2p5m_14col/chunk_2m_w66_250_in.tsv", "52d6329063129985f45be42b182a0f49281ec727be385189f0fda51e5aac0e2c"),
    ("wave70/review/d1/independent_d1_full.py", "9860ea7ba32faa58efcac37cf2fbbb62f6e811f4a15688f30553284fbc5ec6a0"),
    ("wave66/source/02_issue3_replay_and_s18/s18_regen_in95_10.tsv", "55934b36fd007fb7e6e756fd7b4af648f0129e5d1e443a053db36f0535bd1ad0"),
    ("wave68/source/05_track_b_w64_provenance_and_s18_regen/s18_regen_in95_10_20_w68.tsv", "363af894ef14fdd795e4ccddd9fdf53d3ce8323a905a78b8089945f8e7d66b2c"),
    ("wave69/source/04_track_b_s17_191_audit_and_s18_batch40/s18_regen_in95_20_60_w69.tsv", "424cacf5f03f196bf58ff13768c3461eb2d0c4eeb003f8e963c6e479aeb279e5"),
    ("wave71/source/04_s18_fresh_replay_and_union/s18_fresh_in95_60_187_w71.tsv", "6a45fab3614fda22a42d476ceaddf047c9cd46ce638f4b709b8cbaf9833c0b62"),
    ("wave67/provenance-w64/selected/wave_63/w63_s5_S18/s18_in95_100_sb_w63.tsv", "3413714d49bfa8d55967c305f835a6d6f9437b00c7b9c796b1f06acf2b1da610"),
)


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def verify_repo_and_pins(repo_dir: Path):
    if not repo_dir.is_dir():
        return False, "ERR_REPO_MISSING", f"Missing repo_dir: {repo_dir}"
    head = subprocess.run(
        ["git", "-C", str(repo_dir), "rev-parse", "HEAD"],
        capture_output=True,
        text=True,
    )
    if head.returncode != 0 or head.stdout.strip() != EXPECTED_REPO_HEAD:
        return False, "ERR_REPO_HEAD_MISMATCH", f"got={head.stdout.strip()} exp={EXPECTED_REPO_HEAD}"
    st = subprocess.run(
        ["git", "-C", str(repo_dir), "status", "--porcelain"],
        capture_output=True,
        text=True,
    )
    if st.returncode != 0 or st.stdout.strip() != "":
        return False, "ERR_REPO_DIRTY", f"Dirty repo: {st.stdout.strip()}"

    base = repo_dir.joinpath(*AUDIT_BASE_PARTS)
    for rel, exp_sha in TRANSITIVE_PINS:
        fp = base.joinpath(*rel.split("/"))
        if not fp.is_file():
            return False, "ERR_UPSTREAM_PIN_MISMATCH", f"Missing pinned file: {rel}"
        raw = fp.read_bytes()
        got_sha = sha256_bytes(raw)
        if got_sha != exp_sha:
            return False, "ERR_UPSTREAM_PIN_MISMATCH", f"SHA mismatch {rel}: {got_sha} != {exp_sha}"
        if b"\r\n" in raw or b"\r" in raw:
            return False, "ERR_UPSTREAM_PIN_MISMATCH", f"CR/CRLF in pinned file {rel}"

    return True, "OK", f"HEAD={EXPECTED_REPO_HEAD} clean=True transitive_pins={len(TRANSITIVE_PINS)}"


def verify_archive(zip_path: Path, pkg_dir: Path = None, expected_zip_sha256: str = ""):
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
        if zf.testzip() is not None:
            return False, "ERR_ZIP_CORRUPT", "Corrupt CRC in ZIP archive"
        infos = zf.infolist()
        names = [info.filename for info in infos]

        if len(names) != len(set(names)):
            return False, "ERR_DUPLICATE_ENTRY", "Duplicate ZIP entry detected"

        for info in infos:
            fn = info.filename
            if fn.startswith("/") or "\\" in fn or ".." in Path(fn).parts:
                return False, "ERR_PATH_TRAVERSAL", f"Unsafe ZIP path: {fn}"
            mode = (info.external_attr >> 16) & 0o170000
            if mode == stat.S_IFLNK:
                return False, "ERR_SYMLINK_ENTRY", f"Symlink entry forbidden: {fn}"
            if not fn.endswith("/") and mode not in (0, stat.S_IFREG):
                return False, "ERR_NONREGULAR_MODE", f"Non-regular file mode {oct(mode)} on {fn}"

        for fn in names:
            if "__pycache__" in fn or fn.endswith(".pyc") or fn.endswith(".pyo"):
                return False, "ERR_BYTECODE_FOUND", f"Bytecode forbidden: {fn}"

        if MANIFEST_NAME not in names:
            return False, "ERR_MANIFEST_MISSING", f"Missing {MANIFEST_NAME}"

        manifest_raw = zf.read(MANIFEST_NAME)
        if b"\r\n" in manifest_raw:
            return False, "ERR_CRLF_FOUND", f"CRLF in {MANIFEST_NAME}"
        if b"\r" in manifest_raw:
            return False, "ERR_BARE_CR_FOUND", f"Bare CR in {MANIFEST_NAME}"

        manifest = {}
        for line in manifest_raw.decode("utf-8").splitlines():
            if not line.strip():
                continue
            parts = line.split("  ", 1)
            if len(parts) != 2 or not HEX64_RE.match(parts[0]):
                return False, "ERR_MANIFEST_FORMAT", f"Malformed manifest line: {line}"
            digest, rel = parts
            if rel in manifest:
                return False, "ERR_MANIFEST_DUP_ROW", f"Duplicate manifest row: {rel}"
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
                if b"\r" in data:
                    return False, "ERR_BARE_CR_FOUND", f"Bare CR found in {rel}"
                txt_low = data.decode("utf-8", errors="replace").lower()
                for tok in FORBIDDEN_TOKENS:
                    if tok in txt_low:
                        return False, "ERR_FORBIDDEN_TOKEN", f"Forbidden token {tok} in {rel}"

        if pkg_dir is not None:
            if not pkg_dir.is_dir():
                return False, "ERR_PKG_DIR_MISSING", f"Missing pkg_dir: {pkg_dir}"
            dir_files = {}
            for root_str, dirnames, filenames in os.walk(pkg_dir, followlinks=False):
                root_p = Path(root_str)
                for dname in dirnames:
                    dp = root_p.joinpath(dname)
                    st_mode = dp.lstat().st_mode
                    if stat.S_ISLNK(st_mode) or not stat.S_ISDIR(st_mode):
                        return False, "ERR_PKG_SYMLINK_OR_EMPTY_DIR", f"Non-dir/symlink dir: {dp}"
                    if not any(dp.iterdir()):
                        return False, "ERR_PKG_SYMLINK_OR_EMPTY_DIR", f"Empty directory: {dp}"
                for fname in filenames:
                    fp = root_p.joinpath(fname)
                    st_mode = fp.lstat().st_mode
                    if stat.S_ISLNK(st_mode) or not stat.S_ISREG(st_mode):
                        return False, "ERR_PKG_SYMLINK_OR_EMPTY_DIR", f"Symlink/non-reg file: {fp}"
                    rel = fp.relative_to(pkg_dir).as_posix()
                    dir_files[rel] = fp.read_bytes()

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


def _write_zip_from_entries(dst: Path, entries):
    with zipfile.ZipFile(dst, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for item in entries:
            if len(item) == 2:
                name, data = item
                ext_attr = (stat.S_IFREG | 0o644) << 16
            else:
                name, data, ext_attr = item
            zi = zipfile.ZipInfo(name, date_time=(2026, 12, 28, 14, 0, 0))
            zi.external_attr = ext_attr
            zf.writestr(zi, data)


def run_17_negative_tamper_tests(good_zip: Path, good_pkg_dir: Path):
    with zipfile.ZipFile(good_zip, "r") as zf:
        base_entries = [(info.filename, zf.read(info.filename)) for info in zf.infolist()]
    good_sha = sha256_bytes(good_zip.read_bytes())
    first_file = next(name for name, _ in base_entries if name != MANIFEST_NAME)
    base_man_raw = dict(base_entries)[MANIFEST_NAME]
    base_man_dict = dict(
        line.split("  ", 1)[::-1]
        for line in base_man_raw.decode("utf-8").splitlines()
        if line.strip()
    )

    def with_added_file(fname: str, fbytes: bytes):
        md = dict(base_man_dict)
        md[fname] = sha256_bytes(fbytes)
        mbytes = ("\n".join(f"{md[k]}  {k}" for k in sorted(md)) + "\n").encode("utf-8")
        return [(n, d) for n, d in base_entries if n != MANIFEST_NAME] + [
            (fname, fbytes),
            (MANIFEST_NAME, mbytes),
        ]

    cases = []
    with tempfile.TemporaryDirectory(prefix="w75_neg17_") as tmpd:
        td = Path(tmpd)

        z01 = td.joinpath("t01.zip")
        _write_zip_from_entries(z01, [(n, d) for n, d in base_entries if n != MANIFEST_NAME])
        cases.append(("01_missing_manifest", z01, None, "", "ERR_MANIFEST_MISSING"))

        z02 = td.joinpath("t02.zip")
        _write_zip_from_entries(z02, base_entries + [("extra_rogue.txt", b"rogue\n")])
        cases.append(("02_extra_unindexed", z02, None, "", "ERR_EXTRA_UNINDEXED"))

        z03 = td.joinpath("t03.zip")
        _write_zip_from_entries(z03, [(n, d) for n, d in base_entries if n != first_file])
        cases.append(("03_missing_indexed", z03, None, "", "ERR_MISSING_INDEXED"))

        z04 = td.joinpath("t04.zip")
        _write_zip_from_entries(
            z04,
            [(n, (d + b"#tamper\n") if n == first_file else d) for n, d in base_entries],
        )
        cases.append(("04_corrupted_bytes", z04, None, "", "ERR_CONTENT_SHA_MISMATCH"))

        z05 = td.joinpath("t05.zip")
        _write_zip_from_entries(z05, base_entries + [(first_file, b"dup\n")])
        cases.append(("05_duplicate_entry", z05, None, "", "ERR_DUPLICATE_ENTRY"))

        z06 = td.joinpath("t06.zip")
        _write_zip_from_entries(z06, base_entries + [("../escape.txt", b"bad\n")])
        cases.append(("06_path_traversal", z06, None, "", "ERR_PATH_TRAVERSAL"))

        z07 = td.joinpath("t07.zip")
        _write_zip_from_entries(z07, base_entries + [("__pycache__/x.pyc", b"\x00\x01")])
        cases.append(("07_bytecode_found", z07, None, "", "ERR_BYTECODE_FOUND"))

        z08 = td.joinpath("t08.zip")
        _write_zip_from_entries(z08, with_added_file("crlf_test.txt", b"hello\r\nworld\r\n"))
        cases.append(("08_crlf_found", z08, None, "", "ERR_CRLF_FOUND"))

        z09 = td.joinpath("t09.zip")
        tok_bytes = b"leak " + FORBIDDEN_TOKENS[0].encode("ascii") + b" here\n"
        _write_zip_from_entries(z09, with_added_file("tok_test.txt", tok_bytes))
        cases.append(("09_forbidden_token", z09, None, "", "ERR_FORBIDDEN_TOKEN"))

        bad_sha = ("0" if good_sha[0] != "0" else "1") + good_sha[1:]
        cases.append(("10_zip_sha_mismatch", good_zip, None, bad_sha, "ERR_ZIP_SHA_MISMATCH"))

        d11 = td.joinpath("d11")
        shutil.copytree(good_pkg_dir, d11)
        d11.joinpath("rogue_on_disk.txt").write_text("rogue\n", encoding="utf-8")
        cases.append(("11_dir_zip_tree_mismatch", good_zip, d11, good_sha, "ERR_DIR_ZIP_TREE_MISMATCH"))

        d12 = td.joinpath("d12")
        shutil.copytree(good_pkg_dir, d12)
        t12 = d12.joinpath(first_file)
        t12.write_bytes(t12.read_bytes() + b"\n")
        cases.append(("12_dir_zip_byte_drift", good_zip, d12, good_sha, "ERR_DIR_ZIP_BYTE_DRIFT"))

        z13 = td.joinpath("t13.zip")
        z13.write_bytes(b"PK\x03\x04truncated_not_a_valid_zip")
        cases.append(("13_corrupt_zip", z13, None, "", "ERR_ZIP_CORRUPT"))

        # 14. Duplicate manifest row
        z14 = td.joinpath("t14.zip")
        first_line = base_man_raw.decode("utf-8").splitlines()[0]
        dup_man = base_man_raw + (first_line + "\n").encode("utf-8")
        _write_zip_from_entries(
            z14,
            [(n, dup_man if n == MANIFEST_NAME else d) for n, d in base_entries],
        )
        cases.append(("14_manifest_dup_row", z14, None, "", "ERR_MANIFEST_DUP_ROW"))

        # 15. Bare CR found
        z15 = td.joinpath("t15.zip")
        _write_zip_from_entries(z15, with_added_file("bare_cr.txt", b"hello\rworld\n"))
        cases.append(("15_bare_cr_found", z15, None, "", "ERR_BARE_CR_FOUND"))

        # 16. Non-regular ZIP file mode (FIFO)
        z16 = td.joinpath("t16.zip")
        _write_zip_from_entries(
            z16,
            [(n, d) for n, d in base_entries] + [("fifo_entry.txt", b"x\n", (stat.S_IFIFO | 0o644) << 16)],
        )
        cases.append(("16_nonregular_mode", z16, None, "", "ERR_NONREGULAR_MODE"))

        # 17. Empty dir / symlink in pkg_dir
        d17 = td.joinpath("d17")
        shutil.copytree(good_pkg_dir, d17)
        d17.joinpath("empty_dir_tamper").mkdir()
        cases.append(("17_pkg_symlink_or_empty_dir", good_zip, d17, good_sha, "ERR_PKG_SYMLINK_OR_EMPTY_DIR"))

        for cname, zp, pdir, esha, exp_code in cases:
            ok, code, detail = verify_archive(zp, pdir, esha)
            if ok or code != exp_code:
                return False, f"Neg test {cname} failed: ok={ok} got={code} exp={exp_code} ({detail})"

    return True, "17/17 exact-code negative tamper tests PASS"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--zip-path", required=True)
    ap.add_argument("--pkg-dir", required=True)
    ap.add_argument("--repo-dir", required=True)
    ap.add_argument("--expected-zip-sha256", required=True)
    ap.add_argument("--run-neg-tests", action="store_true")
    ap.add_argument("--dispatch-gate", action="store_true")
    args = ap.parse_args()

    zp = Path(args.zip_path).resolve()
    pdir = Path(args.pkg_dir).resolve()
    rdir = Path(args.repo_dir).resolve()

    ok, code, detail = verify_archive(zp, pdir, args.expected_zip_sha256)
    if not ok:
        print(f"FAIL [{code}]: {detail}", file=sys.stderr)
        return 1
    print(f"OK ARCHIVE_BIND: {detail}")

    ok, code, detail = verify_repo_and_pins(rdir)
    if not ok:
        print(f"FAIL [{code}]: {detail}", file=sys.stderr)
        return 1
    print(f"OK REPO_AND_PINS: {detail}")

    if args.run_neg_tests:
        nok, ndetail = run_17_negative_tamper_tests(zp, pdir)
        if not nok:
            print(f"FAIL: {ndetail}", file=sys.stderr)
            return 1
        print(f"OK NEG_TAMPER_17: {ndetail}")

    if args.dispatch_gate:
        gate = pdir.joinpath("05_external_preflight_gate_and_synthesis", "run_w75_unified_gate.py")
        cmd = [
            sys.executable,
            "-B",
            "-O",
            str(gate),
            "--release",
            "--pkg-dir",
            str(pdir),
            "--repo-dir",
            str(rdir),
            "--zip-path",
            str(zp),
            "--expected-zip-sha256",
            args.expected_zip_sha256,
        ]
        proc = subprocess.run(cmd)
        return proc.returncode

    print("PASS: W75_EXTERNAL_PREFLIGHT_VERIFIED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
