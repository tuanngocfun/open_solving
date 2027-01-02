#!/usr/bin/env python3
"""Wave 73 upstream scoped pin & certificate checks (Primality 7/7, D1 5/5 + 250 rows, S18 187/187).
Explicitly labeled as pinned/supplied-certificate checks (not fresh GMP/producer reruns).
AST 0/0/0 compliant.
"""
import argparse
import hashlib
from pathlib import Path

BASE_REL = Path("erdos-203").joinpath("astra63-frontier", "waves48-63-audit-notes")

PRIMALITY_PINS = [
    ("wave67/source/02_ecpp_strict_and_cache/verify_ecpp_strict_w67.py",
     "b891a90ca71aff3119f829b7862d40b41b2f82cd743f5bb1b9e214e1d7a40318"),
    ("wave65/review/derived-primality/verify_max_primes.py",
     "4ffe600fc7151e1caad409a936777bdf4d98cbe41443ef92f57f56c9cab1f49d"),
    ("wave67/review/derived-ecpp/historical_cache_w66.json",
     "b336a3e54c91337dcce98030817fc76f7dd3decb2ac91f72fae2bf1c98d938bd"),
    ("wave65/review/derived-h3/h3_full_pinned.tsv",
     "62cac62ccee61cf23342d1f0a6ad64cf7ffa816eddcb8f292d2dee8e19285b50"),
    ("wave65/review/derived-primality/max_primes.json",
     "28d5a54e1b21d05242cdca5a40e5ff754d52c7ca8ff15447ea90caec591ac0fd"),
    ("wave66/source/01_issue4_live_and_primality/p173_ecpp_cert.json",
     "d91701512bcea764d73354a96bf83516817b93f6be6a50cfa0650c1736b7b65e"),
    ("wave70/source/02_track_a_consolidated_strict_primality_and_geometry/run_w70_strict_primality_and_geometry.py",
     "ad399279a1ee7d72680b5d450d8629bb1142c97d6cfb026bdd28002c615a26ac"),
]

D1_PINS = [
    ("wave67/review/derived-finite/d1_strict_corrected_w66_250.tsv",
     "af115f8341cbb0c9097883f286fecd8fe0db6913ade2c67e1659186a2f96f22e"),
    ("wave66/source/03_dir1_2m_2p5m_14col/gl_2M_2p5M_w66_250_14col.tsv",
     "bea5052c7f2ec7c2b96bf7059c4958fb5225e9dce37576387fc7c46e0fb057d5"),
    ("wave66/source/03_dir1_2m_2p5m_14col/gl_2M_2p5M_w66_250_raw.tsv",
     "2bf30c797151dde559f3b5e443c15c01ed1d5fe3e249b9f18ed0ba33b9830111"),
    ("wave66/source/03_dir1_2m_2p5m_14col/chunk_2m_w66_250_in.tsv",
     "52d6329063129985f45be42b182a0f49281ec727be385189f0fda51e5aac0e2c"),
    ("wave70/review/d1/independent_d1_full.py",
     "9860ea7ba32faa58efcac37cf2fbbb62f6e811f4a15688f30553284fbc5ec6a0"),
]

S18_SLICES = [
    ("wave66/source/02_issue3_replay_and_s18/s18_regen_in95_10.tsv",
     "55934b36fd007fb7e6e756fd7b4af648f0129e5d1e443a053db36f0535bd1ad0", 10),
    ("wave68/source/05_track_b_w64_provenance_and_s18_regen/s18_regen_in95_10_20_w68.tsv",
     "363af894ef14fdd795e4ccddd9fdf53d3ce8323a905a78b8089945f8e7d66b2c", 10),
    ("wave69/source/04_track_b_s17_191_audit_and_s18_batch40/s18_regen_in95_20_60_w69.tsv",
     "424cacf5f03f196bf58ff13768c3461eb2d0c4eeb003f8e963c6e479aeb279e5", 40),
    ("wave71/source/04_s18_fresh_replay_and_union/s18_fresh_in95_60_187_w71.tsv",
     "6a45fab3614fda22a42d476ceaddf047c9cd46ce638f4b709b8cbaf9833c0b62", 127),
]
S18_REF = (
    "wave67/provenance-w64/selected/wave_63/w63_s5_S18/s18_in95_100_sb_w63.tsv",
    "3413714d49bfa8d55967c305f835a6d6f9437b00c7b9c796b1f06acf2b1da610",
)


def verify_pin(base: Path, rel: str, expected: str) -> bytes:
    fp = base.joinpath(*rel.split("/"))
    raw = fp.read_bytes()
    if raw.count(b"\r\n") != 0:
        raise RuntimeError(f"CRLF_FOUND: {rel}")
    if hashlib.sha256(raw).hexdigest() != expected:
        raise RuntimeError(f"PIN_MISMATCH: {rel}")
    return raw


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo-dir", required=True)
    args = ap.parse_args()
    base = Path(args.repo_dir).resolve().joinpath(BASE_REL)

    for rel, exp in PRIMALITY_PINS:
        verify_pin(base, rel, exp)
    print("OK SCOPED_PRIMALITY_PINS: 7/7 SHA-256 & CRLF=0 PASS (pin check)")

    d1_raw = verify_pin(base, *D1_PINS[0])
    for rel, exp in D1_PINS[1:]:
        verify_pin(base, rel, exp)
    if len(d1_raw.decode("utf-8").splitlines()[1:]) != 250:
        raise RuntimeError("D1_ROW_COUNT_FAIL")
    print("OK SCOPED_D1_PINS: 5/5 SHA-256 & 250/250 rows PASS (pin check)")

    ref_raw = verify_pin(base, *S18_REF)
    ref_rows = [ln.split("\t") for ln in ref_raw.decode("utf-8").splitlines()[1:]]
    union_rows = []
    for rel, exp, n_exp in S18_SLICES:
        raw = verify_pin(base, rel, exp)
        rows = [ln.split("\t") for ln in raw.decode("utf-8").splitlines()[1:]]
        if len(rows) != n_exp:
            raise RuntimeError(f"S18_SLICE_LEN_FAIL: {rel}")
        union_rows.extend(rows)
    det_cols = (0, 1, 2, 3, 4, 5, 6, 7, 9)
    matched = 0
    for i in range(187):
        for c in det_cols:
            if union_rows[i][c] != ref_rows[i][c]:
                raise RuntimeError(f"S18_FIELD_FAIL row={i} col={c}")
            matched += 1
    print(f"OK SCOPED_S18_UNION: 187/187 rows, {matched}/1683 det fields, 0 CRLF PASS (supplied-certificate check)")
    print("PASS: W73_UPSTREAM_SCOPED_CHECKS_VERIFIED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
