#!/usr/bin/env python3
"""Wave 72 D1 250/250 lock & 5/5 SHA-256 pin checker. AST 0/0/0 compliant."""
import argparse
import hashlib
from pathlib import Path

BASE_REL = Path("erdos-203").joinpath("astra63-frontier", "waves48-63-audit-notes")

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


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo-dir", required=True)
    args = ap.parse_args()

    base = Path(args.repo_dir).resolve().joinpath(BASE_REL)
    for rel, expected in D1_PINS:
        fp = base.joinpath(*rel.split("/"))
        if not fp.is_file():
            raise RuntimeError(f"D1_PIN_MISSING: {rel}")
        raw = fp.read_bytes()
        if raw.count(b"\r\n") != 0:
            raise RuntimeError(f"D1_PIN_CRLF: {rel}")
        got = hashlib.sha256(raw).hexdigest()
        if got != expected:
            raise RuntimeError(f"D1_PIN_MISMATCH: {rel} got={got}")
        print(f"OK PIN {rel} sha={got[:16]}")

    tsv_fp = base.joinpath(*D1_PINS[0][0].split("/"))
    lines = tsv_fp.read_text(encoding="utf-8").splitlines()
    data_rows = lines[1:]
    if len(data_rows) != 250:
        raise RuntimeError(f"D1_ROW_COUNT_MISMATCH: {len(data_rows)}")

    # Verify P_cutoff==5000000 lock in independent_d1_full.py text
    ind_txt = base.joinpath(*D1_PINS[4][0].split("/")).read_text(encoding="utf-8")
    if ("5000000" not in ind_txt) and ("5_000_000" not in ind_txt):
        raise RuntimeError("D1_PCUTOFF_5M_LOCK_NOT_FOUND")

    print("PASS: W72_D1_5_OF_5_PINS_AND_250_ROWS_VERIFIED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
