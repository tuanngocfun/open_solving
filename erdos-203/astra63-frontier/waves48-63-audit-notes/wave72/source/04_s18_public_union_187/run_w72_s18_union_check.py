#!/usr/bin/env python3
"""Wave 72 S18 public union 187/187 verifier (4/4 LF slices, 1,683/1,683 fields, 0 CRLF).
AST 0/0/0 compliant.
"""
import argparse
import hashlib
from pathlib import Path

BASE_REL = Path("erdos-203").joinpath("astra63-frontier", "waves48-63-audit-notes")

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


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo-dir", required=True)
    args = ap.parse_args()

    base = Path(args.repo_dir).resolve().joinpath(BASE_REL)
    ref_fp = base.joinpath(*S18_REF[0].split("/"))
    ref_raw = ref_fp.read_bytes()
    if hashlib.sha256(ref_raw).hexdigest() != S18_REF[1]:
        raise RuntimeError("S18_REF_HASH_MISMATCH")
    ref_rows = [ln.split("\t") for ln in ref_raw.decode("utf-8").splitlines()[1:]]
    if len(ref_rows) != 187:
        raise RuntimeError(f"S18_REF_COUNT_MISMATCH: {len(ref_rows)}")

    union_rows = []
    for rel, expected, exp_count in S18_SLICES:
        fp = base.joinpath(*rel.split("/"))
        raw = fp.read_bytes()
        if raw.count(b"\r\n") != 0:
            raise RuntimeError(f"S18_CRLF_FOUND: {rel}")
        got = hashlib.sha256(raw).hexdigest()
        if got != expected:
            raise RuntimeError(f"S18_SLICE_HASH_MISMATCH: {rel} got={got}")
        rows = [ln.split("\t") for ln in raw.decode("utf-8").splitlines()[1:]]
        if len(rows) != exp_count:
            raise RuntimeError(f"S18_SLICE_COUNT_MISMATCH: {rel} {len(rows)} != {exp_count}")
        union_rows.extend(rows)
        print(f"OK SLICE {rel} rows={len(rows)} crlf=0 sha={got[:16]}")

    if len(union_rows) != 187:
        raise RuntimeError(f"S18_UNION_COUNT_MISMATCH: {len(union_rows)}")

    det_cols = (0, 1, 2, 3, 4, 5, 6, 7, 9)
    fields_matched = 0
    for idx in range(187):
        if len(union_rows[idx]) != 10 or len(ref_rows[idx]) != 10:
            raise RuntimeError(f"S18_FIELD_WIDTH_MISMATCH idx={idx}")
        for col in det_cols:
            if union_rows[idx][col] != ref_rows[idx][col]:
                raise RuntimeError(f"S18_FIELD_MISMATCH idx={idx} col={col}")
            fields_matched += 1

    print(f"PASS: W72_S18_PUBLIC_UNION_187_VERIFIED rows=187/187 fields={fields_matched}/1683 crlf=0")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
