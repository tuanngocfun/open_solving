#!/usr/bin/env python3
"""Wave 72 7/7 SHA-256 primality & geometry pin checker (before any import/exec).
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


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo-dir", required=True)
    args = ap.parse_args()

    base = Path(args.repo_dir).resolve().joinpath(BASE_REL)
    for rel, expected in PRIMALITY_PINS:
        fp = base.joinpath(*rel.split("/"))
        if not fp.is_file():
            raise RuntimeError(f"PRIMALITY_PIN_MISSING: {rel}")
        raw = fp.read_bytes()
        if raw.count(b"\r\n") != 0:
            raise RuntimeError(f"PRIMALITY_PIN_CRLF: {rel}")
        got = hashlib.sha256(raw).hexdigest()
        if got != expected:
            raise RuntimeError(f"PRIMALITY_PIN_MISMATCH: {rel} got={got}")
        print(f"OK PIN {rel} sha={got[:16]}")

    print(f"PASS: W72_PRIMALITY_7_OF_7_PINS_VERIFIED {len(PRIMALITY_PINS)}/7")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
