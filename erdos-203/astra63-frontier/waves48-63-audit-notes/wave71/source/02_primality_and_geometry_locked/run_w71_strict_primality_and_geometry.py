#!/usr/bin/env python3
"""Wave 71 locked primality & geometry wrapper.

Minimal reproducibility patch over Wave 70: pins exact SHA-256 of BOTH imported
strict checker modules (verify_ecpp_strict_w67.py and verify_max_primes.py)
BEFORE dynamic import, in addition to all 4 upstream data files (6/6 pins).
Zero mathematical rewrites to proven strict verifiers.
"""
import argparse
import hashlib
import subprocess
import sys
from pathlib import Path

CHECKER_PINS = {
    "strict_ecpp": "b891a90ca71aff3119f829b7862d40b41b2f82cd743f5bb1b9e214e1d7a40318",
    "strict_pock": "4ffe600fc7151e1caad409a936777bdf4d98cbe41443ef92f57f56c9cab1f49d",
}

DATA_PINS = {
    "cache": "b336a3e54c91337dcce98030817fc76f7dd3decb2ac91f72fae2bf1c98d938bd",
    "h3_summary": "62cac62ccee61cf23342d1f0a6ad64cf7ffa816eddcb8f292d2dee8e19285b50",
    "pock_json": "28d5a54e1b21d05242cdca5a40e5ff754d52c7ca8ff15447ea90caec591ac0fd",
    "ecpp_json": "d91701512bcea764d73354a96bf83516817b93f6be6a50cfa0650c1736b7b65e",
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_pin(path: Path, expected: str, label: str) -> None:
    if not path.is_file():
        raise RuntimeError(f"MISSING_PINNED_FILE: {label}")
    got = sha256_file(path)
    if got != expected:
        raise RuntimeError(f"PIN_MISMATCH for {label}: got={got} expected={expected}")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--w70-runner", required=True)
    ap.add_argument("--strict-ecpp", required=True)
    ap.add_argument("--strict-pock", required=True)
    ap.add_argument("--cache", required=True)
    ap.add_argument("--h3-summary", required=True)
    ap.add_argument("--pock-json", required=True)
    ap.add_argument("--ecpp-json", required=True)
    args = ap.parse_args()

    # Enforce 6/6 SHA-256 pins BEFORE importing/invoking any strict checker.
    verify_pin(Path(args.strict_ecpp), CHECKER_PINS["strict_ecpp"], "verify_ecpp_strict_w67.py")
    verify_pin(Path(args.strict_pock), CHECKER_PINS["strict_pock"], "verify_max_primes.py")
    verify_pin(Path(args.cache), DATA_PINS["cache"], "historical_cache_w66.json")
    verify_pin(Path(args.h3_summary), DATA_PINS["h3_summary"], "h3_full_pinned.tsv")
    verify_pin(Path(args.pock_json), DATA_PINS["pock_json"], "max_primes.json")
    verify_pin(Path(args.ecpp_json), DATA_PINS["ecpp_json"], "p173_ecpp_cert.json")
    print("[1] PINS: 6/6 VERIFIED (4 data + 2 strict checker sources pinned before import)")

    cmd = [
        sys.executable, "-B", "-O", args.w70_runner,
        "--strict-ecpp", args.strict_ecpp,
        "--strict-pock", args.strict_pock,
        "--cache", args.cache,
        "--h3-summary", args.h3_summary,
        "--pock-json", args.pock_json,
        "--ecpp-json", args.ecpp_json,
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    sys.stdout.write(res.stdout)
    sys.stderr.write(res.stderr)
    if res.returncode != 0:
        raise RuntimeError(f"W70 strict primality runner failed rc={res.returncode}")
    print("PASS: W71_PRIMALITY_GEOMETRY_LOCKED_6_OF_6_PINS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
