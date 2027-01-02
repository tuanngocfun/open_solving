#!/usr/bin/env python3
"""Wave 71 locked D1 250/250 exact GMP wrapper.

Minimal reproducibility patch over Wave 70:
- Hard-locks P_cutoff == 5_000_000 (rejects any override).
- Requires and SHA-256-pins ALL 4 D1 upstream inputs before running.
- Eliminates zero-GMP-sample loophole: invokes independent_d1_full.py across
  ALL 250/250 rows under full-power GMP.
"""
import argparse
import hashlib
import subprocess
import sys
from pathlib import Path

LOCKED_P_CUTOFF = 5_000_000

D1_PINS = {
    "corrected": "af115f8341cbb0c9097883f286fecd8fe0db6913ade2c67e1659186a2f96f22e",
    "old": "bea5052c7f2ec7c2b96bf7059c4958fb5225e9dce37576387fc7c46e0fb057d5",
    "raw": "2bf30c797151dde559f3b5e443c15c01ed1d5fe3e249b9f18ed0ba33b9830111",
    "known": "52d6329063129985f45be42b182a0f49281ec727be385189f0fda51e5aac0e2c",
    "independent_d1_full": "9860ea7ba32faa58efcac37cf2fbbb62f6e811f4a15688f30553284fbc5ec6a0",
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
    ap.add_argument("--checker", required=True)
    ap.add_argument("--corrected", required=True)
    ap.add_argument("--old", required=True)
    ap.add_argument("--raw", required=True)
    ap.add_argument("--known", required=True)
    ap.add_argument("--p-cutoff", type=int, default=LOCKED_P_CUTOFF)
    ap.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()

    if args.p_cutoff != LOCKED_P_CUTOFF:
        raise RuntimeError(f"LOCKED_CUTOFF_VIOLATION: expected {LOCKED_P_CUTOFF}, got {args.p_cutoff}")

    verify_pin(Path(args.checker), D1_PINS["independent_d1_full"], "independent_d1_full.py")
    verify_pin(Path(args.corrected), D1_PINS["corrected"], "d1_strict_corrected_w66_250.tsv")
    verify_pin(Path(args.old), D1_PINS["old"], "gl_2M_2p5M_w66_250_14col.tsv")
    verify_pin(Path(args.raw), D1_PINS["raw"], "gl_2M_2p5M_w66_250_raw.tsv")
    verify_pin(Path(args.known), D1_PINS["known"], "chunk_2m_w66_250_in.tsv")
    print("[1] D1_PINS: 5/5 VERIFIED (4 data inputs + independent_d1_full.py); P_cutoff locked at 5000000")

    cmd = [
        sys.executable, "-B", "-O", args.checker,
        "--corrected", args.corrected,
        "--old", args.old,
        "--raw", args.raw,
        "--known", args.known,
        "--workers", str(args.workers),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    sys.stdout.write(res.stdout)
    sys.stderr.write(res.stderr)
    if res.returncode != 0:
        raise RuntimeError(f"D1 full 250/250 GMP checker failed rc={res.returncode}")
    if "complete 186 64" not in res.stdout:
        raise RuntimeError("Missing expected 186 FREE_EQ_1 + 64 FREE_GT_1 completion line")
    print("PASS: W71_D1_LOCKED_250_OF_250_FULL_GMP_VERIFIED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
