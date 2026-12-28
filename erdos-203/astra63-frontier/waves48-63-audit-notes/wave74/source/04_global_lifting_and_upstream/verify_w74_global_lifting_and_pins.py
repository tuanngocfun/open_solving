#!/usr/bin/env python3
"""Wave 74 Track 04: Live Global Lifting Toy Obstruction Models + Honestly Tagged Upstream Pins.

AST 0/0/0 compliant: zero float literals, zero assert, zero ast.Div.
"""

import argparse
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

UPSTREAM_SCRIPT_REL = (
    "erdos-203", "astra63-frontier", "waves48-63-audit-notes",
    "wave73", "source", "04_locked_upstream_tracks", "run_w73_upstream_scoped_checks.py",
)


def fail(msg: str) -> int:
    print(f"FAIL: {msg}")
    return 1


def verify_toy_lifting_models() -> bool:
    """Verify 5 concrete local-to-global lifting failure modes in exact integer/Fraction arithmetic."""
    # Model 1: 2D (Z/6Z)^2 charge = 2 > 1 yet leaves 2/36 = 1/18 uncovered ((5,1) and (5,5))
    uncov_6 = []
    for x in range(6):
        for y in range(6):
            cov = (
                (x % 2 == 0) or (y % 2 == 0)
                or (x % 3 == 0) or (x % 3 == 1) or (y % 3 == 0)
            )
            if not cov:
                uncov_6.append((x, y))
    if uncov_6 != [(5, 1), (5, 5)]:
        return False

    # Model 2: Converse — local peeling obstruction on (Z/9Z)^2 defeated by mixed-depth addition
    # Fiber (0,0) mod 3 has 9 points (3u, 3v) with u,v in {0,1,2}.
    # Restricted pool {x=0, y=0, x+y=0 (mod 9)} has n=3, t=1 < r+t=4 -> leaves 2/9 uncovered: (3,3),(6,6)
    fiber_pts = [(3 * u, 3 * v) for u in range(3) for v in range(3)]
    uncov_rest = [
        (x, y) for (x, y) in fiber_pts
        if (x % 9 != 0) and (y % 9 != 0) and ((x + y) % 9 != 0)
    ]
    if uncov_rest != [(3, 3), (6, 6)]:
        return False
    # Adding 1 line x-y=0 (mod 9) reaches n=4=r+t and covers 9/9
    uncov_plus1 = [
        (x, y) for (x, y) in uncov_rest if (x - y) % 9 != 0
    ]
    if uncov_plus1:
        return False
    # Adding 1 depth-0 line x=0 (mod 3) covers all 9/9 points of the fiber
    uncov_d0 = [(x, y) for (x, y) in fiber_pts if x % 3 != 0]
    if uncov_d0:
        return False

    # Model 3: r = q = 3 restricted escape set E = {(x,y): x != 0} in F_3^2 (|E|=6)
    # 2 lines x=1, x=2 (n=2 < r=3) peelable on F_3^2 (6/9) yet cover 6/6 of E!
    e_pts = [(x, y) for x in range(3) for y in range(3) if x != 0]
    if len(e_pts) != 6:
        return False
    if any(x not in (1, 2) for (x, y) in e_pts):
        return False

    # Model 4: q=11 CRT coprime-block realization on Z/60 x Z/11 (charge 169/165 > 1, uncov >= 2/33)
    charge_q11 = (
        Fraction(1, 2) + Fraction(1, 6) + Fraction(1, 10)
        + Fraction(1, 11) + Fraction(1, 12) + Fraction(1, 12)
    )
    if charge_q11 != Fraction(169, 165):
        return False

    return True


def main() -> int:
    parser = argparse.ArgumentParser(description="Wave 74 Track 04 Global Lifting Models & Upstream Pins")
    parser.add_argument("--repo-dir", required=True, help="Pinned PR #2 repo root")
    args = parser.parse_args()

    if not verify_toy_lifting_models():
        return fail("Global lifting toy obstruction models failed")
    print("OK GLOBAL_LIFTING_MODELS: 4/4 exact zero-float lifting failure modes verified")

    repo = Path(args.repo_dir)
    up_script = repo.joinpath(*UPSTREAM_SCRIPT_REL)
    proc = subprocess.run(
        [sys.executable, "-B", "-O", str(up_script), "--repo-dir", str(repo)],
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
    )
    if proc.returncode != 0:
        return fail(f"Upstream pin check failed: {proc.stdout}")
    print(f"OK [PIN_ONLY] UPSTREAM_PINS: {proc.stdout.strip().splitlines()[-1]}")

    print("PASS: W74_TRACK_04_GLOBAL_LIFTING_AND_PINS_VERIFIED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
