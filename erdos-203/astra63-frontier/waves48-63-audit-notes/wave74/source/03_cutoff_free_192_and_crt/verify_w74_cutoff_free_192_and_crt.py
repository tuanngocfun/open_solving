#!/usr/bin/env python3
"""Wave 74 Track 03: Live 192-Order Exact GCD Replay, q=17 (670) Multi-Prime Split & 5 CRT Gains.

AST 0/0/0 compliant: zero float literals, zero assert, zero ast.Div.
"""

import argparse
import hashlib
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

VERIFY_192_REL = (
    "erdos-203", "astra63-frontier", "waves48-63-audit-notes",
    "wave72", "review", "tail", "verify_low_order.py",
)
CERT_192_REL = (
    "erdos-203", "astra63-frontier", "waves48-63-audit-notes",
    "wave72", "review", "tail", "low_order_certificate.json",
)
VERIFY_192_SHA = "60f05e7bdf9d3ed19b7870453bb8180c228456557b3f2eff2d3baeea1f26884e"
CERT_192_SHA = "175f0087d175b63138d2f715924dc36c6583a7f51f0a91804493e09bcd7106eb"


def fail(msg: str) -> int:
    print(f"FAIL: {msg}")
    return 1


def verify_q13_680() -> bool:
    """Exact Fraction proof of q=13 cutoff-free K_min_dual >= 680 (pure depth>=2 G1+G2)."""
    target = Fraction(12, 1)
    # K = 679:
    # Absent p=15887 (k=47): 1/2 + 1/42 + 677/59
    absent = Fraction(1, 2) + Fraction(1, 42) + Fraction(677, 59)
    # Present p=15887 (k=47): r=47 forces >=46 other primes with 47|k -> k>=94
    present = Fraction(1, 2) + Fraction(1, 42) + Fraction(1, 47) + Fraction(46, 94) + Fraction(630, 59)
    # Obstruction at K=680 (A={4057}, r=2 -> k>=60):
    obs_680 = Fraction(1, 2) + Fraction(1, 60) + Fraction(678, 59)
    return (
        absent == Fraction(14866, 1239)
        and absent < target
        and present == Fraction(682049, 58233)
        and present < target
        and obs_680 == Fraction(42509, 3540)
        and obs_680 > target
    )


def verify_q17_670() -> bool:
    """NEW Wave 74 exact Fraction proof of q=17 cutoff-free K_min_dual >= 670 (multi-prime split)."""
    target = Fraction(16, 1)
    # q=17, Q=289, t=42, known low G1+G2 orders k < 42: p=6359 (k=11), p=13873 (k=24=2^3*3)
    # K = 669:
    c_empty = Fraction(669, 42)
    c_6359 = Fraction(1, 11) + Fraction(10, 44) + Fraction(658, 42)
    c_13873 = Fraction(1, 24) + Fraction(1, 48) + Fraction(667, 42)
    # Case {6359, 13873}:
    # Subcase 4a (disjoint): r=11 (>=10 new, k>=44) & r=2 (>=1 distinct new, 8|k -> k>=48)
    c_both_disjoint = Fraction(1, 11) + Fraction(1, 24) + Fraction(10, 44) + Fraction(1, 48) + Fraction(656, 42)
    # Subcase 4b (shared): >=1 new with 88|k -> k>=88 & >=9 new with 11|k -> k>=44
    c_both_shared = Fraction(1, 11) + Fraction(1, 24) + Fraction(1, 88) + Fraction(9, 44) + Fraction(657, 42)
    # Obstructions at K = 670:
    obs_disjoint = Fraction(1, 11) + Fraction(1, 24) + Fraction(10, 44) + Fraction(1, 48) + Fraction(657, 42)
    obs_shared = Fraction(1, 11) + Fraction(1, 24) + Fraction(1, 88) + Fraction(9, 44) + Fraction(658, 42)

    return (
        c_empty == Fraction(223, 14) and c_empty < target
        and c_6359 == Fraction(1055, 66) and c_6359 < target
        and c_13873 == Fraction(5357, 336) and c_13873 < target
        and c_both_disjoint == Fraction(59135, 3696) and c_both_disjoint < target
        and c_both_shared == Fraction(3694, 231) and c_both_shared < target
        and obs_disjoint == Fraction(19741, 1232) and obs_disjoint > target
        and obs_shared == Fraction(1057, 66) and obs_shared > target
    )


def verify_crt_component_gains() -> bool:
    """Verify all 5 strict CRT component uncovered-fraction gains in exact Fraction arithmetic."""
    cases = [
        ("q11_ANY_D2", [[2, 6, 10, 12, 12], [11]], Fraction(169, 165), Fraction(2, 33)),
        ("q13_G1G2", [[2, 42], [47]], Fraction(538, 987), Fraction(460, 987)),
        ("q17_ANY_D2", [[7, 9, 10, 12, 24, 24, 28], [11]], Fraction(8971, 13860), Fraction(559, 1386)),
        ("q17_G1G2", [[11], [24]], Fraction(35, 264), Fraction(115, 132)),
        ("q19_ANY_D2", [[27, 30, 36, 38], [23]], Fraction(39631, 235980), Fraction(98813, 117990)),
    ]
    for name, comps, exp_union, exp_crt in cases:
        union_charge = Fraction(0, 1)
        crt_uncov = Fraction(1, 1)
        for comp in comps:
            c_sum = Fraction(0, 1)
            for k in comp:
                c_sum += Fraction(1, k)
            union_charge += c_sum
            crt_uncov *= (Fraction(1, 1) - c_sum)
        union_lb = max(Fraction(0, 1), Fraction(1, 1) - union_charge)
        if union_charge != exp_union or crt_uncov != exp_crt or crt_uncov <= union_lb:
            print(f"FAIL CRT {name}: union={union_charge} crt={crt_uncov}")
            return False
    return True


def main() -> int:
    parser = argparse.ArgumentParser(description="Wave 74 Track 03 Live 192-Order & Cutoff-Free Proof Verifier")
    parser.add_argument("--repo-dir", required=True, help="Pinned PR #2 repo root")
    args = parser.parse_args()

    repo = Path(args.repo_dir)
    v192 = repo.joinpath(*VERIFY_192_REL)
    c192 = repo.joinpath(*CERT_192_REL)
    if hashlib.sha256(v192.read_bytes()).hexdigest() != VERIFY_192_SHA:
        return fail("verify_low_order.py SHA-256 mismatch")
    if hashlib.sha256(c192.read_bytes()).hexdigest() != CERT_192_SHA:
        return fail("low_order_certificate.json SHA-256 mismatch")

    proc = subprocess.run(
        [sys.executable, "-B", "-O", str(v192), str(c192)],
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
    )
    if proc.returncode != 0:
        return fail(f"verify_low_order.py failed: {proc.stdout}")
    print(f"OK LIVE_192_GCD_CERT: {proc.stdout.strip().splitlines()[-1]}")

    if not verify_q13_680():
        return fail("q=13 cutoff-free 680 proof check failed")
    print("OK Q13_CUTOFF_FREE_680: absent=14866/1239<12 present=682049/58233<12 obs680=42509/3540>12")

    if not verify_q17_670():
        return fail("q=17 cutoff-free 670 multi-prime proof check failed")
    print("OK Q17_CUTOFF_FREE_670_NEW: disjoint=59135/3696<16 shared=3694/231<16 obs670=19741/1232,1057/66>16")

    if not verify_crt_component_gains():
        return fail("CRT component uncovered-fraction gains check failed")
    print("OK CRT_COMPONENT_GAINS_5_OF_5: q11=2/33 q13_G12=460/987 q17_ANY=559/1386 q17_G12=115/132 q19_ANY=98813/117990")

    print("PASS: W74_TRACK_03_CUTOFF_FREE_192_AND_CRT_VERIFIED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
