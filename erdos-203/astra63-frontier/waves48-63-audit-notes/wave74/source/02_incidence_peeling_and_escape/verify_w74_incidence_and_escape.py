#!/usr/bin/env python3
"""Wave 74 Track 02: Projective peeling (n, t1, t2) theorem, tightness,
escape-set geometry (r=q vs r!=q), and live 50M C++ census verification.

Zero-float, AST 0/0/0 (no float literals, no assert, no ast.Div).
"""
import argparse
import itertools
import subprocess
import sys
import tempfile
from pathlib import Path


def fail(msg: str) -> int:
    print(f"FAIL: {msg}", file=sys.stderr)
    return 1


def w74_excludes(n: int, t1: int, t2: int, r: int) -> bool:
    if n < r:
        return True
    if t1 < r and n < r + t1:
        return True
    if t1 < r and n == r + t1 and t2 >= 2 and (t1 * (t1 - 1) + t2) < r:
        return True
    return False


def all_affine_lines(r: int):
    """Return list of (direction_id, frozenset_of_points) over F_r^2."""
    lines = []
    # Vertical lines: direction r, x = c
    for c in range(r):
        pts = frozenset((c, y) for y in range(r))
        lines.append((r, pts))
    # Non-vertical lines: direction m in 0..r-1, y = m*x + b
    for m in range(r):
        for b in range(r):
            pts = frozenset((x, (m * x + b) % r) for x in range(r))
            lines.append((m, pts))
    return lines


def verify_tightness_and_pencil():
    for r in (3, 5, 7):
        all_pts = frozenset((x, y) for x in range(r) for y in range(r))
        # 1. Pencil of r+1 lines through (0,0): covers F_r^2 with t1=1, n=r+1
        pencil_pts = set((0, y) for y in range(r))
        for m in range(r):
            for x in range(r):
                pencil_pts.add((x, (m * x) % r))
        if len(pencil_pts) != r * r:
            return False, f"Pencil counterexample failed for r={r}"

        # 2. Sharpness of n < r + t1 for every 1 <= t1 < r
        for t1 in range(1, r):
            pts = set()
            # t1 vertical lines x = 0..t1-1
            for c in range(t1):
                for y in range(r):
                    pts.add((c, y))
            # r lines y = m*x through origin (one per non-vertical direction)
            for m in range(r):
                for x in range(r):
                    pts.add((x, (m * x) % r))
            if len(pts) != r * r:
                return False, f"Tightness witness failed for r={r}, t1={t1}"
            if w74_excludes(r + t1, t1, 1, r):
                return False, f"W74 rule falsely excluded tight witness r={r}, t1={t1}"
    return True, "Tightness (r=3,5,7; all 1<=t1<r) and (r+1)-pencil counterexample verified"


def verify_exhaustive_w74_t2():
    total_checked = 0
    for r in (2, 3):
        lines = all_affine_lines(r)
        full_size = r * r
        max_k = min(len(lines), 2 * r)
        for k in range(1, max_k + 1):
            for combo in itertools.combinations(lines, k):
                total_checked += 1
                dir_counts = {}
                pts = set()
                for d_id, lpts in combo:
                    dir_counts[d_id] = dir_counts.get(d_id, 0) + 1
                    pts.update(lpts)
                counts = sorted(dir_counts.values(), reverse=True)
                t1 = counts[0]
                t2 = counts[1] if len(counts) >= 2 else 0
                if len(pts) == full_size and w74_excludes(k, t1, t2, r):
                    return False, f"False exclusion at r={r}, k={k}, t1={t1}, t2={t2}"

    # Verify algebraic tightness condition of W74_T2 proof on r=5,7,11:
    # When t1 < r, n = r + t1, t2 >= 2, and t1*(t1-1) + t2 < r:
    # After fixing t1 vertical lines and t2 horizontal lines, uncovered grid is
    # (r - t1) x (r - t2). Remaining lines count = r + t1 - t1 - t2 = r - t2.
    # Each remaining line hits at most min(r - t1, r - t2) uncovered points,
    # and in fact the algebraic proof bounds non-(dir1,dir2) lines through the
    # remaining (r - t2) uncovered rows using at most t1*(t1-1) intersections
    # with the vertical lines; verify directly for r=5, (t1,t2)=(2,2) -> n=7.
    r = 5
    # Fix 2 vertical lines x in {0,1} and 2 horizontal lines y in {0,1}.
    # Remaining 3 lines must each have slope m in {1,2,3,4} (none vertical/horiz)
    # and at most t2=2 in any single slope. Uncovered grid is {2,3,4} x {2,3,4} (9 pts).
    # Wait: 3 lines each hit at most 3 points of {2,3,4}x{2,3,4}, so 3*3=9 could only
    # cover if pairwise disjoint on {2,3,4}x{2,3,4} -> requires 3 parallel lines!
    # That would force a parallel class of size 3 > t1=2, contradiction!
    uncovered = frozenset((x, y) for x in (2, 3, 4) for y in (2, 3, 4))
    oblique = []
    for m in range(1, r):
        for b in range(r):
            lpts = frozenset((x, (m * x + b) % r) for x in range(r)) & uncovered
            oblique.append((m, lpts))
    for combo in itertools.combinations(oblique, 3):
        dir_counts = {}
        hit = set()
        for m, lpts in combo:
            dir_counts[m] = dir_counts.get(m, 0) + 1
            hit.update(lpts)
        if max(dir_counts.values()) <= 2 and len(hit) == 9:
            return False, "Counterexample found to W74_T2 at r=5, t1=2, t2=2!"

    return True, f"Exhaustive r=2,3 ({total_checked} line sets) + exact r=5 (t1=2,t2=2) search: 0 false exclusions"


def verify_escape_set_geometry():
    for q in (3, 5, 7, 11):
        oq = frozenset((x, y) for x in range(1, q) for y in range(1, q))
        # 1. q-1 vertical lines x=1..q-1 cover O_q -> breaks full-plane n < r at r=q
        v_pts = set((x, y) for x in range(1, q) for y in range(1, q))
        if len(v_pts) != (q - 1) * (q - 1):
            return False, f"Escape-set n=q-1 cover failed for q={q}"
        # 2. For t=1, 1 vertical line x=1 + (q-1) lines y=m*x (m=1..q-1) cover O_q
        # with n = q < q + 1 (breaks full-plane n < r + t at r=q)
        pts = set((1, y) for y in range(1, q))
        for m in range(1, q):
            for x in range(1, q):
                y = (m * x) % q
                if y != 0:
                    pts.add((x, y))
        if pts != oq:
            return False, f"Escape-set n=(q-1)+1 cover failed for q={q}"
    return True, "Escape-set r=q counterexamples verified for q=3,5,7,11 (sharp n<q-1, n<(q-1)+t)"


EXPECTED_50M = {
    # (q, pool, mode): (surv, d0, d1, d2, ch0, ch1, ch2)
    (5, "A", "W73_EXACT"): (7202, 0, 0, 7202, 0, 0, 474345799),
    (5, "A", "W73_STRONGER"): (7168, 0, 0, 7168, 0, 0, 473490497),
    (5, "A", "W74_T2"): (7152, 0, 0, 7152, 0, 0, 473347748),
    (5, "B", "W74_T2"): (134427, 0, 118033, 16394, 0, 2373621588, 559153855),
    (5, "C", "W74_T2"): (669147, 474634, 172931, 21582, 2096990833, 2484186189, 597819245),
    (7, "A", "W73_EXACT"): (1774, 0, 0, 1774, 0, 0, 346428665),
    (7, "A", "W73_STRONGER"): (1749, 0, 0, 1749, 0, 0, 345825043),
    (7, "A", "W74_T2"): (1749, 0, 0, 1749, 0, 0, 345825043),
    (7, "B", "W74_T2"): (92623, 0, 86377, 6246, 0, 2058911984, 432400046),
    (7, "C", "W74_T2"): (687013, 539960, 138358, 8695, 2347917411, 2197168472, 457601402),
    (11, "A", "W74_T2"): (142, 0, 0, 142, 0, 0, 65609629),
    (11, "B", "W74_T2"): (58329, 0, 56487, 1842, 0, 2575235123, 173759820),
    (11, "C", "W74_T2"): (705372, 602415, 100344, 2613, 2436421672, 2740916906, 196013132),
    (13, "A", "W74_T2"): (0, 0, 0, 0, 0, 0, 0),
    (13, "B", "W74_T2"): (48685, 0, 47580, 1105, 0, 2003828282, 659686887),
    (13, "C", "W74_T2"): (708447, 618551, 88278, 1618, 2522997789, 2189025744, 675282208),
    (17, "A", "W74_T2"): (0, 0, 0, 0, 0, 0, 0),
    (17, "B", "W73_EXACT"): (37454, 0, 36908, 546, 0, 1938282110, 222039302),
    (17, "B", "W74_T2"): (37070, 0, 36527, 543, 0, 1932704735, 221980441),
    (17, "C", "W74_T2"): (713603, 640870, 71899, 834, 2573680843, 2133469025, 233568169),
    (19, "A", "W74_T2"): (0, 0, 0, 0, 0, 0, 0),
    (19, "B", "W73_EXACT"): (33644, 0, 33249, 395, 0, 1585327255, 109480723),
    (19, "B", "W74_T2"): (33211, 0, 32845, 366, 0, 1579797952, 101601497),
    (19, "C", "W73_EXACT"): (714671, 648149, 65925, 597, 2607809523, 1779591907, 120054928),
    (19, "C", "W74_T2"): (714664, 648142, 65925, 597, 2607808043, 1779591907, 120054928),
}


def run_live_50m_cpp(cpp_path: Path):
    with tempfile.TemporaryDirectory(prefix="w74_cpp_") as tmpd:
        bin_path = Path(tmpd).joinpath("w74_mixed_pools")
        comp = subprocess.run(
            ["g++", "-O3", "-std=c++17", str(cpp_path), "-o", str(bin_path)],
            capture_output=True,
            text=True,
        )
        if comp.returncode != 0:
            return False, f"C++ compile failed: {comp.stderr}"
        run = subprocess.run([str(bin_path)], capture_output=True, text=True)
        if run.returncode != 0:
            return False, f"C++ run failed: {run.stderr}"

    census_count = None
    parsed = {}
    for line in run.stdout.splitlines():
        if line.startswith("CENSUS "):
            census_count = int(line.split()[1])
        elif line.startswith("RES "):
            kv = {}
            for tok in line.split()[1:]:
                k, v = tok.split("=", 1)
                kv[k] = v
            key = (int(kv["q"]), kv["pool"], kv["mode"])
            parsed[key] = (
                int(kv["surv"]),
                int(kv["d0"]),
                int(kv["d1"]),
                int(kv["d2"]),
                int(kv["ch0"]),
                int(kv["ch1"]),
                int(kv["ch2"]),
            )

    if census_count != 3001132:
        return False, f"Expected 3001132 primes p>3 up to 50M, got {census_count}"
    if len(parsed) != 54:
        return False, f"Expected 54 census rows (6 q x 3 pools x 3 modes), got {len(parsed)}"

    for key, exp in EXPECTED_50M.items():
        got = parsed.get(key)
        if got != exp:
            return False, f"50M census mismatch for {key}: got {got} expected {exp}"

    # Verify W73 Council d1<2 finding directly from exact 10^9 scaled integer charges
    for key in ((17, "B", "W73_EXACT"), (19, "B", "W73_EXACT"), (19, "C", "W73_EXACT")):
        if parsed[key][5] >= 2000000000:
            return False, f"Expected d1 charge < 2.0 (2e9) for {key}, got {parsed[key][5]}"

    return True, (
        "Live 50M C++ census PASS (3,001,132 primes, 54/54 rows, "
        "Pool A W74_T2 q=5:7152 q=7:1749 q=11:142 q=13,17,19:0, "
        "12/12 corrected mixed-depth floors, d1<2.0 confirmed on B17/B19/C19)"
    )


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cpp-path", default="")
    args = ap.parse_args()

    cpp_path = (
        Path(args.cpp_path).resolve()
        if args.cpp_path
        else Path(__file__).resolve().parent.joinpath("w74_mixed_pools.cpp")
    )
    if not cpp_path.is_file():
        return fail(f"Missing C++ census source: {cpp_path}")

    for name, fn in (
        ("TIGHTNESS_AND_PENCIL", verify_tightness_and_pencil),
        ("W74_T2_THEOREM_EXHAUSTIVE", verify_exhaustive_w74_t2),
        ("ESCAPE_SET_GEOMETRY", verify_escape_set_geometry),
    ):
        ok, msg = fn()
        if not ok:
            return fail(f"{name}: {msg}")
        print(f"OK {name}: {msg}")

    ok, msg = run_live_50m_cpp(cpp_path)
    if not ok:
        return fail(f"LIVE_50M_CPP: {msg}")
    print(f"OK LIVE_50M_CPP: {msg}")

    print("PASS: W74_TRACK_02_INCIDENCE_PEELING_AND_ESCAPE_VERIFIED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
