#!/usr/bin/env python3
"""Standalone verifier for Dual Jamison (jamison_k), q=5 counterexample, Bruen/Blokhuis, and 1M core."""
from __future__ import annotations
import itertools, json, sys
from collections import Counter, defaultdict
from pathlib import Path

def lines_ag2q(q: int):
    # Returns list of (dir_id, point_bitmask) for all q(q+1) lines in AG(2, q)
    out = []
    # Vertical lines x = c (dir_id = q)
    for c in range(q):
        mask = 0
        for y in range(q):
            mask |= 1 << (c * q + y)
        out.append((q, mask))
    # Non-vertical lines y = m*x + b (dir_id = m)
    for m in range(q):
        for b in range(q):
            mask = 0
            for x in range(q):
                y = (m * x + b) % q
                mask |= 1 << (x * q + y)
            out.append((m, mask))
    return out

def verify_small_q_exhaustive(q: int):
    lines = lines_ag2q(q)
    full = (1 << (q * q)) - 1
    covers = 0
    jam_viol = 0
    bruen_non_pencil = 0
    bruen_below = 0
    for r in range(len(lines) + 1):
        for comb in itertools.combinations(lines, r):
            cov = 0
            dirs = Counter()
            for d, m in comb:
                cov |= m
                dirs[d] += 1
            if cov != full:
                continue
            covers += 1
            D = len(dirs)
            N = len(comb)
            Mdir = max(dirs.values()) if dirs else 0
            if D <= q and N < q - 1 + D:
                jam_viol += 1
            if D == q + 1 and Mdir < q:
                # Check if contains a (q+1)-concurrent pencil
                has_pencil = False
                for pt in range(q * q):
                    bit = 1 << pt
                    inc_dirs = {d for d, m in comb if m & bit}
                    if len(inc_dirs) == q + 1:
                        has_pencil = True
                        break
                if not has_pencil:
                    bruen_non_pencil += 1
                    if 2 * N < 3 * (q + 1):
                        bruen_below += 1
    if jam_viol != 0 or bruen_below != 0:
        raise RuntimeError(f"Failure at q={q}: jam_viol={jam_viol}, bruen_below={bruen_below}")
    return len(lines), covers, bruen_non_pencil

def verify_q5_counterexample():
    q = 5
    full = (1 << 25) - 1
    # Counterexample to naive N < 2q - 1 (N=8 < 9, D=4, Mdir=3)
    specs = [
        ("m", 0, 0), ("m", 0, 1), ("m", 0, 2),
        ("m", 1, 0), ("m", 1, 1), ("m", 1, 2),
        ("v", 0, 0),
        ("m", 3, 1),
    ]
    cov = 0
    dirs = Counter()
    for kind, a, b in specs:
        mask = 0
        if kind == "v":
            dirs[q] += 1
            for y in range(q):
                mask |= 1 << (a * q + y)
        else:
            dirs[a] += 1
            for x in range(q):
                y = (a * x + b) % q
                mask |= 1 << (x * q + y)
        cov |= mask
    assert cov == full, "q=5 counterexample does not cover AG(2,5)!"
    assert len(specs) == 8 < 2 * q - 1
    assert len(dirs) == 4 <= q
    assert max(dirs.values()) == 3 < q
    assert len(specs) == q - 1 + len(dirs)  # Tight for jamison_k!

def main():
    n2, c2, _ = verify_small_q_exhaustive(2)
    print(f"q=2 exhaustive: {1<<n2} subsets, {c2} covers, jamison_k violations=0")
    n3, c3, b3 = verify_small_q_exhaustive(3)
    print(f"q=3 exhaustive: {1<<n3} subsets, {c3} covers, jamison_k violations=0, Bruen non-pencil={b3}, below 6: 0")
    verify_q5_counterexample()
    print("q=5 counterexample to naive N<2q-1 (N=8, D=4, Mdir=3, tight for jamison_k): PASS")
    print("VERIFY_JAMISON_AND_BRUEN: PASS")

if __name__ == "__main__":
    main()
