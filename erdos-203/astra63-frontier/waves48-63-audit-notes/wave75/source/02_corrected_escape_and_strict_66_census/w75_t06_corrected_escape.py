#!/usr/bin/env python3
"""
Wave 75 Track 6: Zero-float verifier for corrected escape-set geometry
on O_q = (F_q*)^2, axis-aligned strengthening, (n, t_1, t_2) saturation
analysis, and the Q | L/r top-digit fiber projection lemma.

Zero-float: strictly integers, bitmasks, Counter, itertools.
"""
from collections import Counter, defaultdict
from itertools import combinations
from math import gcd
import time


def make_escape_lines(q):
    """
    All lines in AG(2, q) meeting O_q = (F_q*)^2.
    Direction d in {0, ..., q-1} means y = d*x + b (mod q).
    Direction d = q means x = b (mod q).
    Returns list of (d, b, mask) where bit (x-1)*(q-1)+(y-1) represents (x, y) in O_q.
    """
    lines = []
    for d in range(q + 1):
        for b in range(q):
            mask = 0
            for x in range(1, q):
                if d == q:
                    if x == b:
                        for y in range(1, q):
                            mask |= 1 << ((x - 1) * (q - 1) + (y - 1))
                else:
                    y = (d * x + b) % q
                    if y != 0:
                        mask |= 1 << ((x - 1) * (q - 1) + (y - 1))
            if mask != 0:
                lines.append((d, b, mask))
    return lines


def full_escape_mask(q):
    return (1 << ((q - 1) * (q - 1))) - 1


def class_stats(combo):
    c = Counter(line[0] for line in combo)
    items = sorted(c.items(), key=lambda kv: (-kv[1], kv[0]))
    t1 = items[0][1] if items else 0
    t2 = items[1][1] if len(items) > 1 else 0
    max_dirs = [d for d, cnt in items if cnt == t1]
    return t1, t2, max_dirs, c


def check_council_counterexample_and_sharpness(primes):
    print("=== 1. Council Counterexample & Universal Sharpness ===")
    for q in primes:
        full = full_escape_mask(q)
        # Council counterexample: y = m*x for m in F_q*
        pencil = []
        mask = 0
        for m in range(1, q):
            lm = 0
            for x in range(1, q):
                y = (m * x) % q
                if y != 0:
                    lm |= 1 << ((x - 1) * (q - 1) + (y - 1))
            pencil.append((m, 0, lm))
            mask |= lm
        t1, t2, max_dirs, _ = class_stats(pencil)
        if not (mask == full):
            raise RuntimeError(f"pencil failed to cover O_{q}")
        if not (len(pencil) == q - 1 and t1 == 1 and t2 == 1):
            raise RuntimeError('Verification check failed')
        if not (len(pencil) < (q - 1) + t1):
            raise RuntimeError("not refuting old bound")
        print(f"q={q:2d} COUNTEREXAMPLE: n={len(pencil)} < (q-1)+t1={q-1+t1}, t1={t1}, t2={t2}, covers O_q=True")

        # Sharpness of universal bound n >= q - 2 + t for ALL 1 <= t < q - 1
        for t in range(1, q - 1):
            fam = []
            mask = 0
            for m in range(1, q):
                lm = 0
                for x in range(1, q):
                    y = (m * x) % q
                    lm |= 1 << ((x - 1) * (q - 1) + (y - 1))
                fam.append((m, 0, lm))
                mask |= lm
            for b in range(1, t):
                lm = 0
                for x in range(1, q):
                    y = (1 * x + b) % q
                    if y != 0:
                        lm |= 1 << ((x - 1) * (q - 1) + (y - 1))
                fam.append((1, b, lm))
                mask |= lm
            t1, t2, max_dirs, _ = class_stats(fam)
            if not (mask == full and len(fam) == q - 2 + t and t1 == t):
                raise RuntimeError('Verification check failed')
            if not (all(d not in (0, q) for d in max_dirs)):
                raise RuntimeError('Verification check failed')
        print(f"q={q:2d} UNIVERSAL SHARPNESS: all t=1..{q-2} attained with n=q-2+t")

        # Axis-aligned sharpness witness: n = q - 1 + t for all 1 <= t < q - 1
        for t in range(1, q - 1):
            fam = []
            mask = 0
            for m in range(1, q):
                lm = 0
                for x in range(1, q):
                    y = (m * x) % q
                    lm |= 1 << ((x - 1) * (q - 1) + (y - 1))
                fam.append((m, 0, lm))
                mask |= lm
            for a in range(1, t + 1):
                lm = 0
                for y in range(1, q):
                    lm |= 1 << ((a - 1) * (q - 1) + (y - 1))
                fam.append((q, a, lm))
                mask |= lm
            t1, t2, max_dirs, _ = class_stats(fam)
            if not (mask == full and len(fam) == q - 1 + t and t1 == t):
                raise RuntimeError('Verification check failed')
            if not (q in max_dirs):
                raise RuntimeError("vertical class must be maximal")
        print(f"q={q:2d} AXIS-ALIGNED SHARPNESS (non-minimal witness): all t=1..{q-2} attained with n=q-1+t")


def exhaustive_q3():
    print("\n=== 2. Exhaustive Check on O_3 (all 2^10 - 1 = 1023 subsets) ===")
    q = 3
    lines = make_escape_lines(q)
    if not (len(lines) == 10):
        raise RuntimeError('Verification check failed')
    full = full_escape_mask(q)
    univ_violations = 0
    axis_violations = 0
    by_sig = Counter()
    total = 0
    for n in range(1, len(lines) + 1):
        for combo in combinations(lines, n):
            total += 1
            mask = 0
            for l in combo:
                mask |= l[2]
            if mask != full:
                continue
            t1, t2, max_dirs, _ = class_stats(combo)
            has_axis_max = any(d in (0, q) for d in max_dirs)
            if t1 < q - 1:
                if n < q - 2 + t1:
                    univ_violations += 1
                if has_axis_max and n < q - 1 + t1:
                    axis_violations += 1
            if n <= q + 1:
                by_sig[(n, t1, t2, has_axis_max)] += 1
    if not (total == 1023):
        raise RuntimeError('Verification check failed')
    if not (univ_violations == 0):
        raise RuntimeError('Verification check failed')
    if not (axis_violations == 0):
        raise RuntimeError('Verification check failed')
    print(f"Total nonempty subsets checked: {total}")
    print(f"Universal bound (n < q-2+t1, 1<=t1<q-1) violations: {univ_violations}")
    print(f"Axis-aligned bound (n < q-1+t1, 1<=t1<q-1) violations: {axis_violations}")
    print("Covering signatures (n, t1, t2, has_axis_max) for n <= 4:")
    for sig, cnt in sorted(by_sig.items()):
        print(f"  {sig}: {cnt}")


def exhaustive_q5():
    print("\n=== 3. Exhaustive Check on O_5 (symmetry-reduced & exact) ===")
    q = 5
    lines = make_escape_lines(q)
    if not (len(lines) == 28):
        raise RuntimeError('Verification check failed')
    full = full_escape_mask(q)

    by_dir = defaultdict(list)
    for l in lines:
        by_dir[l[0]].append(l)

    def count_coverings(n, t1_max=None, req_axis_max=False, req_t1=None, fix_dir=None):
        """Enumerate all subsets of size n (optionally fixing direction count of fix_dir)."""
        pass

    # For q = 5, verify:
    # (A) Universal bound n < q - 2 + t1 for t1 in {1, 2, 3} => n <= 3, 4, 5
    #     Also record ALL coverings at boundary n = q - 2 + t1 (n = 4, 5, 6)
    #     and check (t1, t2, has_axis_max).
    # Note: for n = 4, C(28,4) = 20475
    #       for n = 5, C(28,5) = 98280
    #       for n = 6, C(28,6) = 376740
    # Total ~495k subsets — runs in ~1-2 seconds in Python!
    univ_viol = 0
    axis_viol = 0
    sig_n = defaultdict(Counter)
    sample_sat = {}

    t0 = time.time()
    for n in [1, 2, 3, 4, 5, 6]:
        cnt = 0
        cov = 0
        for combo in combinations(lines, n):
            cnt += 1
            mask = 0
            for l in combo:
                mask |= l[2]
            if mask != full:
                continue
            cov += 1
            t1, t2, max_dirs, _ = class_stats(combo)
            has_axis_max = any(d in (0, q) for d in max_dirs)
            if t1 < q - 1:
                if n < q - 2 + t1:
                    univ_viol += 1
                    print("VIOLATION UNIV:", n, t1, t2, [(l[0], l[1]) for l in combo])
                if has_axis_max and n < q - 1 + t1:
                    axis_viol += 1
                    print("VIOLATION AXIS:", n, t1, t2, [(l[0], l[1]) for l in combo])
            sig = (n, t1, t2, has_axis_max)
            sig_n[n][sig] += 1
            if sig not in sample_sat:
                sample_sat[sig] = [(l[0], l[1]) for l in combo]
        print(f"  n={n}: checked={cnt:7d}, coverings={cov:6d}")

    # (B) Also check axis-aligned violations for t1=3, n=6 (already covered above!)
    #     and check n=7 with axis-aligned t1=3 (symmetry: fix vertical dir d=5, size=3,
    #     4 choices of 3 lines from {x=1,2,3,4}; pick 4 more from 24 remaining lines).
    #     Since swapping x <-> y maps horizontal max to vertical max, checking d=5 covers
    #     all axis-aligned maximal classes up to symmetry.
    non_vert = [l for l in lines if l[0] != q]
    vert = by_dir[q]
    n = 7
    cnt_7 = 0
    cov_7 = 0
    sat_7 = Counter()
    sample_7 = {}
    for v_combo in combinations(vert, 3):
        vmask = 0
        for l in v_combo:
            vmask |= l[2]
        for o_combo in combinations(non_vert, 4):
            cnt_7 += 1
            mask = vmask
            for l in o_combo:
                mask |= l[2]
            if mask != full:
                continue
            combo = v_combo + o_combo
            t1, t2, max_dirs, _ = class_stats(combo)
            if t1 > 3:
                continue
            cov_7 += 1
            has_axis_max = True
            sig = (n, t1, t2, has_axis_max)
            sat_7[sig] += 1
            if sig not in sample_7:
                sample_7[sig] = [(l[0], l[1]) for l in combo]
    elapsed = time.time() - t0
    print(f"  n=7 (fixed vert t1=3): checked={cnt_7:7d}, coverings(t1=3)={cov_7:6d} ({elapsed:.2f}s)")
    if not (univ_viol == 0):
        raise RuntimeError('Verification check failed')
    if not (axis_viol == 0):
        raise RuntimeError('Verification check failed')
    print(f"q=5 Universal bound violations (n <= 6): {univ_viol}")
    print(f"q=5 Axis-aligned bound violations (n <= 6): {axis_viol}")

    print("\n--- q=5 Boundary & Saturation Signatures (t1 < q-1=4) ---")
    for n in [4, 5, 6]:
        for sig, c in sorted(sig_n[n].items()):
            _, t1, t2, is_ax = sig
            if t1 < q - 1 and n in (q - 2 + t1, q - 1 + t1):
                print(f"  sig={sig}: count={c:5d}  example={sample_sat[sig]}")
    for sig, c in sorted(sat_7.items()):
        print(f"  sig={sig}: count={c:5d}  example={sample_7[sig]}")

    # Check if (n = q - 2 + t1, t2 >= 2) has ANY covering for q = 5!
    print("\n--- q=5 Test: can n = q - 2 + t1 cover O_5 with t2 >= 2? ---")
    for t1 in [1, 2, 3]:
        n = q - 2 + t1
        found = [(sig, c) for sig, c in sig_n[n].items() if sig[1] == t1 and sig[2] >= 2]
        print(f"  t1={t1}, n={n}: coverings with t2>=2 -> {found}")
    print("\n--- q=5 Test: can n = q - 1 + t1 cover O_5 with t2 >= 2? ---")
    for t1 in [1, 2, 3]:
        n = q - 1 + t1
        if n <= 6:
            found = [(sig, c) for sig, c in sig_n[n].items() if sig[1] == t1 and sig[2] >= 2]
        else:
            found = [(sig, c) for sig, c in sat_7.items() if sig[1] == t1 and sig[2] >= 2]
        print(f"  t1={t1}, n={n}: coverings with t2>=2 -> {found}")


def check_q5_saturation_minimal():
    """Specifically check if there exist MINIMAL coverings at n=q-1+t1 with axis-aligned max class."""
    print("\n--- q=5 Test: Minimal axis-aligned coverings at n = q - 1 + t1 ---")
    q = 5
    lines = make_escape_lines(q)
    full = full_escape_mask(q)
    by_dir = defaultdict(list)
    for l in lines:
        by_dir[l[0]].append(l)
    non_vert = [l for l in lines if l[0] != q]
    vert = by_dir[q]
    for t1 in [1, 2, 3]:
        n = q - 1 + t1
        min_cov = 0
        min_ex = None
        for v_combo in combinations(vert, t1):
            vmask = 0
            for l in v_combo:
                vmask |= l[2]
            for o_combo in combinations(non_vert, n - t1):
                mask = vmask
                for l in o_combo:
                    mask |= l[2]
                if mask != full:
                    continue
                combo = v_combo + o_combo
                ct1, ct2, _, _ = class_stats(combo)
                if ct1 != t1:
                    continue
                # Check minimality
                is_min = True
                for i in range(len(combo)):
                    m2 = 0
                    for j, l in enumerate(combo):
                        if j != i:
                            m2 |= l[2]
                    if m2 == full:
                        is_min = False
                        break
                if is_min:
                    min_cov += 1
                    if min_ex is None:
                        min_ex = [(l[0], l[1]) for l in combo]
        print(f"  t1={t1}, n={n}: minimal vert-max coverings = {min_cov}, example = {min_ex}")


def targeted_q7_saturation():
    """
    Targeted exact check for q=7:
    Can n = q - 2 + t1 (1 <= t1 < 6) cover O_7 with t2 >= 2?
    Use the exact saturation geometry:
    If t1 is non-axis (WLOG slope m=1, using GL/scaling symmetry on O_7: y->m*y preserves O_7!),
    every unused line of slope 1 (b != 0) hits O_7 in exactly q-2 = 5 points.
    And n - t1 = q - 2 = 5 non-slope-1 lines must form a BIJECTION with those 5 points
    for EACH unused line of slope 1!
    """
    print("\n=== 4. Targeted Exact Search on O_7 (saturation at n = q - 2 + t1, t2 >= 2) ===")
    q = 7
    full = full_escape_mask(q)
    lines = make_escape_lines(q)
    # By scaling y -> m^{-1} y, WLOG maximal class has slope m = 1.
    # For n = q - 2 + t1 = 5 + t1 to cover O_7, y = x (b=0) MUST be included
    # (otherwise b=0 has q-1 = 6 points in O_7 > 5 remaining lines).
    # So pick t1 - 1 intercepts from {1, 2, 3, 4, 5, 6} to include in slope 1.
    # Remaining intercepts B_unused has size 7 - t1 >= 2.
    # Pick any b0 in B_unused. The 5 other lines must hit all 5 points of
    # L(1, b0) \cap O_7 AND all 5 points of L(1, b1) \cap O_7 for all b1 in B_unused!
    other_lines = [l for l in lines if l[0] != 1]

    def points_on_line_in_escape(d, b):
        pts = []
        for x in range(1, q):
            if d == q:
                if x == b:
                    pts.extend((x, y) for y in range(1, q))
            else:
                y = (d * x + b) % q
                if y != 0:
                    pts.append((x, y))
        return pts

    # Test t1 = 2, 3, 4, 5 with n = 5 + t1
    for t1 in [2, 3, 4, 5]:
        n = 5 + t1
        # Choose which b0 in {1..6} is unused, and pick t1-1 other intercepts to be used.
        # Note: scaling (x,y) -> (c*x, c*y) acts transitively on b in {1..6}!
        # So WLOG b0 = 1 is UNUSED, and b=0 IS USED.
        # Pick t1-1 elements from {2,3,4,5,6} to be used; remaining are unused.
        b0 = 1
        pts0 = points_on_line_in_escape(1, b0)
        if not (len(pts0) == q - 2):
            raise RuntimeError('Verification check failed')

        # For each point p in pts0, candidate lines are non-(slope 1) lines through p
        cands_per_pt = []
        for (px, py) in pts0:
            cands = []
            for l in other_lines:
                d, b, m = l
                if (px == b) if d == q else ((d * px + b) % q == py):
                    cands.append(l)
            cands_per_pt.append(cands)
        # Each cands has q = 7 lines (total q+1=8 directions minus slope 1).

        # Precompute bitmask of unused-line requirements when picking B_used_nonzero
        found_t2_ge2 = 0
        ex_t2_ge2 = None
        total_cov = 0
        t2_dist = Counter()
        for used_nz in combinations([2, 3, 4, 5, 6], t1 - 1):
            used_set = {0} | set(used_nz)
            unused_set = set(range(7)) - used_set
            # All 5 points of EVERY unused line must be covered
            req_mask = 0
            for bu in unused_set:
                for (px, py) in points_on_line_in_escape(1, bu):
                    req_mask |= 1 << ((px - 1) * (q - 1) + (py - 1))

            # Filter candidates in cands_per_pt to those that hit EXACTLY 1 point of EACH unused line!
            # (By pigeonhole, since 5 lines cover 5 points on each unused line, each line hits 1 point on each.)
            filt = []
            for cands in cands_per_pt:
                fc = []
                for l in cands:
                    ok = True
                    d, b, _ = l
                    for bu in unused_set:
                        # intersect y = x + bu with l
                        if d == q:
                            ix = b
                            iy = (ix + bu) % q
                        else:
                            if d == 1:
                                ok = False
                                break
                            ix = ((bu - b) * pow(d - 1, -1, q)) % q
                            iy = (ix + bu) % q
                        if ix == 0 or iy == 0:
                            ok = False
                            break
                    if ok:
                        fc.append(l)
                filt.append(fc)

            # Backtrack over the 5 points of b0
            def bt(idx, cur_mask, chosen, dir_counts):
                nonlocal found_t2_ge2, ex_t2_ge2, total_cov
                if idx == 5:
                    if (cur_mask & req_mask) == req_mask:
                        t2 = max(dir_counts.values()) if dir_counts else 0
                        total_cov += 1
                        t2_dist[t2] += 1
                        if t2 >= 2:
                            found_t2_ge2 += 1
                            if ex_t2_ge2 is None:
                                ex_t2_ge2 = (sorted(used_set), [(l[0], l[1]) for l in chosen])
                    return
                for l in filt[idx]:
                    d = l[0]
                    if dir_counts.get(d, 0) >= t1:
                        continue
                    # No two chosen lines may share a point on any unused line
                    if (cur_mask & l[2]) & req_mask:
                        continue
                    dir_counts[d] = dir_counts.get(d, 0) + 1
                    chosen.append(l)
                    bt(idx + 1, cur_mask | l[2], chosen, dir_counts)
                    chosen.pop()
                    if dir_counts[d] == 1:
                        del dir_counts[d]
                    else:
                        dir_counts[d] -= 1

            bt(0, 0, [], {})
        print(f"  q=7 t1={t1}, n={n} (WLOG slope=1, b=0 used, b=1 unused): "
              f"coverings={total_cov}, t2_dist={dict(sorted(t2_dist.items()))}, "
              f"t2>=2={found_t2_ge2}")
        if ex_t2_ge2 is not None:
            print(f"    EXAMPLE t2>=2: slope1_b={ex_t2_ge2[0]}, other={ex_t2_ge2[1]}")


def verify_fiber_lemma():
    print("\n=== 5. Exact Q | (L/r) Top-Digit Fiber Projection Lemma ===")
    # A top-r-digit fiber modulo L is {(x0 + k*(L//r)) mod L : k in 0..r-1}
    # Escape membership mod Q is: (x % Q != 0)
    # Lemma: x % Q is constant on EVERY top-r-digit fiber mod L  <==>  Q | (L // r).
    cases = [
        # (q, Q, L, r, expected_preserved, description)
        (3, 3, 3, 3, False, "q=3, v_3(L)=1, r=q=3 -> FAIL"),
        (3, 3, 9, 3, True,  "q=3, v_3(L)=2, r=q=3 -> PASS"),
        (3, 3, 15, 5, True, "q=3, v_3(L)=1, r=5!=q -> PASS"),
        (3, 9, 9, 3, False, "Q=3^2, v_3(L)=2, r=3 -> FAIL"),
        (3, 9, 27, 3, True, "Q=3^2, v_3(L)=3, r=3 -> PASS"),
        (5, 5, 5, 5, False, "q=5, v_5(L)=1, r=q=5 -> FAIL"),
        (5, 5, 25, 5, True, "q=5, v_5(L)=2, r=q=5 -> PASS"),
        (5, 5, 15, 3, True, "q=5, v_5(L)=1, r=3!=q -> PASS"),
        (5, 5, 35, 7, True, "q=5, v_5(L)=1, r=7!=q -> PASS"),
        (5, 25, 25, 5, False, "Q=5^2, v_5(L)=2, r=5 -> FAIL"),
        (5, 25, 125, 5, True, "Q=5^2, v_5(L)=3, r=5 -> PASS"),
        (7, 7, 7, 7, False, "q=7, v_7(L)=1, r=q=7 -> FAIL"),
        (7, 7, 49, 7, True, "q=7, v_7(L)=2, r=q=7 -> PASS"),
        (7, 7, 21, 3, True, "q=7, v_7(L)=1, r=3!=q -> PASS"),
        (7, 49, 49, 7, False, "Q=7^2, v_7(L)=2, r=7 -> FAIL"),
        (7, 49, 343, 7, True, "Q=7^2, v_7(L)=3, r=7 -> PASS"),
    ]
    for q, Q, L, r, expected, desc in cases:
        if not (L % r == 0):
            raise RuntimeError('Verification check failed')
        step = L // r
        div_cond = (step % Q == 0)
        # Check exhaustively over all base residues x0 in 0..step-1
        preserved = True
        changed_fibers = 0
        esc_flip_fibers = 0
        for x0 in range(step):
            mods = {(x0 + k * step) % Q for k in range(r)}
            escs = {((x0 + k * step) % Q != 0) for k in range(r)}
            if len(mods) > 1:
                preserved = False
                changed_fibers += 1
            if len(escs) > 1:
                esc_flip_fibers += 1
        if not (div_cond == expected):
            raise RuntimeError(f"Mismatch div_cond on {desc}")
        if not (preserved == expected):
            raise RuntimeError(f"Mismatch preserved on {desc}")
        print(f"  {desc:32s} | Q|(L/r)={str(div_cond):5s} | preserved={str(preserved):5s} "
              f"| changed_fibers={changed_fibers}/{step} | esc_flip={esc_flip_fibers}/{step}")
    print("PASS: Q | (L/r) lemma holds strictly across all tested cases (iff).")


def main():
    check_council_counterexample_and_sharpness([3, 5, 7, 11])
    exhaustive_q3()
    exhaustive_q5()
    check_q5_saturation_minimal()
    targeted_q7_saturation()
    verify_fiber_lemma()
    print("\nALL CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
