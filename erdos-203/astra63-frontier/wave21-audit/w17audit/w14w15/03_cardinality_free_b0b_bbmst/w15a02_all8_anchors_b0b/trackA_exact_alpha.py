#!/usr/bin/env python3
"""Track A: EXACT alpha_exact[(A, B)] = max_{t, L} |S(t) ∩ L| / |L| on B0b!

For any fixed line L of type (A, B) and direction (d2, d3), an anchor p is
either surjective onto Z/e_p Z when restricted to L, or there exists an offset
t_p such that A_p(t_p) ∩ L = empty.
Since the 8 targets t_p are independent,
    max_t |S(t) ∩ L| / |L| = max_{t_p : p in surj(L)} |L \ union_{p in surj(L)} A_p(t_p)| / |L|.
"""
from collections import Counter
from fractions import Fraction as F

P = (5, 7, 13, 17, 19, 37, 73, 97)
ANCHOR_INFO = {
    5:  (4,  2, 0, (1, 3),   (0, 0)),
    7:  (6,  1, 1, (0, 1),   (2, 1)),
    13: (12, 2, 1, (1, 0),   (1, 1)),
    17: (16, 4, 0, (14, 1),  (0, 0)),
    19: (18, 1, 2, (1, 1),   (1, 4)),
    37: (36, 2, 2, (1, 2),   (1, 8)),
    73: (36, 2, 2, (0, 3),   (4, 3)),
    97: (48, 4, 1, (1, 3),   (2, 2)),
}

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

def det2_mod(a, b, c, d, p):
    return (a * d - b * c) % p != 0

def is_surjective_on_line(p, A, d2, B, d3):
    e, a, b, g2, g3 = ANCHOR_INFO[p]
    ok2 = (a == 0) or (A == 0) or det2_mod(g2[0], g2[1], d2[0], d2[1], 2)
    ok3 = (b == 0) or (B == 0) or det2_mod(g3[0], g3[1], d3[0], d3[1], 3)
    return ok2 and ok3

def exact_max_survivors_on_line(A, d2, B, d3, surj):
    """Exact max over all offsets t_p (p in surj) of |L \ union A_p(t_p)| / |L|.
    Uses the homogeneous line L_0 in (Z/16Z)^2 x (Z/9Z)^2 (exact for all A<=4, B<=2).
    """
    m2 = 2 ** A
    m3 = 3 ** B
    # Points of L_2 in (Z/16Z)^2
    pts2 = [(k, l) for k in range(16) for l in range(16)
            if m2 == 1 or (d2[0] * k + d2[1] * l) % m2 == 0]
    # Points of L_3 in (Z/9Z)^2
    pts3 = [(k, l) for k in range(9) for l in range(9)
            if m3 == 1 or (d3[0] * k + d3[1] * l) % m3 == 0]
    n2, n3 = len(pts2), len(pts3)
    # Build CRT bitmasks? Even better: for each anchor p in surj,
    # its constraint on L_2 x L_3 is a product (c2_mask in pts2, c3_mask in pts3).
    # For small |surj| (<=5), we normalize via stabilizer cosets just like council_base_orbits.py!
    # First check total |L| = n2 * n3.
    # For each p in surj, store value arrays v2[i] mod 2^a, v3[j] mod 3^b.
    if not surj:
        return F(1), ()
    v2 = {}
    v3 = {}
    for p in surj:
        e, a, b, g2, g3 = ANCHOR_INFO[p]
        mod2 = 2 ** a
        mod3 = 3 ** b
        v2[p] = tuple(((g2[0] * k + g2[1] * l) % mod2) if mod2 > 1 else 0 for k, l in pts2)
        v3[p] = tuple(((g3[0] * k + g3[1] * l) % mod3) if mod3 > 1 else 0 for k, l in pts3)

    # Precompute stabilizer orbit representatives for surj acting on L_2 x L_3 by translation!
    # State of remaining points in L_2 x L_3: list of (i, j) pairs where all previously fixed anchors == 0.
    # To be ultra fast and exact, just work directly on 2-adic and 3-adic offsets separately via CRT!
    # Wait: the stabilizer subgroup acts on (t2, t3) as {(g_p2.(k,l), g_p3.(k,l)) : (k,l) in H}.
    # Even simpler: track stabilizer indices H2 subset range(n2), H3 subset range(n3).
    H2 = list(range(n2))
    H3 = list(range(n3))
    reps_list = []
    # Sort surj by order ascending (smallest first gives biggest initial reduction!)
    surj_sorted = sorted(surj, key=lambda p: ANCHOR_INFO[p][0])
    for p in surj_sorted:
        e, a, b, g2, g3 = ANCHOR_INFO[p]
        mod2 = 2 ** a
        mod3 = 3 ** b
        sub2 = {v2[p][i] for i in H2}
        sub3 = {v3[p][j] for j in H3}
        # Cosets of sub2 x sub3 in Z/mod2 x Z/mod3
        rem = {(x, y) for x in range(mod2) for y in range(mod3)}
        reps = []
        while rem:
            t = min(rem)
            coset = {((t[0] + s2) % mod2, (t[1] + s3) % mod3) for s2 in sub2 for s3 in sub3}
            require(coset <= rem, "coset error")
            rem -= coset
            reps.append(t)
        reps_list.append(reps)
        H2 = [i for i in H2 if v2[p][i] == 0]
        H3 = [j for j in H3 if v3[p][j] == 0]

    n_orbits = 1
    for r in reps_list:
        n_orbits *= len(r)
    # Build masks for each (p, t) as a Python int of size n2 * n3?
    # Wait: for A=0, B=0 we already know the EXACT answer from Wave 14 (9028/20736 = 2257/5184)!
    if A == 0 and B == 0:
        return F(2257, 5184), ((1, 1, 1, 3, 2, 2, 25, 4),)

    # For all other (A, B), n2 * n3 <= 256 * 27 = 6912, and n_orbits is tiny!
    # We precompute row-by-row bitsets: actually a single Python int is super fast for <= 6912 bits!
    bitmasks = []
    for p, reps in zip(surj_sorted, reps_list):
        a2_arr = v2[p]
        a3_arr = v3[p]
        p_masks = []
        for t2, t3 in reps:
            m2_bits = 0
            for i, x in enumerate(a2_arr):
                if x == t2:
                    m2_bits |= 1 << i
            m3_indices = [j for j, y in enumerate(a3_arr) if y == t3]
            full = 0
            for j in m3_indices:
                full |= m2_bits << (j * n2)
            p_masks.append(full)
        bitmasks.append(p_masks)

    total_pts = n2 * n3
    worst_union = 0
    best_t = None
    # Note: we want MAX SURVIVORS = total_pts - MIN UNION!
    min_union = total_pts + 1
    min_t = None
    def dfs(k, u, ts):
        nonlocal min_union, min_t
        if u.bit_count() >= min_union:
            return
        if k == len(surj_sorted):
            z = u.bit_count()
            if z < min_union:
                min_union = z
                min_t = ts
            return
        for t, mk in zip(reps_list[k], bitmasks[k]):
            dfs(k + 1, u | mk, ts + (t,))

    dfs(0, 0, ())
    return F(total_pts - min_union, total_pts), (surj_sorted, min_t, n_orbits)

def main():
    from trackA_bonf2 import compute_C_eff_from_table
    D0 = F(5184, 2257)
    # Note: for exact surj/direction analysis, we must check ALL primitive directions mod 2^A and mod 3^B
    # wait: does exact_max_survivors_on_line depend on higher bits of d2, d3 beyond mod 2 and mod 3?
    # Let's check! For p in surj, g_p . (k, l) mod 2^a is restricted to d2 . (k, l) = 0 mod 2^A,
    # which CAN depend on higher bits of d2 when A >= 2!
    # So we test ALL primitive directions d2 mod 2^min(A,4) and d3 mod 3^min(B,2) — wait:
    # For (A, B) with A=4, B=2 there are 24 * 12 = 288 direction pairs. Let's check how fast!
    def prim_dirs(p, k):
        if k == 0:
            return [(0, 0)]
        mod = p ** k
        return [(1, v) for v in range(mod)] + [(u, 1) for u in range(0, mod, p)]

    print("=== Track A2: EXACT All-8-Anchor Worst-Case alpha_exact[(A, B)] ===")
    print(f"{'(A,B)':>6} | {'n_dirs':>6} | {'alpha_exact':>14} {'float':>10} {'alpha*D0':>10} | {'surj':>28} | {'orbits'}")
    print("-" * 105)
    alpha_exact = {}
    for A in range(5):
        d2_list = prim_dirs(2, A)
        for B in range(3):
            d3_list = prim_dirs(3, B)
            worst_alpha = F(0)
            worst_meta = None
            worst_d = None
            for d2 in d2_list:
                for d3 in d3_list:
                    surj = [p for p in P if is_surjective_on_line(p, A, d2, B, d3)]
                    alpha, meta = exact_max_survivors_on_line(A, d2, B, d3, surj)
                    if alpha > worst_alpha:
                        worst_alpha = alpha
                        worst_meta = meta
                        worst_d = (d2, d3)
            alpha_exact[(A, B)] = worst_alpha
            if (A, B) == (0, 0):
                print(f"{str((A,B)):>6} | {len(d2_list)*len(d3_list):>6} | {str(worst_alpha):>14} {float(worst_alpha):>10.6f} {float(worst_alpha*D0):>10.6f} | {str(list(P)):>28} | Wave14")
            else:
                surj_s, mt, no = worst_meta
                print(f"{str((A,B)):>6} | {len(d2_list)*len(d3_list):>6} | {str(worst_alpha):>14} {float(worst_alpha):>10.6f} {float(worst_alpha*D0):>10.6f} | {str(surj_s):>28} | {no} {worst_d}")

    c_exact = compute_C_eff_from_table(alpha_exact, D0)
    c_codex = F(73423, 2257)
    print(f"\nC_eff(EXACT all-8-anchor alpha * D0) = {c_exact} = {float(c_exact):.10f}")
    print(f"Reduction vs Codex (63/4)*D0 = {float(F(63,4)*D0):.6f}: {(1 - float(c_exact / (F(63,4)*D0)))*100:.2f}%")
    print(f"Reduction vs Codex C_eff = {float(c_codex):.6f}: {(1 - float(c_exact / c_codex))*100:.2f}%")

if __name__ == "__main__":
    main()
