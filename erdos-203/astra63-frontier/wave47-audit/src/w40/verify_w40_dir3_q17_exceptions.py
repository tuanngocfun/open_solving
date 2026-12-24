#!/usr/bin/env python3
"""Use M_5 (zero cross terms when e1=e3=0!) + M_2 + M_4 to close Exceptions #2 and #3 (q=17)
and double-check Exception #1 (5x5 q=19) without M_4.
Strictly exact GF(q) arithmetic, zero bare asserts.
"""
import time
from itertools import combinations
from close_4x4_5x5 import hom_poly_from_normals, gf_nullspace, gf_solve, esym, check_cover_exact, verify_null_constraint


def enum_odd_even_sym(q, sz, e2v, force_e5_zero=True):
    """Enumerate all subsets of GF(q) of size sz with e1=0, e3=0, e2=e2v (and e5=0 if force_e5_zero)."""
    half = (q - 1) // 2
    out = []
    if sz == 4:
        # {+-r1, +-r2}, r1^2 + r2^2 = -e2v
        S2 = (-e2v) % q
        for r1 in range(1, half + 1):
            u = (r1 * r1) % q
            w = (S2 - u) % q
            if w == 0 or w == u:
                continue
            if pow(w, half, q) == 1:
                r2 = next(x for x in range(1, half + 1) if (x * x) % q == w)
                if r2 > r1:
                    out.append((r1, q - r1, r2, q - r2))
    elif sz == 5 and force_e5_zero:
        # {0, +-r1, +-r2}, r1^2 + r2^2 = -e2v
        S2 = (-e2v) % q
        for r1 in range(1, half + 1):
            u = (r1 * r1) % q
            w = (S2 - u) % q
            if w == 0 or w == u:
                continue
            if pow(w, half, q) == 1:
                r2 = next(x for x in range(1, half + 1) if (x * x) % q == w)
                if r2 > r1:
                    out.append((0, r1, q - r1, r2, q - r2))
    elif sz == 6 and force_e5_zero:
        # {+-r1, +-r2, +-r3}, r1^2 + r2^2 + r3^2 = -e2v
        S2 = (-e2v) % q
        for r1 in range(1, half + 1):
            for r2 in range(r1 + 1, half + 1):
                w = (S2 - r1 * r1 - r2 * r2) % q
                if w == 0 or w == (r1 * r1) % q or w == (r2 * r2) % q:
                    continue
                if pow(w, half, q) == 1:
                    r3 = next(x for x in range(1, half + 1) if (x * x) % q == w)
                    if r3 > r2:
                        out.append((r1, q - r1, r2, q - r2, r3, q - r3))
    elif sz == 7 and force_e5_zero:
        # {0, +-r1, +-r2, +-r3}, r1^2 + r2^2 + r3^2 = -e2v
        S2 = (-e2v) % q
        for r1 in range(1, half + 1):
            for r2 in range(r1 + 1, half + 1):
                w = (S2 - r1 * r1 - r2 * r2) % q
                if w == 0 or w == (r1 * r1) % q or w == (r2 * r2) % q:
                    continue
                if pow(w, half, q) == 1:
                    r3 = next(x for x in range(1, half + 1) if (x * x) % q == w)
                    if r3 > r2:
                        out.append((0, r1, q - r1, r2, q - r2, r3, q - r3))
    elif sz == 8 and force_e5_zero:
        # {+-r1, +-r2, +-r3, +-r4}, r1^2+...+r4^2 = -e2v
        S2 = (-e2v) % q
        for r1 in range(1, half + 1):
            for r2 in range(r1 + 1, half + 1):
                for r3 in range(r2 + 1, half + 1):
                    w = (S2 - r1 * r1 - r2 * r2 - r3 * r3) % q
                    if w == 0 or w in ((r1 * r1) % q, (r2 * r2) % q, (r3 * r3) % q):
                        continue
                    if pow(w, half, q) == 1:
                        r4 = next(x for x in range(1, half + 1) if (x * x) % q == w)
                        if r4 > r3:
                            out.append((r1, q - r1, r2, q - r2, r3, q - r3, r4, q - r4))
    return out


def close_q17_via_M5(label, a, b, c, d, m):
    t0 = time.perf_counter()
    q = 17
    alpha, beta = q - a, q - b
    nlist = [(1, 0, a), (0, 1, b), (1, 1, c), (1, m, d)]
    _, m2 = verify_null_constraint(q, a, b, c, d, m, 2)
    _, m3 = verify_null_constraint(q, a, b, c, d, m, 3)
    _, m4 = verify_null_constraint(q, a, b, c, d, m, 4)
    _, m5 = verify_null_constraint(q, a, b, c, d, m, 5)
    ns5 = gf_nullspace(m5, q)
    print(f"\n=== {label}: q=17, (a,b,c,d)=({a},{b},{c},{d}), (alpha,beta,c,d)=({alpha},{beta},{c},{d}), m={m} ===")
    print(f"  M5 ({len(m5)}x4) nullspace dim={len(ns5)}: {ns5}")
    # Also check M5 rank on columns with mult >= 5
    active5 = [i for i in range(4) if nlist[i][2] >= 5]
    m5_act = [[row[i] for i in active5] for row in m5]
    ns5_act = gf_nullspace(m5_act, q)
    print(f"  active5={active5}, M5_act nullspace dim={len(ns5_act)}")

    if len(ns5_act) == 0:
        print("  => e1 = e3 = e5 = 0 FORCED FOR ALL 4 SETS!! (Every set is symmetric around 0!)")
        # For Exception #2: D={+-1, +-d2} (7 reps by scaling), C={0, +-c1, +-c2}, A={0, +-a1, +-a2}, B={+-b1, +-b2, +-b3}!
        # For Exception #3: D={0, +-1, +-d2} (7 reps by scaling), A={+-a1, +-a2, +-a3}, C={0, +-c1, +-c2, +-c3}, B={+-b1..+-b4}!
        ns2 = gf_nullspace(m2, q)
        # Parameterize (e2C, e2D) via ns2 = [v0, v1]
        v0, v1 = ns2[0], ns2[1]
        half = (q - 1) // 2
        found = None
        checked_D = 0
        checked_CD = 0
        checked_CDA = 0

        if d == 4:
            D_reps = [(1, q - 1, d2, q - d2) for d2 in range(2, half + 1)]
        else:
            D_reps = [(0, 1, q - 1, d2, q - d2) for d2 in range(2, half + 1)]

        # Precompute M4 cross-term formula
        r4, _ = verify_null_constraint(q, a, b, c, d, m, 4)
        active4 = [i for i in range(4) if nlist[i][2] >= 4]
        mat4_ab = [[row[0], row[1]] for row in m4]

        for Dset in D_reps:
            checked_D += 1
            eD = esym(Dset, q)
            e2D = eD[2]
            e4D = eD[4]
            Dmask = sum(1 << x for x in Dset)
            # For each e2C in GF(17), compute e2Ac, e2Bc from v0*e2C + v1*e2D
            for e2C in range(q):
                e2 = [((e2C * v0[i] + e2D * v1[i]) % q) for i in range(4)]
                e2A = (-e2[0]) % q
                e2B = (-e2[1]) % q
                # Compute M4 cross term vector
                c4 = [0] * len(r4)
                for i in range(4):
                    for j in range(i + 1, 4):
                        wt = (e2[i] * e2[j]) % q
                        if wt == 0:
                            continue
                        n2 = list(nlist)
                        n2[i] = (n2[i][0], n2[i][1], n2[i][2] - 2)
                        n2[j] = (n2[j][0], n2[j][1], n2[j][2] - 2)
                        hm = hom_poly_from_normals(n2, q)
                        for ri, (ex, _ey) in enumerate(r4):
                            c4[ri] = (c4[ri] + wt * hm[ex]) % q

                Cs = enum_odd_even_sym(q, c, e2C, force_e5_zero=True)
                if not Cs:
                    continue
                As = enum_odd_even_sym(q, alpha, e2A, force_e5_zero=True)
                if not As:
                    continue
                A_by_e4 = {}
                for Aset in As:
                    e4A = esym(Aset, q)[4]
                    A_by_e4.setdefault(e4A, []).append(Aset)

                for Cset in Cs:
                    checked_CD += 1
                    e4C = esym(Cset, q)[4]
                    Cmask = sum(1 << x for x in Cset)
                    rhs4 = [(-c4[ri] - m4[ri][2] * e4C - m4[ri][3] * e4D) % q for ri in range(len(r4))]
                    p4, b4 = gf_solve(mat4_ab, rhs4, q)
                    if p4 is None:
                        continue
                    sols = [p4] if not b4 else [[(p4[0] + s * b4[0][0]) % q, (p4[1] + s * b4[0][1]) % q] for s in range(q)]
                    for e4Ac, e4Bc in sols:
                        e4A = (e2[0] * e2[0] - e4Ac) % q
                        candAs = A_by_e4.get(e4A, [])
                        if not candAs:
                            continue
                        for Aset in candAs:
                            checked_CDA += 1
                            # Compute B_avail = {y : for all x in Aset, x+y in C or x+my in D}
                            # Since B is symmetric around 0, also y and -y must both be in B_avail!
                            B_pos = []
                            for y in range(1, half + 1):
                                ok = True
                                for x in Aset:
                                    if not ((Cmask >> ((x + y) % q)) & 1) and not ((Dmask >> ((x + m * y) % q)) & 1):
                                        ok = False
                                        break
                                if ok:
                                    B_pos.append(y)
                            need_pairs = beta // 2
                            if len(B_pos) >= need_pairs:
                                for pair_comb in combinations(B_pos, need_pairs):
                                    Bset = tuple(sorted([y for p in pair_comb for y in (p, q - p)]))
                                    if check_cover_exact(Aset, Bset, Cmask, Dmask, m, q):
                                        found = (Aset, Bset, Cset, Dset)
                                        break
                            if found:
                                break
                        if found:
                            break
                    if found:
                        break
                if found:
                    break
            if found:
                break

        dt = (time.perf_counter() - t0) * 1000
        print(f"  checked_D={checked_D}, checked_CD={checked_CD}, checked_CDA={checked_CDA}, found={found}, time={dt:.2f}ms")
        return found

    dt = (time.perf_counter() - t0) * 1000
    print(f"  M5_act NOT full rank ({len(ns5_act)}), time={dt:.2f}ms")
    return "NEED_MORE"


if __name__ == "__main__":
    # First double-check 5x5 q=19 m=7 WITHOUT relying on M_4 (pure M1,M2,M3,M5 check!)
    for m19 in (7, 11):
        _, m5_19 = verify_null_constraint(19, 14, 14, 4, 4, m19, 5)
        m5_19_ab = [[row[0], row[1]] for row in m5_19]
        print(f"5x5 q=19 m={m19}: M5[:, A_c, B_c] nullspace dim = {len(gf_nullspace(m5_19_ab, 19))}")
    close_q17_via_M5("Exception #2", 12, 11, 5, 4, 11)
    close_q17_via_M5("Exception #3", 11, 9, 7, 5, 6)
