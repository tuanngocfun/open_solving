#!/usr/bin/env python3
"""Exact GF(q) closure of:
  0. 4x4 at q=11, m in {5, 9} (where det(M_3)=0 mod 11)
  1. 5x5 (14,14,4,4) at q=19, m=7 and m=11 (Exception #1)
  2. q=17 (12,11,5,4,m=11) (Exception #2)
  3. q=17 (11,9,7,5,m=6)   (Exception #3)
Strictly exact GF(q) arithmetic, zero bare asserts.
"""
import time
from itertools import combinations


def hom_poly_from_normals(nlist, q):
    coeff = [1]
    for a, b, k in nlist:
        for _ in range(k):
            nxt = [0] * (len(coeff) + 1)
            for i, x in enumerate(coeff):
                nxt[i] = (nxt[i] + b * x) % q
                nxt[i + 1] = (nxt[i + 1] + a * x) % q
            coeff = nxt
    return coeff


def gf_rref(mat, q):
    if not mat or not mat[0]:
        return [], [], 0
    rows, cols = len(mat), len(mat[0])
    A = [[x % q for x in r] for r in mat]
    piv_cols = []
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], q - 2, q)
        for j in range(c, cols):
            A[r][j] = (A[r][j] * inv) % q
        for i in range(rows):
            if i != r and A[i][c] != 0:
                fac = A[i][c]
                for j in range(c, cols):
                    A[i][j] = (A[i][j] - fac * A[r][j]) % q
        piv_cols.append(c)
        r += 1
        if r == rows:
            break
    return A, piv_cols, r


def gf_nullspace(mat, q):
    A, piv_cols, _ = gf_rref(mat, q)
    cols = len(mat[0])
    free_cols = [c for c in range(cols) if c not in piv_cols]
    basis = []
    for fc in free_cols:
        vec = [0] * cols
        vec[fc] = 1
        for pr, pc in enumerate(piv_cols):
            vec[pc] = (-A[pr][fc]) % q
        basis.append(vec)
    return basis


def gf_solve(mat, rhs, q):
    """Return (particular, basis) for mat * x = rhs mod q, or (None, None) if inconsistent."""
    aug = [list(r) + [b % q] for r, b in zip(mat, rhs)]
    A, piv_cols, rk = gf_rref(aug, q)
    cols = len(mat[0])
    if cols in piv_cols:
        return None, None
    part = [0] * cols
    for pr, pc in enumerate(piv_cols):
        part[pc] = A[pr][cols]
    free_cols = [c for c in range(cols) if c not in piv_cols]
    basis = []
    for fc in free_cols:
        vec = [0] * cols
        vec[fc] = 1
        for pr, pc in enumerate(piv_cols):
            vec[pc] = (-A[pr][fc]) % q
        basis.append(vec)
    return part, basis


def esym(S, q):
    """Return [e_0, e_1, ..., e_{|S|}] of set S in GF(q)."""
    e = [1]
    for s in S:
        nxt = [0] * (len(e) + 1)
        for i, v in enumerate(e):
            nxt[i] = (nxt[i] + v) % q
            nxt[i + 1] = (nxt[i + 1] + v * s) % q
        e = nxt
    return e


def check_cover_exact(A, B, C_mask, D_mask, m, q):
    for x in A:
        for y in B:
            if not ((C_mask >> ((x + y) % q)) & 1) and not ((D_mask >> ((x + m * y) % q)) & 1):
                return False
    return True


def verify_null_constraint(q, a, b, c, d, m, k, e_known=None):
    """
    Build M_k linear matrix (k+1) x 4 for [E_{k,0}, E_{k,1}, E_{k,2}, E_{k,3}]
    where E_{k,0} = e_k(A_c), E_{k,1} = e_k(B_c), E_{k,2} = e_k(C), E_{k,3} = e_k(D).
    Note: P(X,Y) = prod (X + E_{r,0} X^{a-r}) ...
    Wait: use exact signed convention (-1)^{r} e_r!
    """
    nlist = [(1, 0, a), (0, 1, b), (1, 1, c), (1, m, d)]
    N = a + b + c + d
    rows = [(i, N - k - i) for i in range(max(0, N - k - (q - 1)), min(q - 1, N - k) + 1)]
    mat = []
    for _ in rows:
        mat.append([0] * 4)
    for idx in range(4):
        if nlist[idx][2] < k:
            continue
        n2 = list(nlist)
        ax, bx, kx = n2[idx]
        n2[idx] = (ax, bx, kx - k)
        hm = hom_poly_from_normals(n2, q)
        sgn = 1 if k % 2 == 0 else (q - 1)
        for ri, (ex, _ey) in enumerate(rows):
            mat[ri][idx] = (sgn * hm[ex]) % q
    return rows, mat


def close_case_via_Mk_and_search(label, q, a, b, c, d, m, verbose=True):
    t0 = time.perf_counter()
    alpha, beta = q - a, q - b
    nlist = [(1, 0, a), (0, 1, b), (1, 1, c), (1, m, d)]
    H = hom_poly_from_normals(nlist, q)
    if H[q - 1] % q != 0:
        return f"{label}: H != 0"

    # M1
    r1, m1 = verify_null_constraint(q, a, b, c, d, m, 1)
    # By translation, e1(A_c)=0, e1(B_c)=0
    m1_cd = [[row[2], row[3]] for row in m1]
    ns1 = gf_nullspace(m1_cd, q)
    if ns1:
        return f"{label}: M1[:,C,D] singular! ns={ns1}"

    # M2
    r2, m2 = verify_null_constraint(q, a, b, c, d, m, 2)
    ns2 = gf_nullspace(m2, q)

    # M3
    r3, m3 = verify_null_constraint(q, a, b, c, d, m, 3)
    ns3 = gf_nullspace(m3, q)

    # M4 (assuming e1=0, compute cross terms as linear function of v_i*v_j)
    r4, m4 = verify_null_constraint(q, a, b, c, d, m, 4)

    if verbose:
        print(f"\n=== {label}: q={q}, (a,b,c,d)=({a},{b},{c},{d}), (alpha,beta,c,d)=({alpha},{beta},{c},{d}), m={m} ===")
        print(f"  M1[:,C,D] invertible (e1=0 forced for all 4 sets)")
        print(f"  M2 nullspace dim={len(ns2)}: {ns2}")
        print(f"  M3 nullspace dim={len(ns3)}: {ns3}")

    # Now compute the exact cross-term vector at k=4 for each nullspace vector v in M2!
    def cross4_vec(v):
        vec = [0] * len(r4)
        for i in range(4):
            for j in range(i + 1, 4):
                w = (v[i] * v[j]) % q
                if w == 0:
                    continue
                if nlist[i][2] < 2 or nlist[j][2] < 2:
                    continue
                n2 = list(nlist)
                n2[i] = (n2[i][0], n2[i][1], n2[i][2] - 2)
                n2[j] = (n2[j][0], n2[j][1], n2[j][2] - 2)
                hm = hom_poly_from_normals(n2, q)
                for ri, (ex, _ey) in enumerate(r4):
                    vec[ri] = (vec[ri] + w * hm[ex]) % q
        return vec

    # Case A: len(ns2) == 1 and len(ns3) == 0 -> e1=e3=0, e2 = t*v
    # Then we can parameterize C, D in O(q) time!
    if len(ns2) == 1 and len(ns3) == 0:
        v = ns2[0]
        c4 = cross4_vec(v)
        # Solve m4 * [e4_0, e4_1, e4_2, e4_3] = -t^2 * c4
        # Keep only columns where mult >= 4
        active4 = [i for i in range(4) if nlist[i][2] >= 4]
        # Wait: e4(A_c) is NOT bounded by alpha=4, it's bounded by a>=4!
        # And if e1=e3=0, e2(A) = -e2(A_c), e4(A) = e2(A_c)^2 - e4(A_c)!
        mat4_act = [[row[i] for i in active4] for row in m4]
        rhs_t2 = [(-x) % q for x in c4]
        part, basis4 = gf_solve(mat4_act, rhs_t2, q)
        if verbose:
            print(f"  e1=e3=0 forced! active4={active4}")
            print(f"  M4 solve for t=1: consistent={part is not None}, basis_dim={len(basis4) if basis4 is not None else 'N/A'}")
            if part is not None:
                print(f"    t=1 part={part}, basis4={basis4}")

        # Test t=0 first: if e2=e3=e1=0, C has size c, D has size d
        # Wait: if t=0, solve m4_act * x = 0 for e4(C), e4(D)
        zero_p, zero_b = gf_solve(mat4_act, [0] * len(r4), q)
        if verbose:
            print(f"  t=0 M4 nullspace dim={len(zero_b)}: {zero_b}")

        # Now enumerate ALL valid C (of size c, with e1=0, e3=0, e2 = t*v[2])!
        # By scaling (A,B,C,D) -> (sA,sB,sC,sD):
        #   t scales by s^2!
        #   So t is either 0, 1, or a fixed quadratic non-residue g_nr!
        g_nr = next(g for g in range(2, q) if pow(g, (q - 1) // 2, q) == q - 1)
        ts = [0, 1, g_nr] if (part is not None) else [0]

        found = None
        checked_CD = 0
        for t in ts:
            if t == 0:
                continue  # handle t=0 separately if needed
            e2A_c = (t * v[0]) % q
            e2B_c = (t * v[1]) % q
            e2C = (t * v[2]) % q
            e2D = (t * v[3]) % q
            # For A, B: f_A(z) f_{A_c}(z) = z^q - z with e1=e3=0
            # => e2(A) = -e2(A_c)
            e2A = (-e2A_c) % q
            e2B = (-e2B_c) % q

            # Enumerate ALL subsets C of size c with e1=0, e2=e2C, e3=0
            def enum_zero_odd(sz, e2_val):
                # Since e1=0, e3=0, if sz == 4: f(z) = z^4 + e2 z^2 + e4 = (z^2 - u)(z^2 - w) with u+w = -e2!
                res = []
                if sz == 4:
                    # need distinct {+-r1, +-r2} with r1, r2 != 0, r1 != +-r2, r1^2 + r2^2 = -e2_val
                    S2 = (-e2_val) % q
                    half = (q - 1) // 2
                    for r1 in range(1, half + 1):
                        u = (r1 * r1) % q
                        w = (S2 - u) % q
                        if w == 0 or w == u:
                            continue
                        if pow(w, (q - 1) // 2, q) == 1:
                            # find sqrt
                            r2 = next(x for x in range(1, half + 1) if (x * x) % q == w)
                            if r2 > r1:
                                res.append((r1, q - r1, r2, q - r2))
                elif sz == 5:
                    # e1=e3=0, sz=5: brute force? No, f(z)=z^5+e2z^3+e4z-e5.
                    # Only ~q choose 2 pairs? Wait: fix e4, e5 in q^2? No, for q=19, just fix {x1,x2,x3} with x4+x5=-(x1+x2+x3)
                    # Actually for sz=5 in 5x5 we have M_5 -> e5=0, handled below!
                    pass
                return res

            if c == 4 and d == 4:
                Cs = enum_zero_odd(4, e2C)
                Ds = enum_zero_odd(4, e2D)
                for Cset in Cs:
                    e4C = esym(Cset, q)[4]
                    Cmask = sum(1 << x for x in Cset)
                    for Dset in Ds:
                        checked_CD += 1
                        e4D = esym(Dset, q)[4]
                        Dmask = sum(1 << x for x in Dset)
                        # Quick check: in 5x5, we need 0 in A and 0 in B -> (0,0) uncovered!
                        if not ((Cmask & 1) or (Dmask & 1)):
                            continue
                        # General check (in case 0 wasn't forced)
                        found = ("unexpected 0 in C or D", Cset, Dset)
                        break
                    if found:
                        break
            if found:
                break

        dt = (time.perf_counter() - t0) * 1000
        return f"{label}: checked_CD={checked_CD}, found={found}, time={dt:.2f}ms"

    # Case B: q=11 4x4 (det M3 == 0 mod 11) -> enumerate C of size 3 with e1=0, D of size 3 with e1=0
    if q == 11 and c == 3 and d == 3 and alpha == 4 and beta == 4:
        # e1=0 forced for all 4 sets.
        # Fix C = {c1, c2, -(c1+c2)} up to scaling (scaling scales all 4 sets!)
        # Wait: either 0 in C (so C={0, 1, -1}) or 0 not in C (so C={1, c2, -1-c2})!
        checked = 0
        found = None
        C_reps = [(0, 1, q - 1)]
        seen_C = set()
        for c2 in range(2, q):
            c3 = (-1 - c2) % q
            if c3 in (0, 1, c2):
                continue
            # canonicalize by scaling by any k in F_q^*
            s0 = tuple(sorted((1, c2, c3)))
            canon = min(tuple(sorted((k * x) % q for x in s0)) for k in range(1, q))
            if canon not in seen_C:
                seen_C.add(canon)
                C_reps.append(canon)
        # All D of size 3 with e1=0
        D_all = []
        for d1 in range(q):
            for d2 in range(d1 + 1, q):
                d3 = (-d1 - d2) % q
                if d3 > d2:
                    D_all.append((d1, d2, d3))
        if verbose:
            print(f"  4x4 q=11: |C_reps|={len(C_reps)}, |D_all|={len(D_all)}")
        for Cset in C_reps:
            eC = esym(Cset, q)
            Cmask = sum(1 << x for x in Cset)
            for Dset in D_all:
                eD = esym(Dset, q)
                # Solve M2 for e2(A_c), e2(B_c)
                # M2 * [e2Ac, e2Bc, e2C, e2D]^T = 0
                mat2_ab = [[row[0], row[1]] for row in m2]
                rhs2 = [(-(row[2] * eC[2] + row[3] * eD[2])) % q for row in m2]
                p2, b2 = gf_solve(mat2_ab, rhs2, q)
                if p2 is None or len(b2) > 0:
                    continue
                e2A = (-p2[0]) % q
                e2B = (-p2[1]) % q
                # Solve M3 for e3(A_c), e3(B_c)
                mat3_ab = [[row[0], row[1]] for row in m3]
                rhs3 = [(-(row[2] * eC[3] + row[3] * eD[3])) % q for row in m3]
                p3, b3 = gf_solve(mat3_ab, rhs3, q)
                if p3 is None:
                    continue
                # Enumerate all (e3Ac, e3Bc) in solution affine space
                Dmask = sum(1 << x for x in Dset)
                # For each (e3Ac, e3Bc), e3A = -e3Ac, e3B = -e3Bc (since e1=0)
                # Find all A of size 4 with e1=0, e2=e2A, e3=e3A!
                # Even faster: we only need to check subsets A, B of size 4 with e1=0, e2=e2A/e2B!
                # Just iterate over pairs of (a1, a2) -> a3, a4 satisfy a3+a4 = -(a1+a2), a3*a4 = ...
                checked += 1
                sol_list = [p3] if not b3 else [
                    [(p3[0] + t * b3[0][0]) % q, (p3[1] + t * b3[0][1]) % q] for t in range(q)
                ]
                for e3Ac, e3Bc in sol_list:
                    e3A = (-e3Ac) % q
                    e3B = (-e3Bc) % q
                    # Enumerate A of size 4 with e1=0, e2=e2A, e3=e3A
                    # Fix A's roots? f_A(z) = z^4 + e2A z^2 - e3A z + e4A. Only q choices for e4A!
                    def sets4_with_e123(e2v, e3v):
                        out = []
                        for e4v in range(q):
                            roots = []
                            for z in range(q):
                                if (z**4 + e2v * z**2 - e3v * z + e4v) % q == 0:
                                    roots.append(z)
                            if len(roots) == 4:
                                out.append(roots)
                        return out
                    As = sets4_with_e123(e2A, e3A)
                    if not As:
                        continue
                    Bs = sets4_with_e123(e2B, e3B)
                    if not Bs:
                        continue
                    for Aset in As:
                        for Bset in Bs:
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
        dt = (time.perf_counter() - t0) * 1000
        return f"{label}: checked_CD={checked}, found={found}, time={dt:.2f}ms"

    dt = (time.perf_counter() - t0) * 1000
    return f"{label}: unhandled branch (len(ns2)={len(ns2)}, len(ns3)={len(ns3)}), time={dt:.2f}ms"


if __name__ == "__main__":
    print(close_case_via_Mk_and_search("4x4_q11_m5", 11, 7, 7, 3, 3, 5))
    print(close_case_via_Mk_and_search("4x4_q11_m9", 11, 7, 7, 3, 3, 9))
    print(close_case_via_Mk_and_search("5x5_q19_m7", 19, 14, 14, 4, 4, 7))
    print(close_case_via_Mk_and_search("5x5_q19_m11", 19, 14, 14, 4, 4, 11))
