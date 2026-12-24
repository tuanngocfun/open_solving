#!/usr/bin/env python3
"""Exact GF(q) verification of M_1..M_4 on:
  - Wave 38 q=11 counterexample (7,5,5,3), m=8 (verify 5x4 M_4 matrix explicitly).
  - Higher-q (q=13, 17, 19, 23) D=4 H=0, N=2q-2 instances with m>=2,
    checking how often M_1..M_4 alone certify no-cover (t^2=0 -> degenerate root).
Strictly exact integers / GF(q), zero bare asserts.
"""
import time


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


def gf_rank(mat, q):
    if not mat or not mat[0]:
        return 0
    rows, cols = len(mat), len(mat[0])
    A = [[x % q for x in r] for r in mat]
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
        r += 1
        if r == rows:
            break
    return r


def gf_nullspace(mat, q):
    """Return basis vectors of nullspace of mat over GF(q)."""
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
    free_cols = [c for c in range(cols) if c not in piv_cols]
    basis = []
    for fc in free_cols:
        vec = [0] * cols
        vec[fc] = 1
        for pr, pc in enumerate(piv_cols):
            vec[pc] = (-A[pr][fc]) % q
        basis.append(vec)
    return basis


def check_d4_m1_m4(q, a, b, c, d, m, verbose=False):
    nlist = [(1, 0, a), (0, 1, b), (1, 1, c), (1, m, d)]
    N = a + b + c + d
    if N != 2 * q - 2:
        return "bad_N"
    H = hom_poly_from_normals(nlist, q)
    if H[q - 1] % q != 0:
        return "H_nonzero"

    # M_1 reduced (S_0 = S_1 = 0 by translation)
    row1 = [(i, N - 1 - i) for i in range(max(0, N - q), min(q - 1, N - 1) + 1)]
    cols1 = []
    for idx in [2, 3]:
        n2 = list(nlist)
        ax, bx, kx = n2[idx]
        n2[idx] = (ax, bx, kx - 1)
        hm = hom_poly_from_normals(n2, q)
        cols1.append([(-hm[i]) % q for i, _ in row1])
    mat1 = [[cols1[cc][r] for cc in range(2)] for r in range(len(row1))]
    if gf_rank(mat1, q) < 2:
        return "M1_degenerate"

    # M_2: 3x4 for E_{2,0..3}
    row2 = [(i, N - 2 - i) for i in range(max(0, N - 2 - (q - 1)), min(q - 1, N - 2) + 1)]
    cols2 = []
    for idx in range(4):
        n2 = list(nlist)
        ax, bx, kx = n2[idx]
        n2[idx] = (ax, bx, kx - 2)
        hm = hom_poly_from_normals(n2, q)
        cols2.append([hm[i] % q for i, _ in row2])
    mat2 = [[cols2[cc][r] for cc in range(4)] for r in range(len(row2))]
    ns2 = gf_nullspace(mat2, q)
    if len(ns2) != 1:
        return f"M2_null_dim_{len(ns2)}"
    v = ns2[0]

    # M_3: 4x4 for E_{3,0..3} (0 col if mult < 3)
    row3 = [(i, N - 3 - i) for i in range(max(0, N - 3 - (q - 1)), min(q - 1, N - 3) + 1)]
    cols3 = []
    for idx in range(4):
        if nlist[idx][2] >= 3:
            n2 = list(nlist)
            ax, bx, kx = n2[idx]
            n2[idx] = (ax, bx, kx - 3)
            hm = hom_poly_from_normals(n2, q)
            cols3.append([(-hm[i]) % q for i, _ in row3])
        else:
            cols3.append([0] * len(row3))
    mat3 = [[cols3[cc][r] for cc in range(4)] for r in range(len(row3))]
    rk3 = gf_rank(mat3, q)
    if rk3 < sum(1 for x in nlist if x[2] >= 3):
        return f"M3_not_full_{rk3}"

    # M_4: 5 eqs for (E_{4,d} with mult>=4) + t^2 cross term
    row4 = [(i, N - 4 - i) for i in range(max(0, N - 4 - (q - 1)), min(q - 1, N - 4) + 1)]
    e4_idxs = [idx for idx in range(4) if nlist[idx][2] >= 4]
    cols4 = []
    for idx in e4_idxs:
        n2 = list(nlist)
        ax, bx, kx = n2[idx]
        n2[idx] = (ax, bx, kx - 4)
        hm = hom_poly_from_normals(n2, q)
        cols4.append([hm[i] % q for i, _ in row4])
    cross = [0] * len(row4)
    for i in range(4):
        for j in range(i + 1, 4):
            w = (v[i] * v[j]) % q
            if w == 0:
                continue
            n2 = list(nlist)
            ax, bx, kx = n2[i]
            n2[i] = (ax, bx, kx - 2)
            ax2, bx2, kx2 = n2[j]
            n2[j] = (ax2, bx2, kx2 - 2)
            hm = hom_poly_from_normals(n2, q)
            for r_idx, (ex, _ey) in enumerate(row4):
                cross[r_idx] = (cross[r_idx] + w * hm[ex]) % q
    rk_without_t = gf_rank([[cols4[cc][r] for cc in range(len(e4_idxs))] for r in range(len(row4))], q)
    cols4.append(cross)
    mat4 = [[cols4[cc][r] for cc in range(len(cols4))] for r in range(len(row4))]
    rk_with_t = gf_rank(mat4, q)

    if verbose:
        print(f"  q={q} ({a},{b},{c},{d}) m={m}: M2 null v={v}, M3 rk={rk3}/4")
        print(f"  M4 rows={row4}, e4_idxs={e4_idxs}, cols=[E4..., t^2]:")
        for r_idx, row in enumerate(mat4):
            print(f"    {row4[r_idx]}: {row}")
        print(f"  M4 rk_without_t={rk_without_t}, rk_with_t={rk_with_t} => t^2=0 forced: {rk_with_t > rk_without_t}")

    # Double-check: if t = 0 and S_d = E_{3,d} = 0 and any mult == 3 with v[d] != 0 -> f_d(z) = z^3 IMPOSSIBLE!
    # Also if d == 3 and v[3] != 0 -> triple root z=0!
    if rk_with_t > rk_without_t:
        for idx in range(4):
            if nlist[idx][2] == 3 and v[idx] != 0:
                return "CERTIFIED_NOCOVER_M4_TRIPLE_ROOT"
            if nlist[idx][2] == 2 and v[idx] != 0:
                return "CERTIFIED_NOCOVER_M4_DOUBLE_ROOT"
        return "CERTIFIED_t_EQ_0_CHECK_M5"
    return "UNDECIDED_AT_M4"


def main():
    print("=== Exact Verification of Wave 38 q=11 Counterexample ===")
    t0 = time.perf_counter()
    res = check_d4_m1_m4(11, 7, 5, 5, 3, 8, verbose=True)
    dt = (time.perf_counter() - t0) * 1000
    print(f"  RESULT: {res} in {dt:.3f} ms")

    print("\n=== Benchmark on Genuine D=4 H=0, N=2q-2 Histograms for q in {11, 13, 17, 19, 23} ===")
    for q in [11, 13, 17, 19, 23]:
        N = 2 * q - 2
        tested = 0
        counts = {}
        t0 = time.perf_counter()
        # Sample real H=0 cases with d=3, a>=b>=c>=3, m in 2..q-1
        for m in range(2, q):
            for a in range(q - 1, max(3, N // 3), -1):
                for b in range(min(a, q - 1), 3, -1):
                    c = N - a - b - 3
                    if c < 3 or c > b:
                        continue
                    nlist = [(1, 0, a), (0, 1, b), (1, 1, c), (1, m, 3)]
                    H = hom_poly_from_normals(nlist, q)
                    if H[q - 1] % q == 0:
                        r = check_d4_m1_m4(q, a, b, c, 3, m, verbose=False)
                        counts[r] = counts.get(r, 0) + 1
                        tested += 1
                        if tested >= 30:
                            break
                if tested >= 30:
                    break
            if tested >= 30:
                break
        dt = (time.perf_counter() - t0) * 1000
        print(f"  q={q} (N={N}, d=3): tested={tested} H=0 cases in {dt:.2f}ms | outcomes={counts}")


if __name__ == "__main__":
    main()
