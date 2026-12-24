import itertools


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def elem_sym(S, q):
    """Return [e_0, e_1, ..., e_k] mod q for prod_{s in S} (T - s) = sum (-1)^j e_j T^{k-j}."""
    poly = [1]
    for s in S:
        nxt = [0] * (len(poly) + 1)
        for i, c in enumerate(poly):
            nxt[i] = (nxt[i] + c) % q
            nxt[i + 1] = (nxt[i + 1] - c * s) % q
        poly = nxt
    # Convert coefficients of T^{k-j} to e_j = (-1)^j * poly[j]
    return [((-1) ** j * poly[j]) % q for j in range(len(poly))]


def poly_mul_2d(p1, p2, q):
    res = {}
    for (i1, j1), c1 in p1.items():
        for (i2, j2), c2 in p2.items():
            k = (i1 + i2, j1 + j2)
            res[k] = (res.get(k, 0) + c1 * c2) % q
    return {k: v for k, v in res.items() if v != 0}


def poly_pow_2d(base, exp, q):
    res = {(0, 0): 1}
    b = dict(base)
    e = exp
    while e > 0:
        if e & 1:
            res = poly_mul_2d(res, b, q)
        b = poly_mul_2d(b, b, q)
        e >>= 1
    return res


def mat_det_mod(M, q):
    n = len(M)
    A = [[x % q for x in row] for row in M]
    det = 1
    for i in range(n):
        piv = None
        for r in range(i, n):
            if A[r][i] % q != 0:
                piv = r
                break
        if piv is None:
            return 0
        if piv != i:
            A[i], A[piv] = A[piv], A[i]
            det = (-det) % q
        det = (det * A[i][i]) % q
        inv = pow(A[i][i], q - 2, q)
        for r in range(i + 1, n):
            fac = (A[r][i] * inv) % q
            for c in range(i, n):
                A[r][c] = (A[r][c] - fac * A[i][c]) % q
    return det


def verify_q11_unique_tuple():
    q = 11
    m = 8
    # Verify [X^3 Y^5] (X+Y)^5 (X+8Y)^3 === 0 (mod 11)
    L1 = {(1, 0): 1, (0, 1): 1}
    L2 = {(1, 0): 1, (0, 1): m}
    H_red = poly_mul_2d(poly_pow_2d(L1, 5, q), poly_pow_2d(L2, 3, q), q)
    check(H_red.get((3, 5), 0) == 0, "Central coeff not 0 mod 11")

    # Verify M_1 (deg 7: targets (2,5), (3,4) wrt e1C, e1D)
    G_c = poly_mul_2d(poly_pow_2d(L1, 4, q), poly_pow_2d(L2, 3, q), q)
    G_d = poly_mul_2d(poly_pow_2d(L1, 5, q), poly_pow_2d(L2, 2, q), q)
    M1 = [
        [(-G_c.get((2, 5), 0)) % q, (-G_d.get((2, 5), 0)) % q],
        [(-G_c.get((3, 4), 0)) % q, (-G_d.get((3, 4), 0)) % q],
    ]
    d1 = mat_det_mod(M1, q)
    check(d1 != 0, f"M1 singular: det={d1}")

    # Verify unique t=1 tuple A, B, C, D with e1 = e3 = 0 and (e2A, e2B, e2C, e2D) = (3, 1, 4, 8)
    A_list = [S for S in itertools.combinations(range(q), 4) if (e := elem_sym(S, q))[1] == 0 and e[3] == 0 and e[2] == 3]
    B_list = [S for S in itertools.combinations(range(q), 6) if (e := elem_sym(S, q))[1] == 0 and e[3] == 0 and e[2] == 1]
    C_list = [S for S in itertools.combinations(range(q), 5) if (e := elem_sym(S, q))[1] == 0 and e[3] == 0 and e[2] == 4]
    D_list = [S for S in itertools.combinations(range(q), 3) if (e := elem_sym(S, q))[1] == 0 and e[3] == 0 and e[2] == 8]
    check(A_list == [(4, 5, 6, 7)], f"A_list={A_list}")
    check(B_list == [(1, 2, 4, 7, 9, 10)], f"B_list={B_list}")
    check(C_list == [(0, 2, 5, 6, 9)], f"C_list={C_list}")
    check(D_list == [(0, 5, 6)], f"D_list={D_list}")

    A, B, C, D = set(A_list[0]), set(B_list[0]), set(C_list[0]), set(D_list[0])
    uncovered = [(x, y) for x in sorted(A) for y in sorted(B) if (x + y) % q not in C and (x + m * y) % q not in D]
    check(len(uncovered) == 8, f"Expected 8 uncovered points, got {len(uncovered)}")
    print(f"q=11 (7,5,5,3,m=8): det(M1)={d1} mod 11, unique t=1 tuple verified, {len(uncovered)}/24 uncovered: {uncovered}")


def verify_infinite_3x3_family():
    primes = [11, 13, 23, 37, 47, 59, 61, 71, 73, 83, 97]
    for q in primes:
        roots = [m for m in range(q) if (m * m + 4 * m + 1) % q == 0]
        check(len(roots) == 2, f"Expected 2 roots for q={q}, got {roots}")
        for m in roots:
            check(m not in (0, 1, q - 1), f"Degenerate root m={m} mod {q}")
            M1 = [
                [(-(m * m + 2 * m)) % q, (-(2 * m + 1)) % q],
                [(-(2 * m + 1)) % q, (-(m + 2)) % q],
            ]
            d1 = mat_det_mod(M1, q)
            expected = (-3 * m * (m - 1)) % q
            check(d1 == expected and d1 != 0, f"q={q}, m={m}: det={d1} != {expected}")
    print(f"Infinite 3x3 H-blind no-cover family verified across all {len(primes)} primes q in [11..97] with q === +-1 (mod 12).")


def verify_4x4_m_minus_1_covers():
    for q in (11, 13, 17, 19):
        u = 2
        A = {1, q - 1, u, q - u}
        B = set(A)
        C = {0, (u - 1) % q, (1 - u) % q}
        D = set(C)
        check(len(A) == 4 and len(C) == 3, f"Bad sizes at q={q}")
        unc = [(x, y) for x in A for y in B if (x + y) % q not in C and (x - y) % q not in D]
        check(len(unc) == 0, f"q={q}: uncovered {unc}")
    print("4x4 m=-1 explicit infinite cover family verified (16/16 covered for q=11,13,17,19).")


def main():
    verify_q11_unique_tuple()
    verify_infinite_3x3_family()
    verify_4x4_m_minus_1_covers()
    print("PASS: verify_w39_beyond_h_nullstellensatz.py")


if __name__ == "__main__":
    main()
