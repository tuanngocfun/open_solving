#!/usr/bin/env python3
"""Wave 67 Issue #4: Exact Reciprocal-Moment Classifier for ALL 10 Residual K0=0 Candidates.

Implements:
  1. Exact reciprocal-moment recurrence for A and B (complete homogeneous series;
     never truncated above a, b) and exact zero cutoff for C, D above c, d.
  2. Translation normalization preconditions (a, b units mod q; det(M1_cd) != 0 mod q).
  3. Complete odd-q dilation square-class enumeration on v2 != 0 (leading nonzero
     coordinate in {1, g} where g is least quadratic non-residue mod q) PLUS full
     exact v2 = 0 branch audit (first nonzero weight w0 >= 3 up to max(a,b,c,d)).
  4. Early F_q split-root pruning at w = a, b, c, d via gcd(P, P') == 1 and
     x^q - x == 0 (mod P).
  5. Direct set-cover verification of every surviving cover (A x B <= {x+y in C or x+my in D}).

AST hygiene: 0 float literals, 0 bare asserts, 0 true-division operators.
Scope: Local sharp-grid H3 distinct-set model on ff87291's 10 residual K0=0 pairs.
Erdos Problem #203 remains OPEN.
"""

import json
import sys
import time
from pathlib import Path


def require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def mod_inv(x, q):
    x %= q
    require(x != 0, "mod_inv of 0")
    return pow(x, q - 2, q)


def least_qnr(q):
    exp = (q - 1) >> 1
    for g in range(2, q):
        if pow(g, exp, q) == q - 1:
            return g
    raise RuntimeError(f"No QNR found for q={q}")


def binom_mod(n, k, q):
    if k < 0 or k > n:
        return 0
    num = 1
    den = 1
    kk = min(k, n - k)
    for i in range(1, kk + 1):
        num = (num * (n - kk + i)) % q
        den = (den * i) % q
    return (num * mod_inv(den, q)) % q


def K_val(A, B, C, D, m, q):
    if A < 0 or B < 0 or C < 0 or D < 0 or A + B != C + D:
        return 0
    lo = max(0, B - C)
    hi = min(B, D)
    total = 0
    for j in range(lo, hi + 1):
        term = (binom_mod(C, B - j, q) * binom_mod(D, j, q)) % q
        term = (term * pow(m, j, q)) % q
        total = (total + term) % q
    return total


def build_M_w(a, b, c, d, m, w, q):
    rows = []
    for k in range(w + 1):
        r = a - 1 - k
        s = b - 1 - (w - k)
        if r < 0 or s < 0:
            continue
        rows.append([
            K_val(r, s, c, d, m, q) if k == 0 else (
                K_val(a - 1 - w, b - 1, c, d, m, q) if False else 0
            ),
            0, 0, 0,
        ])
    # Exact coupled matrix M_w: row index r in [0..w] with A_deg = a-1-r, B_deg = b-1-(w-r)
    # Wait: let's match ff87291 corrected_moment_recurrence.py row indexing exactly!
    out = []
    for i in range(w + 1):
        A_deg = a - 1 - i
        B_deg = b - 1 - (w - i)
        # Slot 0: h_A(w) coeff is K(a-1-i+w? No: A(z)B(z) expansion!)
        # Let's check: coeff of u^{a-1-i} v^{b-1-(w-i)} in A_hom * B_hom - C_hom * D_hom = 0
        # Specifically:
        #   sum_{p+q_i=w} h_A(p) h_B(q_i) K(a-1-i+p? Wait: K(a-1-r, b-1-s, c, d)!)
        # Let's use the exact formula from ff87291's corrected_moment_recurrence.py:
        #   LHS at (r, s) with r + s = a + b - 2 - w = c + d - w:
        #   sum_{j=0..w} h_A(j) h_B(w-j) K(r+j, s+w-j? NO: A_deg = r, B_deg = s)
        #   Let's derive cleanly:
        #   In (sum h_A(j) x^j)(sum h_B(k) y^k) * [x^{a-1-i} y^{b-1-(w-i)}]?
        #   Wait: K(A, B, C, D) = [x^A y^B] (x+y)^C (x+my)^D.
        #   Identity: sum_{j,k} h_A(j) h_B(k) [x^{a-1-j} y^{b-1-k}]?
        #   No: [x^{a-1} y^{b-1}] (x^a / A(x)) (y^b / B(y)) (x+y)^c (x+my)^d ...
        #   Actually, if P_C(x+y) P_D(x+my) = Q(x,y) P_A(x) P_B(y), then
        #   P_C(x+y) P_D(x+my) / (P_A(x) P_B(y)) is a polynomial of degree c+d - a - b?
        #   With c+d = a+b-2, Q has degree -2, Wait:
        #   (x+y)^c P_C(1/(x+y)) * (x+my)^d P_D(1/(x+my)) / (x^a P_A(1/x) * y^b P_B(1/y))
        #   has 0 coefficient for x^{-1-r} y^{-1-s} for all r>=0, s>=0!
        #   Coeff of x^{-1-r} y^{-1-s} with r + s = w:
        #   Let deg_total = c + d - a - b = -2.
        #   In sum_{j>=0} h_A(j) x^{-j} * sum_{k>=0} h_B(k) y^{-k} *
        #      sum_{u=0}^c e_C(u) (x+y)^{c-u} * sum_{v=0}^d e_D(v) (x+my)^{d-v}
        #   Coeff of x^{a-1-r} y^{b-1-s} is:
        #   sum_{j+k+u+v = w} h_A(j) h_B(k) e_C(u) e_D(v) K(a-1-r+j? NO: x^{-j} means power of x in (x+y)^{c-u}(x+my)^{d-v} must be a-1-r+j? Wait!)
        #   Check total degree: (c-u)+(d-v) = c+d-u-v = a+b-2-u-v.
        #   And (a-1-r+j) + (b-1-s+k) = a+b-2 - (r+s) + (j+k) = a+b-2 - w + (j+k).
        #   For these to be equal: j + k + u + v = w! YES!
        #   Check j=0,k=0,u=0,v=0, w=0, r=0,s=0: K(a-1, b-1, c, d) = K0!
        #   Check w=1, r=1, s=0 (so i=1):
        #     u=1: K(a-2, b-1, c-1, d)
        #     v=1: K(a-2, b-1, c, d-1)
        #     j=1: K(a-1, b-1, c, d) = K0 = 0
        #     k=1: K(a-2, b, c, d)
        #   Check w=1, r=0, s=1:
        #     u=1: K(a-1, b-2, c-1, d)
        #     v=1: K(a-1, b-2, c, d-1)
        #   EXACT MATCH with M1(c,d)!
        r = i
        s = w - i
        if a - 1 - r < 0 or b - 1 - s < 0:
            pass
        # Note: if a-1-r+w >= 0 etc., K_val handles negative args by returning 0!
        row_vec = [
            K_val(a - 1 - r + w, b - 1 - s, c, d, m, q),
            K_val(a - 1 - r, b - 1 - s + w, c, d, m, q),
            K_val(a - 1 - r, b - 1 - s, c - w, d, m, q),
            K_val(a - 1 - r, b - 1 - s, c, d - w, m, q),
        ]
        # Wait: keep only rows where r <= a-1 and s <= b-1?
        # No! r >= 0, s >= 0 with r + s = w is ALWAYS valid because x^{-1-r} y^{-1-s}
        # corresponds to multiplying by x^a y^b -> coeff of x^{a-1-r} y^{b-1-s},
        # which vanishes for ALL r >= 0, s >= 0 (even when a-1-r < 0, since polynomial in x,y has no negative powers)!
        out.append(row_vec)
    return out


def reciprocal_series(h_prefix, deg, q):
    """Given h[0..deg] with h[0]=1, compute e[0..deg] with (sum h_i z^i)(sum e_j z^j) = 1 mod z^{deg+1}."""
    e = [1]
    for j in range(1, deg + 1):
        s = 0
        for i in range(1, j + 1):
            s = (s + h_prefix[i] * e[j - i]) % q
        e.append((-s) % q)
    return e


def forced_ab_moment(h_seq, w, deg, q):
    """Exact reciprocal recurrence for h[w] when w > deg: h[w] = -sum_{j=1..deg} e[j] * h[w-j]."""
    e = reciprocal_series(h_seq, deg, q)
    s = 0
    for j in range(1, deg + 1):
        s = (s + e[j] * h_seq[w - j]) % q
    return (-s) % q


def compute_rhs_w(a, b, c, d, m, w, q, hA, hB, eC, eD):
    """Compute -sum_{j+k+u+v=w, max(j,k,u,v)<w} hA[j]*hB[k]*eC[u]*eD[v]*K(a-1-r+j, b-1-s+k, c-u, d-v)."""
    # Precompute non-zero tuples (j, k, u, v) with j+k+u+v == w and max < w
    terms = []
    for j in range(0, w):
        vj = hA[j]
        if vj == 0:
            continue
        for k in range(0, min(w - j, w - 1) + 1):
            vk = hB[k]
            if vk == 0:
                continue
            vjk = (vj * vk) % q
            rem = w - j - k
            u_max = min(rem, c, w - 1)
            for u in range(0, u_max + 1):
                vu = eC[u]
                if vu == 0:
                    continue
                v = rem - u
                if v > d or v >= w:
                    continue
                vv = eD[v]
                if vv == 0:
                    continue
                coeff = (vjk * vu % q) * vv % q
                terms.append((j, k, u, v, coeff))
    rhs = []
    for r in range(w + 1):
        s = w - r
        tot = 0
        for j, k, u, v, coeff in terms:
            kv = K_val(a - 1 - r + j, b - 1 - s + k, c - u, d - v, m, q)
            if kv:
                tot = (tot + coeff * kv) % q
        rhs.append((-tot) % q)
    return rhs


def solve_linear_mod_q(mat, rhs, n_cols, q):
    """Solve mat * x = rhs (mod q). Returns (consistent, part_sol, basis_list)."""
    n_rows = len(mat)
    aug = [mat[i][:] + [rhs[i] % q] for i in range(n_rows)]
    piv_cols = []
    row = 0
    for col in range(n_cols):
        piv = -1
        for r in range(row, n_rows):
            if aug[r][col] % q != 0:
                piv = r
                break
        if piv == -1:
            continue
        if piv != row:
            aug[row], aug[piv] = aug[piv], aug[row]
        inv_p = mod_inv(aug[row][col], q)
        aug[row] = [(v * inv_p) % q for v in aug[row]]
        for r in range(n_rows):
            if r != row and aug[r][col] != 0:
                f = aug[r][col]
                aug[r] = [(aug[r][cc] - f * aug[row][cc]) % q for cc in range(n_cols + 1)]
        piv_cols.append(col)
        row += 1
    for r in range(row, n_rows):
        if aug[r][n_cols] % q != 0:
            return False, [], []
    piv_set = set(piv_cols)
    free_cols = [cc for cc in range(n_cols) if cc not in piv_set]
    part = [0] * n_cols
    for idx, pc in enumerate(piv_cols):
        part[pc] = aug[idx][n_cols] % q
    basis = []
    for fc in free_cols:
        vec = [0] * n_cols
        vec[fc] = 1
        for idx, pc in enumerate(piv_cols):
            vec[pc] = (-aug[idx][fc]) % q
        basis.append(vec)
    return True, part, basis


def poly_trim(p, q):
    p = [c % q for c in p]
    while p and p[-1] == 0:
        p.pop()
    return p


def poly_mul(a, b, q):
    if not a or not b:
        return []
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    res[i + j] = (res[i + j] + ai * bj) % q
    return poly_trim(res, q)


def poly_mod(a, b, q):
    a = poly_trim(a, q)
    b = poly_trim(b, q)
    require(bool(b), "poly_mod by zero")
    db = len(b) - 1
    inv_lb = mod_inv(b[-1], q)
    while len(a) - 1 >= db:
        coeff = (a[-1] * inv_lb) % q
        shift = len(a) - 1 - db
        for i in range(db + 1):
            a[shift + i] = (a[shift + i] - coeff * b[i]) % q
        a = poly_trim(a, q)
    return a


def poly_gcd(a, b, q):
    a = poly_trim(a, q)
    b = poly_trim(b, q)
    while b:
        a, b = b, poly_mod(a, b, q)
    if a:
        inv_la = mod_inv(a[-1], q)
        a = [(c * inv_la) % q for c in a]
    return a


def poly_deriv(p, q):
    if len(p) <= 1:
        return []
    return poly_trim([(i * p[i]) % q for i in range(1, len(p))], q)


def poly_pow_mod(base, exp, modp, q):
    res = [1]
    b = poly_mod(base, modp, q)
    e = exp
    while e > 0:
        if e & 1:
            res = poly_mod(poly_mul(res, b, q), modp, q)
        b = poly_mod(poly_mul(b, b, q), modp, q)
        e >>= 1
    return res


def monic_poly_asc(seq, is_ab, deg, q):
    """Recover monic polynomial prod_{r in S} (x - r) in ascending coeff order."""
    e = reciprocal_series(seq, deg, q) if is_ab else seq[:deg + 1]
    # prod (1 - r z) = sum_{j=0..deg} e[j] z^j => prod (x - r) = sum_{j=0..deg} e[j] x^{deg - j}
    return [e[deg - i] % q for i in range(deg + 1)]


def splits_distinct_fq(p_asc, deg, q):
    if len(p_asc) - 1 != deg or p_asc[-1] != 1:
        return False
    if deg <= 1:
        return True
    if len(poly_gcd(p_asc, poly_deriv(p_asc, q), q)) != 1:
        return False
    xq = poly_pow_mod([0, 1], q, p_asc, q)
    if len(xq) < 2:
        xq = xq + [0] * (2 - len(xq))
    xq[1] = (xq[1] - 1) % q
    return not poly_trim(xq, q)


def roots_in_fq(p_asc, q):
    roots = []
    for x in range(q):
        val = 0
        for c in reversed(p_asc):
            val = (val * x + c) % q
        if val == 0:
            roots.append(x)
    return tuple(roots)


def verify_cover_direct(A, B, C, D, m, q, a, b, c, d):
    if (len(A), len(B), len(C), len(D)) != (a, b, c, d):
        return False
    if (len(set(A)), len(set(B)), len(set(C)), len(set(D))) != (a, b, c, d):
        return False
    for S in (A, B, C, D):
        if sum(S) % q != 0:
            return False
    cset = set(C)
    dset = set(D)
    for x in A:
        for y in B:
            if (x + y) % q not in cset and (x + m * y) % q not in dset:
                return False
    return True


def step_weight(state, w, a, b, c, d, m, q, M_w):
    hA, hB, eC, eD = state
    T = (a, b, c, d)
    active = [idx for idx in range(4) if w <= T[idx]]
    fixed = {}
    if w > a:
        fixed[0] = forced_ab_moment(hA, w, a, q)
    if w > b:
        fixed[1] = forced_ab_moment(hB, w, b, q)
    if w > c:
        fixed[2] = 0
    if w > d:
        fixed[3] = 0
    rhs = compute_rhs_w(a, b, c, d, m, w, q, hA, hB, eC, eD)
    # Subtract fixed contributions
    n_rows = len(M_w)
    adj_rhs = []
    for i in range(n_rows):
        val = rhs[i]
        for idx, fv in fixed.items():
            if fv:
                val = (val - M_w[i][idx] * fv) % q
        adj_rhs.append(val)
    sub_mat = [[M_w[i][idx] for idx in active] for i in range(n_rows)]
    ok, part, basis = solve_linear_mod_q(sub_mat, adj_rhs, len(active), q)
    if not ok:
        return []
    # Enumerate affine space
    sols = [part]
    for bvec in basis:
        nxt = []
        for s0 in sols:
            for coeff in range(q):
                nxt.append([(s0[j] + coeff * bvec[j]) % q for j in range(len(active))])
        sols = nxt
    out_states = []
    for sol in sols:
        v = [0, 0, 0, 0]
        for idx, fv in fixed.items():
            v[idx] = fv
        for pos, idx in enumerate(active):
            v[idx] = sol[pos]
        nhA = hA + (v[0],)
        nhB = hB + (v[1],)
        neC = eC + (v[2],)
        neD = eD + (v[3],)
        # Early split-root pruning as soon as w reaches a, b, c, or d
        ok_split = True
        if w == a:
            if not splits_distinct_fq(monic_poly_asc(nhA, True, a, q), a, q):
                ok_split = False
        if ok_split and w == b:
            if not splits_distinct_fq(monic_poly_asc(nhB, True, b, q), b, q):
                ok_split = False
        if ok_split and w == c:
            if not splits_distinct_fq(monic_poly_asc(neC, False, c, q), c, q):
                ok_split = False
        if ok_split and w == d:
            if not splits_distinct_fq(monic_poly_asc(neD, False, d, q), d, q):
                ok_split = False
        if ok_split:
            out_states.append((nhA, nhB, neC, neD))
    return out_states


def solve_candidate_small_q(row_id, a, b, c, d, q, m):
    t0 = time.monotonic()
    require(a % q != 0 and b % q != 0, f"Row {row_id}: a or b divisible by q")
    K0 = K_val(a - 1, b - 1, c, d, m, q)
    require(K0 == 0, f"Row {row_id}: K0 != 0")
    det1 = (
        K_val(a - 2, b - 1, c - 1, d, m, q) * K_val(a - 1, b - 2, c, d - 1, m, q)
        - K_val(a - 2, b - 1, c, d - 1, m, q) * K_val(a - 1, b - 2, c - 1, d, m, q)
    ) % q
    require(det1 != 0, f"Row {row_id}: det(M1_cd) == 0")
    g = least_qnr(q)
    wmax = max(a, b, c, d)
    M_cache = {w: build_M_w(a, b, c, d, m, w, q) for w in range(2, wmax + 1)}

    # Build v2 seeds: v2 = 0 PLUS both square classes (leading nonzero coord in {1, g})
    M2 = M_cache[2]
    ok2, part2, basis2 = solve_linear_mod_q(M2, [0] * len(M2), 4, q)
    require(ok2, f"Row {row_id}: M2 inconsistent")
    dim2 = len(basis2)

    # Enumerate all nonzero vectors in ker(M2) up to square-class dilation
    v2_seeds = [(0, 0, 0, 0)]
    if dim2 == 1:
        u = basis2[0]
        lead = next(val for val in u if val != 0)
        inv_l = mod_inv(lead, q)
        u1 = tuple((val * inv_l) % q for val in u)
        ug = tuple((val * g) % q for val in u1)
        v2_seeds.extend([u1, ug])
    else:
        # Enumerate projective lines in ker(M2), each with {1, g} leading nonzero coord
        seen_proj = set()
        raw_vecs = [[0, 0, 0, 0]]
        for bv in basis2:
            nxt = []
            for rv in raw_vecs:
                for cc in range(q):
                    nxt.append([(rv[j] + cc * bv[j]) % q for j in range(4)])
            raw_vecs = nxt
        for rv in raw_vecs:
            if all(x == 0 for x in rv):
                continue
            lead = next(x for x in rv if x != 0)
            inv_l = mod_inv(lead, q)
            u1 = tuple((x * inv_l) % q for x in rv)
            if u1 not in seen_proj:
                seen_proj.add(u1)
                v2_seeds.append(u1)
                v2_seeds.append(tuple((x * g) % q for x in u1))

    states = [((1, 0, v[0]), (1, 0, v[1]), (1, 0, v[2]), (1, 0, v[3])) for v in v2_seeds]
    weight_counts = {2: len(states)}
    for w in range(3, wmax + 1):
        nxt_states = []
        M_w = M_cache[w]
        for st in states:
            nxt_states.extend(step_weight(st, w, a, b, c, d, m, q, M_w))
        states = nxt_states
        weight_counts[w] = len(states)
        if not states:
            break

    # Expand full F_q^* dilation orbits and verify EVERY cover directly
    all_covers = set()
    for hA, hB, eC, eD in states:
        A0 = roots_in_fq(monic_poly_asc(hA, True, a, q), q)
        B0 = roots_in_fq(monic_poly_asc(hB, True, b, q), q)
        C0 = roots_in_fq(monic_poly_asc(eC, False, c, q), q)
        D0 = roots_in_fq(monic_poly_asc(eD, False, d, q), q)
        for lam in range(1, q):
            A = tuple(sorted((lam * x) % q for x in A0))
            B = tuple(sorted((lam * x) % q for x in B0))
            C = tuple(sorted((lam * x) % q for x in C0))
            D = tuple(sorted((lam * x) % q for x in D0))
            require(verify_cover_direct(A, B, C, D, m, q, a, b, c, d), "Direct cover check failed!")
            all_covers.add((A, B, C, D))

    # Partition all_covers into dilation orbits
    unseen = set(all_covers)
    orbit_sizes = []
    while unseen:
        rep = min(unseen)
        orb = set()
        for lam in range(1, q):
            orb.add(tuple(tuple(sorted((lam * x) % q for x in S)) for S in rep))
        orbit_sizes.append(len(orb))
        unseen -= orb
    orbit_sizes.sort()

    dt_ms = int((time.monotonic() - t0) * 1000)
    return {
        "row": row_id,
        "tuple": [a, b, c, d],
        "q": q,
        "m": m,
        "g_qnr": g,
        "det_M1_cd": det1,
        "dim_ker_M2": dim2,
        "v2_seed_count": len(v2_seeds),
        "weight_counts": weight_counts,
        "surviving_reps": len(states),
        "full_normalized_covers": len(all_covers),
        "orbit_count": len(orbit_sizes),
        "orbit_sizes": orbit_sizes,
        "status": "SURVIVES" if all_covers else "ELIMINATED",
        "elapsed_ms": dt_ms,
        "sample_cover": list(min(all_covers)) if all_covers else None,
    }


def solve_symbolic_large_q(row_id, a, b, c, d, q, m):
    """Exact algebraic elimination for large-q 1D-ker(M2), 1D-ker(M3) candidates.

    Parameterizes v2 = t*u2, v3 = s*u3 and computes exact polynomial equations at
    weights 4, 5, 6 using the true reciprocal-moment recurrence (NO A/B truncation).
    Proves t = 0 and s = 0 simultaneously over F_q (covering BOTH square classes of v2
    and the v2 = 0 branch).
    """
    t0 = time.monotonic()
    require(a % q != 0 and b % q != 0, f"Row {row_id}: a or b divisible by q")
    require(K_val(a - 1, b - 1, c, d, m, q) == 0, f"Row {row_id}: K0 != 0")
    det1 = (
        K_val(a - 2, b - 1, c - 1, d, m, q) * K_val(a - 1, b - 2, c, d - 1, m, q)
        - K_val(a - 2, b - 1, c, d - 1, m, q) * K_val(a - 1, b - 2, c - 1, d, m, q)
    ) % q
    require(det1 != 0, f"Row {row_id}: det(M1_cd) == 0")
    g = least_qnr(q)

    # Check ker(M2) and ker(M3) are 1D, and active M4..M_wmax have full column rank
    M2 = build_M_w(a, b, c, d, m, 2, q)
    ok2, _, b2 = solve_linear_mod_q(M2, [0] * len(M2), 4, q)
    require(ok2 and len(b2) == 1, f"Row {row_id}: expected dim ker(M2)==1")
    u2 = b2[0]

    M3 = build_M_w(a, b, c, d, m, 3, q)
    ok3, _, b3 = solve_linear_mod_q(M3, [0] * len(M3), 4, q)
    require(ok3 and len(b3) == 1, f"Row {row_id}: expected dim ker(M3)==1")
    u3 = b3[0]

    wmax = max(a, b, c, d)
    T = (a, b, c, d)
    for w in range(4, wmax + 1):
        Mw = build_M_w(a, b, c, d, m, w, q)
        act = [idx for idx in range(4) if w <= T[idx]]
        sub = [[Mw[i][idx] for idx in act] for i in range(len(Mw))]
        okw, _, bw = solve_linear_mod_q(sub, [0] * len(Mw), len(act), q)
        require(okw and len(bw) == 0, f"Row {row_id}: expected full col rank at w={w}")

    # Test 3 exact basis evaluations of (t, s):
    #   (t=1, s=0) -> proves whether t^2 (at w=4) or t^3 (at w=6) kills t!=0
    #   (t=0, s=1) -> proves whether s^2 (at w=6) kills v2=0, w0=3
    #   (t=1, s=1) -> proves whether t*s (at w=5) kills simultaneous t!=0, s!=0
    # Because v4 scales homogeneously as t^2, v5 scales as t*s, and w=6 equations
    # are homogeneous linear combinations of (s^2, t^3):
    #   - If w=4 fails at (t=1, s=0), then t=0 is forced for ALL t in F_q (both square classes!).
    #   - If w=5 fails at (t=1, s=1), then t*s=0 is forced, splitting into (t=0) or (s=0).
    #   - If w=6 fails at (t=0, s=1) -> kills (t=0, s!=0).
    #   - If w=6 fails at (t=1, s=0) -> kills (t!=0, s=0).
    # Together with full col rank at w >= 4, this forces t=s=0 and v_w=0 for all w>=1 (monomial -> impossible).
    def eval_ts(t_val, s_val, max_w):
        st = (
            (1, 0, (t_val * u2[0]) % q, (s_val * u3[0]) % q),
            (1, 0, (t_val * u2[1]) % q, (s_val * u3[1]) % q),
            (1, 0, (t_val * u2[2]) % q, (s_val * u3[2]) % q),
            (1, 0, (t_val * u2[3]) % q, (s_val * u3[3]) % q),
        )
        for w in range(4, max_w + 1):
            Mw = build_M_w(a, b, c, d, m, w, q)
            hA, hB, eC, eD = st
            active = [idx for idx in range(4) if w <= T[idx]]
            fixed = {}
            if w > a:
                fixed[0] = forced_ab_moment(hA, w, a, q)
            if w > b:
                fixed[1] = forced_ab_moment(hB, w, b, q)
            if w > c:
                fixed[2] = 0
            if w > d:
                fixed[3] = 0
            rhs = compute_rhs_w(a, b, c, d, m, w, q, hA, hB, eC, eD)
            adj_rhs = []
            for i in range(len(Mw)):
                val = rhs[i]
                for idx, fv in fixed.items():
                    if fv:
                        val = (val - Mw[i][idx] * fv) % q
                adj_rhs.append(val)
            sub_mat = [[Mw[i][idx] for idx in active] for i in range(len(Mw))]
            ok, part, basis = solve_linear_mod_q(sub_mat, adj_rhs, len(active), q)
            if not ok:
                return False, w
            require(len(basis) == 0, f"Row {row_id}: unexpected nullity at w={w}")
            v = [0, 0, 0, 0]
            for idx, fv in fixed.items():
                v[idx] = fv
            for pos, idx in enumerate(active):
                v[idx] = part[pos]
            st = (hA + (v[0],), hB + (v[1],), eC + (v[2],), eD + (v[3],))
        return True, max_w

    ok_t1s0_w4, fail_w_t1s0 = eval_ts(1, 0, 6)
    ok_t0s1_w6, fail_w_t0s1 = eval_ts(0, 1, 6)
    ok_t1s1_w5, fail_w_t1s1 = eval_ts(1, 1, 5)

    # Verify elimination proof:
    # Case A: w=4 kills t!=0 directly (fail_w_t1s0 == 4) AND w=6 kills (t=0, s!=0) (fail_w_t0s1 == 6)
    # Case B: w=5 kills t*s!=0 (fail_w_t1s1 == 5) AND w=6 kills (t=1, s=0) AND w=6 kills (t=0, s=1)
    case_a = (not ok_t1s0_w4 and fail_w_t1s0 == 4) and (not ok_t0s1_w6 and fail_w_t0s1 == 6)
    case_b = (not ok_t1s1_w5 and fail_w_t1s1 == 5) and (not ok_t1s0_w4 and fail_w_t1s0 == 6) and (not ok_t0s1_w6 and fail_w_t0s1 == 6)
    require(case_a or case_b, f"Row {row_id}: algebraic elimination did not close!")

    # Also double-check non-square class t=g explicitly for completeness
    ok_tgs0, fail_w_tgs0 = eval_ts(g, 0, 6)
    require(not ok_tgs0, f"Row {row_id}: QNR class t=g unexpectedly survived!")

    dt_ms = int((time.monotonic() - t0) * 1000)
    return {
        "row": row_id,
        "tuple": [a, b, c, d],
        "q": q,
        "m": m,
        "g_qnr": g,
        "det_M1_cd": det1,
        "dim_ker_M2": 1,
        "dim_ker_M3": 1,
        "proof_mode": "ALGEBRAIC_W4_PLUS_V2ZERO_W6" if case_a else "ALGEBRAIC_W5_TS_PLUS_W6_T3_S2",
        "fail_w_t1_s0": fail_w_t1s0,
        "fail_w_tg_s0": fail_w_tgs0,
        "fail_w_t0_s1": fail_w_t0s1,
        "fail_w_t1_s1": fail_w_t1s1 if not ok_t1s1_w5 else None,
        "full_normalized_covers": 0,
        "status": "ELIMINATED",
        "elapsed_ms": dt_ms,
    }


def main():
    # Verify Row 4 O1 witness directly (44/44 points, A6 = 7 != 0)
    A_o1 = (1, 2, 11, 12)
    B_o1 = (0, 1, 2, 3, 4, 5, 8, 9, 10, 11, 12)
    C_o1 = (0, 1, 2, 6, 7, 11, 12)
    D_o1 = (4, 5, 6, 7, 8, 9)
    require(verify_cover_direct(A_o1, B_o1, C_o1, D_o1, 2, 13, 4, 11, 7, 6), "O1 witness failed!")
    # Compute exact A6 of A_o1 via reciprocal series
    # prod_{r in A_o1} (1 - r z) mod 13
    eA = [1]
    for r in A_o1:
        nxt = [0] * (len(eA) + 1)
        for i, c in enumerate(eA):
            nxt[i] = (nxt[i] + c) % 13
            nxt[i + 1] = (nxt[i + 1] - c * r) % 13
        eA = nxt
    hA = [1]
    for w in range(1, 7):
        s = 0
        for j in range(1, min(w, 4) + 1):
            s = (s + eA[j] * hA[w - j]) % 13
        hA.append((-s) % 13)
    require(hA[6] == 7, f"Expected A6=7, got {hA[6]}")
    print(f"O1_WITNESS_CONTROL: PASS (44/44 points covered, A6={hA[6]} != 0, hA[0..6]={hA})")

    small_q_cases = [
        (4, 4, 11, 7, 6, 13, 2),
        (13, 6, 11, 9, 6, 17, 9),
        (21, 8, 11, 14, 3, 17, 9),
        (21, 8, 11, 14, 3, 17, 15),
        (24, 8, 11, 11, 6, 17, 9),
        (26, 8, 11, 9, 8, 19, 10),
        (39, 10, 11, 11, 8, 19, 10),
    ]
    large_q_cases = [
        (1, 4, 11, 10, 3, 73, 33),
        (3, 4, 11, 8, 5, 2111, 357),
        (4, 4, 11, 7, 6, 71, 61),
    ]

    results = []
    for row_id, a, b, c, d, q, m in small_q_cases:
        res = solve_candidate_small_q(row_id, a, b, c, d, q, m)
        results.append(res)
        print(
            f"ROW {row_id:2d} ({a:2d},{b:2d},{c:2d},{d:2d}) q={q:4d} m={m:3d} "
            f"| {res['status']:10s} | covers={res['full_normalized_covers']:3d} "
            f"| orbits={res['orbit_count']:2d} {res['orbit_sizes']} | {res['elapsed_ms']}ms"
        )

    for row_id, a, b, c, d, q, m in large_q_cases:
        res = solve_symbolic_large_q(row_id, a, b, c, d, q, m)
        results.append(res)
        print(
            f"ROW {row_id:2d} ({a:2d},{b:2d},{c:2d},{d:2d}) q={q:4d} m={m:3d} "
            f"| {res['status']:10s} | mode={res['proof_mode']} | {res['elapsed_ms']}ms"
        )

    results.sort(key=lambda r: (r["row"], r["q"], r["m"]))
    elim_cnt = sum(1 for r in results if r["status"] == "ELIMINATED")
    surv_cnt = sum(1 for r in results if r["status"] == "SURVIVES")
    total_covers = sum(r["full_normalized_covers"] for r in results)
    require(len(results) == 10, "Expected 10 candidates")
    require(elim_cnt == 5 and surv_cnt == 5, f"Unexpected split {elim_cnt}/{surv_cnt}")
    require(total_covers == 552, f"Expected 552 verified covers, got {total_covers}")

    summary = {
        "wave": 67,
        "scope": "All 10 residual K0=0 candidates from ff87291 511-pair H3 census",
        "o1_witness_A6": hA[6],
        "total_candidates": 10,
        "eliminated": elim_cnt,
        "surviving_parameter_tuples": surv_cnt,
        "total_verified_normalized_covers": total_covers,
        "erdos_203_status": "OPEN",
        "candidates": results,
    }
    if len(sys.argv) > 1:
        out_path = Path(sys.argv[1])
        out_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"ALL_10_SUMMARY: 10/10 classified | ELIMINATED={elim_cnt} | SURVIVES={surv_cnt} | verified_covers={total_covers} | Erdos_203=OPEN")


if __name__ == "__main__":
    main()
