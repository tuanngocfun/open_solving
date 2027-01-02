import math

def is_prime(n):
    if n < 2: return False
    if n % 2 == 0: return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0: return False
        d += 2
    return True

def U(c, d, s, e, p):
    if c < 0 or d < 0 or s < 0 or s > c + d:
        return 0
    total = 0
    lo = max(0, s - c)
    hi = min(s, d)
    for j in range(lo, hi + 1):
        total = (total + math.comb(c, s - j) * math.comb(d, j) * pow(e, j, p)) % p
    return total

# Polynomial in r = h3^2 / h2^3 represented as list of coeffs [c0, c1, ..., cd] mod p
def p_trim(a):
    while a and a[-1] == 0:
        a.pop()
    return a

def p_add(a, b, p):
    n = max(len(a), len(b))
    res = [((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % p for i in range(n)]
    return p_trim(res)

def p_sub(a, b, p):
    n = max(len(a), len(b))
    res = [((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % p for i in range(n)]
    return p_trim(res)

def p_scale(a, s, p):
    s %= p
    if s == 0: return []
    return p_trim([(x * s) % p for x in a])

def p_mul(a, b, p):
    if not a or not b: return []
    res = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x == 0: continue
        for j, y in enumerate(b):
            res[i + j] = (res[i + j] + x * y) % p
    return p_trim(res)

def p_divmod(a, b, p):
    a = p_trim(a[:])
    b = p_trim(b[:])
    if not b: raise ZeroDivisionError
    db = len(b) - 1
    inv_lc = pow(b[-1], -1, p)
    q = [0] * max(0, len(a) - db)
    while len(a) >= len(b):
        shift = len(a) - len(b)
        coef = (a[-1] * inv_lc) % p
        q[shift] = coef
        for i, y in enumerate(b):
            a[shift + i] = (a[shift + i] - coef * y) % p
        p_trim(a)
    return p_trim(q), a

def p_gcd(a, b, p):
    a = p_trim(a[:])
    b = p_trim(b[:])
    while b:
        _, r = p_divmod(a, b, p)
        a, b = b, r
    if a:
        inv_lc = pow(a[-1], -1, p)
        a = p_scale(a, inv_lc, p)
    return a

def p_eval(a, x, p):
    val = 0
    for c in reversed(a):
        val = (val * x + c) % p
    return val

# Weighted-homogeneous polynomial of weight w in (h2, h3):
#   Write w = 2*a + 3*b with a, b >= 0.
#   Any such pair has (a, b) = (a0 - 3*k, b0 + 2*k) where b0 = w % 2 (0 if even, 1 if odd),
#   and a0 = (w - 3*b0) // 2.
#   So a weighted-homogeneous poly of weight w is h2^{a0} * h3^{b0} * P(r) where r = h3^2 / h2^3!
#   When multiplying weight w1 (a0_1, b0_1, P1) by weight w2 (a0_2, b0_2, P2):
#     - if b0_1 + b0_2 < 2: product has a0 = a0_1+a0_2, b0 = b0_1+b0_2, P = P1 * P2
#     - if b0_1 == 1 and b0_2 == 1: h3^2 = r * h2^3, so a0 = a0_1+a0_2+3, b0 = 0, P = r * P1 * P2!
def hom_mul(w1, p1, w2, p2, p):
    if not p1 or not p2: return []
    prod = p_mul(p1, p2, p)
    if (w1 & 1) and (w2 & 1):
        return [0] + prod  # multiply by r
    return prod

def inv3x3_mod(M, p):
    a,b,c = M[0]
    d,e,f = M[1]
    g,h,i = M[2]
    det = (a*(e*i - f*h) - b*(d*i - f*g) + c*(d*h - e*g)) % p
    if det == 0:
        return None, 0
    inv_d = pow(det, -1, p)
    adj = [
        [(e*i - f*h)*inv_d % p, (c*h - b*i)*inv_d % p, (b*f - c*e)*inv_d % p],
        [(f*g - d*i)*inv_d % p, (a*i - c*g)*inv_d % p, (c*d - a*f)*inv_d % p],
        [(d*h - e*g)*inv_d % p, (b*g - a*h)*inv_d % p, (a*e - b*d)*inv_d % p],
    ]
    return adj, det

def run_mixed_symbolic(p, e, c, cap):
    """Exact symbolic tracking of mixed branch h2!=0, h3!=0 in r = h3^2 / h2^3 mod p."""
    # seqs[k][w] is a polynomial in r (representing h2^{a0} * h3^{b0} * P(r))
    seqs = [[[] for _ in range(cap + 1)] for _ in range(4)]
    for k in range(4):
        seqs[k][0] = [1]  # weight 0: a0=0, b0=0, P(r)=1
    # seqs[0] satisfies A_w = h2*A_{w-2} + h3*A_{w-3}
    for w in range(2, cap + 1):
        term2 = seqs[0][w - 2][:] if w >= 2 else []
        term3 = []
        if w >= 3 and seqs[0][w - 3]:
            if (w - 3) & 1:  # odd * h3 -> h3^2 = r * h2^3
                term3 = [0] + seqs[0][w - 3][:]
            else:
                term3 = seqs[0][w - 3][:]
        seqs[0][w] = p_add(term2, term3, p)

    constraints = []  # list of (w, s, P(r))
    g_common = []     # gcd of all constraint polys over F_p (stripped of r=0)

    def add_constraint(w, s, poly):
        nonlocal g_common
        poly = p_trim(poly)
        if not poly:
            return False
        # In mixed branch, h2 != 0 and h3 != 0, so r = h3^2/h2^3 != 0 -> strip powers of r!
        while poly and poly[0] == 0:
            poly = poly[1:]
        if not poly:
            return False
        constraints.append((w, s, poly))
        if not g_common:
            g_common = poly
        else:
            g_common = p_gcd(g_common, poly, p)
        return True

    for w in range(2, cap + 1):
        rows = list(range(2 - w, 3))
        active = [1] + ([2, 3] if w <= c else [])
        rhs = {}
        for s in rows:
            total = []
            for i in range(w + 1):
                pi = seqs[0][i]
                if not pi: continue
                for j in range(w + 1 - i):
                    if j == w: continue
                    pj = seqs[1][j]
                    if not pj: continue
                    pij = hom_mul(i, pi, j, pj, p)
                    for l in range(w + 1 - i - j):
                        if l == w: continue
                        pl = seqs[2][l]
                        if not pl: continue
                        pijl = hom_mul(i + j, pij, l, pl, p)
                        h = w - i - j - l
                        if h == w: continue
                        ph = seqs[3][h]
                        if not ph: continue
                        u = U(c - l, c - h, s + i, e, p)
                        if u == 0: continue
                        term = hom_mul(i + j + l, pijl, h, ph, p)
                        total = p_add(total, p_scale(term, u, p), p)
            rhs[s] = p_scale(total, -1, p)

        if len(active) == 3:
            # Solve 3x3 on rows s = 0, 1, 2
            M = [[U(c, c, s, e, p), U(c - w, c, s, e, p), U(c, c - w, s, e, p)] for s in (0, 1, 2)]
            invM, det = inv3x3_mod(M, p)
            if invM is None:
                return ("SINGULAR_3x3", w, None, None)
            sol = []
            for k in range(3):
                acc = []
                for idx_s, s in enumerate((0, 1, 2)):
                    acc = p_add(acc, p_scale(rhs[s], invM[k][idx_s], p), p)
                sol.append(acc)
            seqs[1][w], seqs[2][w], seqs[3][w] = sol
            # Check extra rows s < 0
            for s in rows:
                if s in (0, 1, 2): continue
                lhs = p_add(
                    p_add(p_scale(sol[0], U(c, c, s, e, p), p),
                          p_scale(sol[1], U(c - w, c, s, e, p), p), p),
                    p_scale(sol[2], U(c, c - w, s, e, p), p), p)
                diff = p_sub(lhs, rhs[s], p)
                if diff:
                    add_constraint(w, s, diff)
        else:
            # active == [1], row s=0 has U(c, c, 0, e, p) = 1
            bw = rhs[0]
            seqs[1][w] = bw
            for s in rows:
                if s == 0: continue
                lhs = p_scale(bw, U(c, c, s, e, p), p)
                diff = p_sub(lhs, rhs[s], p)
                if diff:
                    add_constraint(w, s, diff)

        if g_common == [1]:
            return ("EXCLUDED_MIXED", w, constraints, g_common)

    if g_common and len(g_common) > 1:
        # Check if g_common has any roots in F_p^*
        fp_roots = [r for r in range(1, p) if p_eval(g_common, r, p) == 0]
        return ("CONSTRAINED_MIXED", cap, g_common, fp_roots)
    return ("SURVIVES_MIXED", cap, g_common, None)

roots = []
for c in range(4, 42):
    b = 2 * c - 1
    for p in range(b + 1, 10001):
        if not is_prime(p): continue
        e = (-pow(2, 3, p) * pow(3, b, p)) % p
        if e in (0, 1, p - 1): continue
        if U(c, c, 2, e, p) == 0:
            roots.append((c, b, p, pow(e, -1, p), e))

print("=== MIXED-BRANCH EXACT POLYNOMIAL-IN-(r=h3^2/h2^3) SCAN ===")
for (c, b, p, m, e) in roots:
    if c > 13:
        continue
    cap = min(2 * c, c + 5)
    res = run_mixed_symbolic(p, e, c, cap)
    status = res[0]
    if status == "EXCLUDED_MIXED":
        _, w, cons, _ = res
        print(f"  c={c:2d} p={p:4d} m={m:4d} e={e:4d}: **EXCLUDED_MIXED at w={w}** ({len(cons)} poly constraints, gcd=1)")
        for (cw, cs, cp) in cons[:4]:
            print(f"      w={cw}, s={cs}: deg={len(cp)-1}, P(r)={cp}")
    elif status == "CONSTRAINED_MIXED":
        _, _, gc, fproots = res
        print(f"  c={c:2d} p={p:4d} m={m:4d} e={e:4d}: CONSTRAINED_MIXED (cap={cap}): deg={len(gc)-1}, gcd(r)={gc}, F_p^* roots={fproots}")
    else:
        print(f"  c={c:2d} p={p:4d} m={m:4d} e={e:4d}: {status} (cap={cap})")
