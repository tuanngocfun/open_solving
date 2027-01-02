import math, time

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

def p_trim(a):
    while a and a[-1] == 0: a.pop()
    return a

def p_add(a, b, p):
    n = max(len(a), len(b))
    return p_trim([((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % p for i in range(n)])

def p_sub(a, b, p):
    n = max(len(a), len(b))
    return p_trim([((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % p for i in range(n)])

def p_scale(a, s, p):
    s %= p
    if s == 0 or not a: return []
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
    a, b = p_trim(a[:]), p_trim(b[:])
    inv_lc = pow(b[-1], -1, p)
    q = [0] * max(0, len(a) - len(b) + 1)
    while len(a) >= len(b):
        sh = len(a) - len(b)
        cf = (a[-1] * inv_lc) % p
        q[sh] = cf
        for i, y in enumerate(b):
            a[sh + i] = (a[sh + i] - cf * y) % p
        p_trim(a)
    return p_trim(q), a

def p_gcd(a, b, p):
    a, b = p_trim(a[:]), p_trim(b[:])
    while b:
        _, r = p_divmod(a, b, p)
        a, b = b, r
    if a:
        a = p_scale(a, pow(a[-1], -1, p), p)
    return a

def hom_mul(w1, p1, w2, p2, p):
    if not p1 or not p2: return []
    prod = p_mul(p1, p2, p)
    return ([0] + prod) if ((w1 & 1) and (w2 & 1)) else prod

def inv3x3_mod(M, p):
    a,b,c = M[0]; d,e,f = M[1]; g,h,i = M[2]
    det = (a*(e*i - f*h) - b*(d*i - f*g) + c*(d*h - e*g)) % p
    if det == 0: return None, 0
    id_ = pow(det, -1, p)
    return [
        [(e*i-f*h)*id_%p, (c*h-b*i)*id_%p, (b*f-c*e)*id_%p],
        [(f*g-d*i)*id_%p, (a*i-c*g)*id_%p, (c*d-a*f)*id_%p],
        [(d*h-e*g)*id_%p, (b*g-a*h)*id_%p, (a*e-b*d)*id_%p],
    ], det

def run_mixed_c1(p, e, c, Ucache):
    cap = c + 1
    seqs = [[[] for _ in range(cap + 1)] for _ in range(4)]
    for k in range(4): seqs[k][0] = [1]
    for w in range(2, cap + 1):
        t2 = seqs[0][w-2][:]
        t3 = ([0] + seqs[0][w-3][:]) if (w >= 3 and seqs[0][w-3] and ((w-3)&1)) else (seqs[0][w-3][:] if w >= 3 else [])
        seqs[0][w] = p_add(t2, t3, p)

    # IMPORTANT: On w = 2..c, active = [1, 2, 3], solve on rows (0,1,2)
    # On w = c+1, active = [1], check rows s=1, 2!
    for w in range(2, cap + 1):
        rhs = {}
        for s in (0, 1, 2):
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
                        u = Ucache.get((c-l, c-h, s+i), 0)
                        if u == 0: continue
                        term = hom_mul(i+j+l, pijl, h, ph, p)
                        total = p_add(total, p_scale(term, u, p), p)
            rhs[s] = p_scale(total, -1, p)
        if w <= c:
            M = [[Ucache[(c,c,s)], Ucache[(c-w,c,s)], Ucache[(c,c-w,s)]] for s in (0,1,2)]
            invM, det = inv3x3_mod(M, p)
            if invM is None: return ("SINGULAR", w)
            for k in range(3):
                acc = []
                for idx_s, s in enumerate((0,1,2)):
                    acc = p_add(acc, p_scale(rhs[s], invM[k][idx_s], p), p)
                seqs[k+1][w] = acc
        else:
            bw = rhs[0]
            cons = []
            g = []
            for s in (1, 2):
                diff = p_sub(p_scale(bw, Ucache[(c,c,s)], p), rhs[s], p)
                while diff and diff[0] == 0: diff = diff[1:]
                if diff:
                    cons.append((s, len(diff)-1))
                    g = diff if not g else p_gcd(g, diff, p)
            if g == [1]:
                return ("EXCLUDED_MIXED", w, cons)
            return ("SURVIVES_MIXED", w, g)

roots = []
for c in range(20, 42):
    b = 2 * c - 1
    for p in range(b + 1, 10001):
        if not is_prime(p): continue
        e = (-pow(2, 3, p) * pow(3, b, p)) % p
        if e in (0, 1, p - 1): continue
        if U(c, c, 2, e, p) == 0:
            roots.append((c, b, p, pow(e, -1, p), e))

t0 = time.time()
print(f"Testing mixed branch (r = h3^2/h2^3) at w = c+1 for {len(roots)} large-c roots:")
excl_count = 0
for (c, b, p, m, e) in roots:
    cap = c + 1
    Ucache = {}
    for l in range(c + 1):
        for h in range(c + 1):
            for s in range(0, 3 + cap):
                if s <= 2*c - l - h:
                    Ucache[(c-l, c-h, s)] = U(c-l, c-h, s, e, p)
    res = run_mixed_c1(p, e, c, Ucache)
    print(f"  c={c:2d} p={p:4d} m={m:4d} e={e:4d}: {res}")
    if res[0] == "EXCLUDED_MIXED":
        excl_count += 1
print(f"Mixed excluded at w=c+1: {excl_count}/{len(roots)} | Elapsed: {time.time() - t0:.2f}s")
