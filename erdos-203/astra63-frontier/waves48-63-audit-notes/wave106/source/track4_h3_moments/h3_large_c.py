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

def run_pure_fast(p, e, c, h2, h3, cap, Ucache):
    seqs = [[0]*(cap+1) for _ in range(4)]
    for k in range(4): seqs[k][0] = 1
    for w in range(2, cap + 1):
        seqs[0][w] = (h2 * seqs[0][w-2] + h3 * (seqs[0][w-3] if w >= 3 else 0)) % p
    for w in range(2, cap + 1):
        active_3 = (w <= c)
        # Only need rows s in {0, 1, 2} to solve, then check s in {1, 2} (for active=[1]) or s < 0
        rhs = {}
        rows = (0, 1, 2)
        for s in rows:
            total = 0
            for i in range(w + 1):
                ai = seqs[0][i]
                if ai == 0: continue
                for j in range(w + 1 - i):
                    if j == w: continue
                    bj = seqs[1][j]
                    if bj == 0: continue
                    ab = ai * bj % p
                    for l in range(w + 1 - i - j):
                        if l == w: continue
                        cl = seqs[2][l]
                        if cl == 0: continue
                        h = w - i - j - l
                        if h == w: continue
                        dh = seqs[3][h]
                        if dh == 0: continue
                        u = Ucache.get((c-l, c-h, s+i), 0)
                        if u == 0: continue
                        total = (total + ab * cl % p * dh % p * u) % p
            rhs[s] = (-total) % p
        if active_3:
            M = [[Ucache[(c,c,s)], Ucache[(c-w,c,s)], Ucache[(c,c-w,s)]] for s in (0, 1, 2)]
            invM, det = inv3x3_mod(M, p)
            if invM is None: return ("SINGULAR", w)
            for k in range(3):
                seqs[k+1][w] = sum(invM[k][idx]*rhs[s] for idx, s in enumerate((0,1,2))) % p
        else:
            # active = [1], U(c,c,0) = 1
            bw = rhs[0]
            seqs[1][w] = bw
            mism = []
            for s in (1, 2):
                rem = (Ucache[(c,c,s)] * bw - rhs[s]) % p
                if rem != 0: mism.append((s, rem))
            if mism:
                return ("INCONSISTENT", w, bw, mism)
    return ("SURVIVES", cap)

# Test c >= 20 roots (15 roots) for pure_h2 and pure_h3 up to c + 3!
roots = []
for c in range(20, 42):
    b = 2 * c - 1
    for p in range(b + 1, 10001):
        if not is_prime(p): continue
        e = (-pow(2, 3, p) * pow(3, b, p)) % p
        if e in (0, 1, p - 1): continue
        if U(c, c, 2, e, p) == 0:
            roots.append((c, b, p, pow(e, -1, p), e))

print(f"Testing {len(roots)} large-c roots (c in [20, 39]) up to cap = c + 3 (pure branches):")
t0 = time.time()
for (c, b, p, m, e) in roots:
    cap = c + 3
    Ucache = {}
    for l in range(c + 1):
        for h in range(c + 1):
            for s in range(0, 3 + cap):
                if s <= 2*c - l - h:
                    Ucache[(c-l, c-h, s)] = U(c-l, c-h, s, e, p)
    r2 = run_pure_fast(p, e, c, 1, 0, cap, Ucache)
    r3 = run_pure_fast(p, e, c, 0, 1, cap, Ucache)
    print(f"  c={c:2d} p={p:4d} m={m:4d} e={e:4d} (cap={cap}): pure_h2={r2[:2]} | pure_h3={r3[:2]}")
print(f"Elapsed: {time.time() - t0:.2f}s")
