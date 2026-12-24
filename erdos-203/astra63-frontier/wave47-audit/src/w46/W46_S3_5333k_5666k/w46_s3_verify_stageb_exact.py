from fractions import Fraction
import glob
import math

PMAX = 12_000_000

def is_prime(n):
    if n < 2: return False
    if n % 2 == 0: return n == 2
    if n % 3 == 0: return n == 3
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if a >= n: continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1: continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1: break
        else:
            return False
    return True

def factor_int(n):
    f = {}
    for q in (2, 3):
        while n % q == 0:
            f[q] = f.get(q, 0) + 1
            n //= q
    d = 5
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        while n % (d + 2) == 0:
            f[d + 2] = f.get(d + 2, 0) + 1
            n //= (d + 2)
        d += 6
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f

def get_divs(n):
    fac = factor_int(n)
    ds = [1]
    for q, c in fac.items():
        ds = [d * (q ** k) for d in ds for k in range(c + 1)]
    ds.sort()
    return ds

def strip_int(n, b):
    while True:
        g = math.gcd(n, b)
        if g <= 1:
            break
        n //= g
    return n

def cap_int(n, e, cut):
    d = e if e % 2 == 0 else 2 * e
    j0 = (cut - 1) // d + 1
    p = 1 + d * j0
    k = 0
    while n >= p:
        n //= p
        k += 1
        p += d
    return k

G_map = {}
for path in sorted(glob.glob("/working_dir/c_b19a2b5edac8ea1a/w46_s3_sb*_special.txt")):
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line: continue
            parts = line.split()
            G_map[int(parts[0])] = int(parts[1], 16)

targets = [
    ("worst_StageB", 5557680, Fraction(1759879, 1852560)),
    ("max_R_ff_sb1", 5520900, Fraction(4993033, 5520900)),
    ("max_R_ff_sb3", 5363160, Fraction(4560691, 5363160)),
]

for label, L, S_exact in targets:
    if L in G_map:
        G = G_map[L]
    else:
        G = math.gcd((1 << L) - 1, pow(3, L) - 1)
    if pow(2, L, G) != 1 or pow(3, L, G) != 1:
        raise RuntimeError(f"G_L invalid for L={L}")
    ds = get_divs(L)
    gs = {}
    for e in ds:
        gs[e] = math.gcd(G, math.gcd(pow(2, e, G) - 1, pow(3, e, G) - 1))
    nz = []
    R = Fraction(0)
    for e in ds:
        pe = gs[e]
        if pe <= 1:
            continue
        fac_e = factor_int(e)
        for q in fac_e:
            pe = strip_int(pe, gs[e // q])
        if pe <= 1:
            continue
        s = e if e % 2 == 0 else 2 * e
        p = 1 + s
        while p <= PMAX and p <= pe:
            if pe % p == 0 and is_prime(p):
                while pe % p == 0:
                    pe //= p
            p += s
        if pe > 1:
            c = cap_int(pe, e, PMAX)
            if c > 0:
                nz.append((e, c, pe.bit_length()))
                R += Fraction(c, e)
    upper = S_exact + R
    deficit = Fraction(1) - upper
    print(f"{label}: L={L} bits={G.bit_length()} S={S_exact} ({float(S_exact):.10f}) "
          f"R_ff={R} ({float(R):.10f}) upper={upper} ({float(upper):.10f}) "
          f"deficit={deficit} ({float(deficit):.10f}) nz={nz}")
