import sympy as sp

m = sp.Symbol('m')

def K_sym(u, v, cp, dp):
    if u < 0 or v < 0 or cp < 0 or dp < 0 or u + v != cp + dp:
        return sp.Integer(0)
    tot = sp.Integer(0)
    for s in range(dp + 1):
        c1 = v - s
        if 0 <= c1 <= cp:
            tot += sp.binomial(cp, c1) * sp.binomial(dp, s) * (m ** s)
    return sp.expand(tot)

def build_Mk(alpha, beta, c, d, k):
    rows = []
    for t in range(k + 1):
        ub = alpha - 1 - k + t
        vb = beta - 1 - t
        rows.append([
            K_sym(ub + k, vb, c, d),
            K_sym(ub, vb + k, c, d),
            K_sym(ub, vb, c - k, d),
            K_sym(ub, vb, c, d - k),
        ])
    return sp.Matrix(rows)

print("=== AUDIT 1: 4x4 (alpha=beta=4, c=d=3) ===")
H4 = K_sym(3, 3, 3, 3)
print("H4(m) =", sp.factor(H4))
H4_core = m**2 + 8*m + 1
print("Check H4 / (m^2+8m+1):", sp.simplify(H4 / H4_core))

M1_4 = build_Mk(4, 4, 3, 3, 1)
print("det(M1_4[:, C, D]) =", sp.factor(M1_4[:, 2:4].det()))
print("Res(det M1_4[:,C,D], H4_core) =", sp.factorint(abs(int(sp.resultant(M1_4[:, 2:4].det(), H4_core, m)))))

M2_4 = build_Mk(4, 4, 3, 3, 2)
# Compute nullspace of M2_4 over Q(m)/(H4_core)
# Check ratio e2(D)/e2(C)
sub_m = {m**2: -8*m - 1}
def red(expr):
    q, r = sp.div(sp.expand(expr), H4_core, m)
    return sp.expand(r)

# Solve M2_4 * [A, B, C, D]^T = 0 mod H4_core
A_v, B_v, C_v, D_v = sp.symbols('A_v B_v C_v D_v')
# Compute the 4 3x3 minors of M2_4 (with alternating signs) to get the nullspace vector
ns = []
for j in range(4):
    cols = [i for i in range(4) if i != j]
    det_j = red(M2_4[:, cols].det())
    ns.append(red(((-1)**j) * det_j))
print("M2_4 nullspace minors [e2Ac, e2Bc, e2C, e2D] mod H4_core:")
for name, val in zip(['e2Ac', 'e2Bc', 'e2C', 'e2D'], ns):
    print(f"  {name}: {val}")
# Check if e2D == m * e2C mod H4_core
diff_DC = red(ns[3] - m * ns[2])
print("e2D - m*e2C mod H4_core =", diff_DC)
print("Res(e2C, H4_core) =", sp.factorint(abs(int(sp.resultant(ns[2], H4_core, m)))))
print("Res(e2D, H4_core) =", sp.factorint(abs(int(sp.resultant(ns[3], H4_core, m)))))

M3_4 = build_Mk(4, 4, 3, 3, 3)
print("det(M3_4) =", sp.factor(M3_4.det()))
print("Res(det M3_4, H4_core) =", sp.factorint(abs(int(sp.resultant(M3_4.det(), H4_core, m)))))

# Check ALL 4x4 Sub-branch B collisions!
d = sp.Symbol('d')
f_d = d**4 - 8*d**2 + 1
print("\n=== AUDIT 2: 4x4 Sub-branch B (d^2 = -m, f_d = d^4 - 8d^2 + 1) ===")
# Check ALL 9 pairs (c,d) in {0,1,-1} x {0,d,-d} -> x = (mc+d)/(m+1), plus CC (1/2) and DD (d/2)
# Check that denominator 2*(m+1) = 2*(1-d^2) never vanishes for q >= 11:
print("Res(1-d^2, f_d) =", sp.resultant(1 - d**2, f_d, d))
xs = [
    ("CC(1/2)", sp.Rational(1, 2)),
    ("DD(d/2)", d / 2),
    ("CD(1,0)", (-d**2) / (1 - d**2)),
    ("CD(0,d)", d / (1 - d**2)),
    ("CD(1,d)", (-d**2 + d) / (1 - d**2)),
    ("CD(1,-d)", (-d**2 - d) / (1 - d**2)),
]
X_clr = [(n, sp.expand(v * 2 * (1 - d**2))) for n, v in xs]
max_p = 0
big_collisions = []
for i in range(len(X_clr)):
    for j in range(i + 1, len(X_clr)):
        n1, e1 = X_clr[i]
        n2, e2 = X_clr[j]
        for sgn in (1, -1):
            r = int(sp.resultant(sp.expand(e1 - sgn * e2), f_d, d))
            fac = sp.factorint(abs(r)) if r != 0 else {}
            if r == 0:
                big_collisions.append((n1, n2, sgn, "IDENTICAL"))
            else:
                mp = max(fac.keys()) if fac else 0
                if mp > max_p:
                    max_p = mp
                if mp >= 11:
                    big_collisions.append((n1, n2, sgn, fac))
print("Max prime dividing ANY of 30 x_i = +- x_j resultants:", max_p)
print("Collisions with prime >= 11:", big_collisions)

# Also check if any of the 6 x-values can be 0!
zero_primes = {}
for n, e in X_clr:
    r = int(sp.resultant(e, f_d, d))
    fac = sp.factorint(abs(r))
    if any(p >= 11 for p in fac):
        zero_primes[n] = fac
print("Any x_i == 0 at prime >= 11:", zero_primes)

# Also check if ANY x_i covers a single b=0 (which would mean x_i in C or x_i in D)!
# Not a problem by itself since 0 not in B, so b_i != 0 always.

# WAIT: WHAT ABOUT (-m | q) vs (15 | q) for m^2 + 8m + 1 = 0?
# m = -4 +- sqrt(15) => -m = 4 -+ sqrt(15)
# Norm(-m) = (4 - sqrt(15))(4 + sqrt(15)) = 16 - 15 = +1!
# So (-m_1 | q) * (-m_2 | q) = (1 | q) = +1 => (-m_1|q) == (-m_2|q)!
print("\n=== AUDIT 3: 5x5 (alpha=beta=5, c=d=4) ===")
H5 = K_sym(4, 4, 4, 4)
print("H5(m) =", sp.factor(H5))
M1_5 = build_Mk(5, 5, 4, 4, 1)
print("det(M1_5[:, C, D]) =", sp.factor(M1_5[:, 2:4].det()))
res1_5 = int(sp.resultant(M1_5[:, 2:4].det(), H5, m))
print("Res(det M1_5[:,C,D], H5) =", res1_5, "=", sp.factorint(abs(res1_5)))
M3_5 = build_Mk(5, 5, 4, 4, 3)
print("det(M3_5) =", sp.factor(M3_5.det()))
res3_5 = int(sp.resultant(M3_5.det(), H5, m))
print("Res(det M3_5, H5) =", res3_5, "=", sp.factorint(abs(res3_5)))
# Check M1_5 and M3_5 force e1=e3=0, which forces 0 in A, B, C, D?
# WAIT: |A|=|B|=5 (odd), |C|=|D|=4 (even)!
# If e1=e3=0: f_A(z) = z^5 + e2(A)z^3 + e4(A)z = z(...) => 0 in A!
#             f_B(z) = z^5 + e2(B)z^3 + e4(B)z = z(...) => 0 in B!
# Wait: then (0,0) in A x B MUST be covered by C (0+0=0 in C) OR D (0+m*0=0 in D)!
# So 0 in C OR 0 in D!
# Wait: if |C| = 4 and e1(C) = e3(C) = 0, then f_C(z) = z^4 + e2(C)z^2 + e4(C).
# If 0 in C, then e4(C) = 0, so f_C(z) = z^2(z^2 + e2(C)) => DOUBLE ROOT AT z=0! IMPOSSIBLE!!
# Same for D! Since 0 not in C AND 0 not in D, (0,0) is UNCOVERED!
# WAIT: Check if e1=e3=0 AND e5=0 for A, B!
# In 5x5, M1 and M3 force e1=e3=0. Does ANY matrix force e5=0?!
# YES! Since f_A(z) = z^5 + e2 z^3 + e4 z + e5, e5 is NOT forced to 0 by M1 and M3!
# Let's check M2 and M4! Wait: what about e5 = -prod(A)?
print("Checking degree-5 term (M_5) for 5x5!")
M5_5 = build_Mk(5, 5, 4, 4, 5)
# Wait: M5 has k=5, row indices t=0..5 -> monomials X^{4-5+t} Y^{4-t}, wait for t=0 X^{-1} invalid, so only t=1..4 valid (4 rows)
# And C, D only have size 4, so e5(C)=e5(D)=0.
print("In 5x5, e1=e3=0 gives A={-a1,-a2,0,a2,a1} ONLY IF e5(A)=0!")
print("Wait: in 5x5, f_A(z) = z^5 + e2 z^3 + e4 z - e5 (monic, e1=e3=0) -> e5(A) CAN be nonzero!")
