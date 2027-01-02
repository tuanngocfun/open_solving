import sympy as sp
from sympy import symbols, Rational, Poly, factor, factorint, gcd, isprime

e = symbols('e')

def U_cc2_poly(c):
    # Cleared integer form: c * ((c-1)*e^2 + 2*c*e + (c-1))
    # Prompt gives U(13,13,2) = 13*(2e+3)*(3e+2) = 13*(6e^2 + 13e + 6), i.e. 1/2 of the cleared form.
    return c * (Rational(c - 1, 2) * e**2 + c * e + Rational(c - 1, 2))

def U_cc2_int_quad(c):
    return (c - 1) * e**2 + 2 * c * e + (c - 1)

print("=== 1. U(c,c,2) FACTORIZATION OVER Q FOR c = 4..15, 20 ===")
for c in list(range(4, 16)) + [20]:
    p_expr = U_cc2_poly(c)
    p_int = U_cc2_int_quad(c)
    disc_quad = sp.discriminant(p_int, e)
    disc_u = sp.discriminant(p_expr, e)
    is_sq = sp.integer_nthroot(2 * c - 1, 2)[1]
    fact = factor(p_expr)
    e0 = -8 * (3 ** (2 * c - 1))
    val_int = sp.expand(p_int.subs(e, e0))
    # Check small factors of |val_int|
    print(f"c={c:2d}: U(c,c,2) = {fact} | 2c-1={2*c-1} (sq={is_sq}) | disc(U)={disc_u} | disc(int_quad)={disc_quad}")

print("\n=== 2. EXACT PRIME FACTORIZATIONS FOR RATIONAL ROOTS (c=5, 13, 25, 41) ===")
for c in [5, 13]:
    e0 = -8 * (3 ** (2 * c - 1))
    p_expr = U_cc2_poly(c)
    roots = sp.solve(p_expr, e)
    print(f"\nc = {c}, e0 = -8 * 3^{2*c-1} = {e0}")
    print(f"  U({c},{c},2) = {factor(p_expr)}")
    print(f"  rational roots = {roots}")
    for r in roots:
        u, v = r.p, r.q
        N = v * e0 - u
        facs = factorint(abs(N))
        primes_ge_2c = [p for p in sorted(facs) if p >= 2 * c]
        primes_lt_2c = [p for p in sorted(facs) if p < 2 * c]
        print(f"  root e = {r} (u={u}, v={v}):")
        print(f"    |v*e0 - u| = {abs(N)}")
        print(f"    factorization = {facs}")
        print(f"    primes < 2c:  {primes_lt_2c}")
        print(f"    primes >= 2c: {primes_ge_2c}")
        # Verify each prime >= 2c actually satisfies e0 ≡ u/v mod p
        for p in primes_ge_2c:
            lhs = e0 % p
            rhs = (u * pow(v, -1, p)) % p
            assert lhs == rhs, f"Mismatch at c={c}, p={p}"
        print(f"    verified ALL primes >= 2c satisfy -8*3^{2*c-1} ≡ {r} (mod p)")

print("\n=== 3. CHECKING PROMPT-MENTIONED PRIMES ===")
checks = [
    (5, Rational(-2, 1), [131, 601]),
    (13, Rational(-3, 2), [31, 47, 89, 281, 1459]),
    (13, Rational(-2, 3), [41411]),
]
for c, r, plist in checks:
    e0 = -8 * (3 ** (2 * c - 1))
    for p in plist:
        lhs = e0 % p
        rhs = (r.p * pow(r.q, -1, p)) % p
        print(f"c={c:2d}, e={str(r):>4s}, p={p:5d}: (-8*3^{2*c-1}) mod p = {lhs:5d}, e mod p = {rhs:5d}, match={lhs == rhs}")

print("\n=== 4. EXACT INTEGER VALUE OF (c-1)e^2 + 2ce + (c-1) AT e0 = -8*3^(2c-1) FOR c=4..15, 20 ===")
for c in list(range(4, 16)) + [20]:
    e0 = -8 * (3 ** (2 * c - 1))
    val = abs((c - 1) * e0 * e0 + 2 * c * e0 + (c - 1))
    print(f"c={c:2d}: digits={len(str(val)):2d}, val={val if len(str(val)) <= 35 else str(val)[:20] + '...' + str(val)[-10:]}")
    if c <= 13:
        facs = factorint(val)
        ge = [p for p in sorted(facs) if p >= 2 * c]
        print(f"      factorization = {facs}")
        print(f"      primes >= 2c: {ge}")
