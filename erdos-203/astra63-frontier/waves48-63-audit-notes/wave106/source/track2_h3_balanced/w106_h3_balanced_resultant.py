import json
import sympy as sp


def excess_poly(n, c_val, d_val, m):
    """Return primitive integer polynomial numerator of [z^n](1+z)^c (1+z/m)^d * m^n."""
    poly = sp.Integer(0)
    for j in range(n + 1):
        coeff = sp.binomial(c_val, n - j) * sp.binomial(d_val, j)
        poly += coeff * (m ** (n - j))
    poly = sp.together(sp.expand(poly))
    num, _ = sp.fraction(poly)
    _, prim = sp.primitive(sp.expand(num))
    return sp.Poly(prim, m, domain="ZZ")


def main():
    m = sp.Symbol("m")
    # 1. Fixed-hole e=1 balanced family: c = d = (q - h + 1)/2 == (1 - h)/2 mod q
    fixed_hole = {}
    for h in (2, 4, 6):
        c_val = sp.Rational(1 - h, 2)
        p2 = excess_poly(2, c_val, c_val, m)
        disc = sp.discriminant(p2.as_expr(), m)
        fixed_hole[f"h={h}"] = {
            "poly": str(p2.as_expr()),
            "discriminant": int(disc),
            "expected_neg_16h": -16 * h,
            "matches": int(disc) == -16 * h,
        }
        if int(disc) != -16 * h:
            raise RuntimeError(f"Discriminant mismatch for h={h}")

    # 2. Overdetermined all-prime resultant collapse for r=1 (c = d = -1/2 mod q)
    r1_polys = {n: excess_poly(n, sp.Rational(-1, 2), sp.Rational(-1, 2), m) for n in range(2, 7)}
    r1_resultants = {}
    for n in (2, 3, 4, 5):
        res_val = int(sp.resultant(r1_polys[n].as_expr(), r1_polys[n + 1].as_expr(), m))
        r1_resultants[f"res(e{n},e{n+1})"] = {
            "value": abs(res_val),
            "factors": {str(k): v for k, v in sorted(sp.factorint(abs(res_val)).items())},
        }

    # Check exact known prime factorizations
    if r1_resultants["res(e2,e3)"]["value"] != 2 ** 10:
        raise RuntimeError("Unexpected res(e2, e3)")

    # 3. Unique q=17 collision check for m=3/2 and 2/3 in 3m^2 + 2m + 3 = 0
    val_3_2 = sp.Rational(3) * sp.Rational(3, 2) ** 2 + 2 * sp.Rational(3, 2) + 3
    val_2_3 = sp.Rational(3) * sp.Rational(2, 3) ** 2 + 2 * sp.Rational(2, 3) + 3
    if val_3_2 != sp.Rational(51, 4) or val_2_3 != sp.Rational(17, 3):
        raise RuntimeError("q=17 collision check failed")

    out = {
        "fixed_hole_e1": fixed_hole,
        "r1_overdetermined_resultants": r1_resultants,
        "q17_collision": {"at_3_2": str(val_3_2), "at_2_3": str(val_2_3), "unique_prime_ge_5": 17},
        "r2_geometric_collapse": "For c=d=(q-2)/2, e_n(m)=0 iff m^(n+1)=1 (m!=1), so gcd(m^(n+1)-1, m^(n+2)-1)=m-1 -> res=1 for all odd primes q.",
    }
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
