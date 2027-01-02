"""Characteristic-0 symbolic prover template for Wave 107 Track 3 (balanced H3).

Plug in exact builders for P_B, P_C, P_D (pure_h2 / pure_h3) and the mixed w=c+1
system from the Wave 105-107 archives once extracted, then run:
    python3 /tmp/track3_h3_char0_prover_template.py
"""
import sympy as sp
from sympy import symbols, Rational, Poly, factorint, gcd, resultant

e, X = symbols('e X')


def U_cc2(c):
    """Balanced U(c, c, 2) over Q (leading coeff (c-1)/2, matching U(13,13,2)=13(2e+3)(3e+2))."""
    return c * (Rational(c - 1, 2) * e**2 + c * e + Rational(c - 1, 2))


def balanced_h3_primes_for_c(c, e_root=None):
    """Return exact finite set of primes p >= 2c where e0 = -8*3^(2c-1) satisfies U(c,c,2)=0 (or e0 == e_root)."""
    e0 = -8 * (3 ** (2 * c - 1))
    if e_root is not None:
        r = sp.Rational(e_root)
        val = abs(r.q * e0 - r.p)
    else:
        val = abs((c - 1) * e0 * e0 + 2 * c * e0 + (c - 1))
    facs = factorint(val)
    return {p: k for p, k in sorted(facs.items()) if p >= 2 * c}


def analyze_poly_char0(P_expr, gen_X=X, mod_poly=None):
    """Compute exact squarefree decomposition, gcd(P, P'), and discriminant denominator over Q or Q(e)/(mod_poly)."""
    if mod_poly is None:
        P = Poly(P_expr, gen_X, domain='QQ')
        Pp = P.diff(gen_X)
        g = gcd(P, Pp)
        sqf_deg = P.degree() - g.degree()
        disc = sp.discriminant(P / g, gen_X) if sqf_deg >= 2 else sp.Integer(1)
        num, den = sp.fraction(sp.together(disc))
        return {
            'deg_P': P.degree(),
            'deg_gcd': g.degree(),
            'distinct_roots': sqf_deg,
            'bad_primes_num': sorted(factorint(abs(int(num))).keys()) if num != 0 else None,
            'bad_primes_den': sorted(factorint(abs(int(den))).keys()) if den != 1 else [],
        }
    else:
        # Work in K = Q(e)/(mod_poly) via resultant over e when checking vanishing/common roots
        P_num = sp.Poly(sp.numer(sp.together(P_expr)), gen_X)
        Pp_num = P_num.diff(gen_X)
        return {
            'deg_P': P_num.degree(),
            'mod_poly': str(mod_poly),
            'note': 'Compute gcd over AlgebraicField(QQ, root) or resultant against mod_poly.',
        }


def build_pure_h2_polys(c, e_val):
    """STUB: Replace with exact P_B, P_C, P_D pure_h2 balanced moment recurrence from W105-W107 archive."""
    raise NotImplementedError("Exact pure_h2 moment recurrence is inside unread Wave 105-107 .zip archives.")


def build_mixed_w_c_plus_1(c, e_val):
    """STUB: Replace with exact mixed-branch polynomial system at w=c+1 from W105-W107 archive."""
    raise NotImplementedError("Exact mixed branch system is inside unread Wave 105-107 .zip archives.")


if __name__ == '__main__':
    print("Ready. Balanced H3 U(c,c,2)=0 primes for c=5, e=-2:", balanced_h3_primes_for_c(5, Rational(-2, 1)))
    print("Ready. Balanced H3 U(c,c,2)=0 primes for c=13, e=-3/2:", balanced_h3_primes_for_c(13, Rational(-3, 2)))
    print("Ready. Balanced H3 U(c,c,2)=0 primes for c=13, e=-2/3:", balanced_h3_primes_for_c(13, Rational(-2, 3)))
