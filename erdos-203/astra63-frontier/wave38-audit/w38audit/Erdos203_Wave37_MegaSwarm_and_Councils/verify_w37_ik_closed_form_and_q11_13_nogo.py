import math
from fractions import Fraction


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def I_k_closed(k, m):
    s = Fraction(0)
    for j in range(k + 1):
        s += Fraction(math.comb(k, j) * math.factorial(j), m ** j)
    return s


def I_k_rec(k, m):
    val = Fraction(1)
    for j in range(1, k + 1):
        val = Fraction(1) + Fraction(j, m) * val
    return val


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = pow(x, 2, n)
            if x == n - 1:
                break
        else:
            return False
    return True


def factor_int(n):
    res = {}
    d = 2
    while d * d <= n and d <= 10000:
        while n % d == 0:
            res[d] = res.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        check(is_prime(n), f"Large composite remainder {n}")
        res[n] = res.get(n, 0) + 1
    return res


def mult_order(a, p):
    o = p - 1
    for q in factor_int(p - 1):
        while o % q == 0 and pow(a, o // q, p) == 1:
            o //= q
    return o


def e_of_p(p):
    return math.lcm(mult_order(2, p), mult_order(3, p))


def max_pf(n):
    return max(factor_int(n).keys()) if n > 1 else 1


def main():
    print("=== [1] EXACT CLOSED FORM I_k(17) ===")
    for k in range(1, 11):
        v1 = I_k_closed(k, 17)
        v2 = I_k_rec(k, 17)
        check(v1 == v2, f"Mismatch at k={k}: {v1} vs {v2}")
        print(f"I_{k:2d}(17) = {v1} ≈ {float(v1):.12f}")
    check(I_k_closed(5, 17) == Fraction(1955222, 1419857), "I_5(17) mismatch")
    check(I_k_closed(6, 17) == Fraction(35868901, 24137569), "I_6(17) mismatch")
    check(I_k_closed(7, 17) == Fraction(661420980, 410338673), "I_7(17) mismatch")

    print("\n=== [2] q={11, 13} CORE & CRT WITNESS NO-GO ===")
    g11 = math.gcd((1 << 2640) - 1, pow(3, 2640) - 1)
    g13 = math.gcd((1 << 3744) - 1, pow(3, 3744) - 1)
    p11 = sorted(p for p in factor_int(g11) if max_pf(e_of_p(p)) == 11)
    p13 = sorted(p for p in factor_int(g13) if max_pf(e_of_p(p)) == 13)
    check(p11 == [23, 67, 89, 331, 661, 881, 1321, 5281], f"p11={p11}")
    check(p13 == [53, 79, 157, 313, 937, 1249, 1873, 6553, 7489], f"p13={p13}")
    print(f"q=11 core ({len(p11)} primes): {p11}")
    print(f"q=13 core ({len(p13)} primes): {p13}")

    # Verify full 17-prime simultaneous CRT witness
    P17 = 1
    for p in p11 + p13:
        P17 *= p
    m17 = 6 * P17 - 1
    check(math.gcd(m17, 6) == 1, "gcd(m17, 6) != 1")
    for p in p11 + p13:
        check((m17 + 1) % p == 0, f"m17 not -1 mod {p}")
    print(f"17-prime CRT witness m17 = 6*P17 - 1 verified (gcd(m17,6)=1, m17 === -1 mod all 17 primes).")

    # Also verify W37-S6's 14-prime witness
    m14 = 608886918362474704602308933791961141
    check(math.gcd(m14, 6) == 1, "gcd(m14, 6) != 1")
    f14 = sorted(factor_int((m14 + 1) // 6).keys())
    check(len(f14) == 14, f"f14={f14}")
    print(f"W37-S6 14-prime witness verified: factors={f14}")
    print("\nPASS: verify_w37_ik_closed_form_and_q11_13_nogo.py")


if __name__ == "__main__":
    main()
