#!/usr/bin/env python3
"""Zero-float exact Fraction verifier for Wave 32 Variable delta_q Euler product Pi(Q0, q')."""
from __future__ import annotations
from fractions import Fraction

def primes_up_to(n: int) -> list[int]:
    sieve = bytearray([1]) * (n + 1)
    sieve[0:2] = b"\x00\x00"
    for p in range(2, int(n ** 0.5) + 1):
        if sieve[p]:
            sieve[p * p : n + 1 : p] = b"\x00" * len(sieve[p * p : n + 1 : p])
    return [i for i, v in enumerate(sieve) if v]

def F_local(r: int, D: Fraction) -> Fraction:
    return Fraction(1) + D * Fraction(3 * r - 1, (r - 1) * (r - 1))

def A_coeff(q: int, d: Fraction) -> Fraction:
    a = q * d
    n = max(2, int(2 * a))
    return (Fraction(n) - a) / (q * (1 - d) * Fraction(n * (n - 1), 2))

def main():
    # 1. Verify exact local pairwise series identity
    for r in [5, 7, 11, 101, 211, 2003]:
        lhs = Fraction(1, r - 1) + Fraction(2 * r, (r - 1) ** 2)
        rhs = Fraction(3 * r - 1, (r - 1) ** 2)
        assert lhs == rhs
    print("Local pairwise series identity (3r-1)/(r-1)^2: PASS")

    # 2. Verify exact Pi(Q0, 15187) for the 3 headline schedules
    ps = primes_up_to(15187)
    D0 = Fraction(20, 17)

    def calc_pi(sched):
        prod = Fraction(1)
        for r in ps:
            if r >= 15187:
                continue
            dr = sched(r)
            if dr != Fraction(3, 20):
                Dr = Fraction(1, 1) / (1 - dr)
                prod *= F_local(r, Dr) / F_local(r, D0)
        return prod

    pi_2003 = calc_pi(lambda r: Fraction(3, 10) if r >= 2003 else Fraction(3, 20))
    pi_211 = calc_pi(lambda r: Fraction(1, 4) if r >= 211 else Fraction(3, 20))
    pi_mono = calc_pi(
        lambda r: Fraction(7, 20) if r >= 2003 else (
            Fraction(1, 4) if r >= 503 else (
                Fraction(1, 5) if r >= 101 else Fraction(3, 20)
            )
        )
    )

    S = 10**9
    print(f"Pi(2003, 15187) [d=3/10]: {int(pi_2003 * S)} / 10^9")
    print(f"Pi(211,  15187) [d=1/4]:  {int(pi_211 * S)} / 10^9")
    print(f"Pi(101,  15187) [mono_A]: {int(pi_mono * S)} / 10^9")
    assert int(pi_2003 * S) == 1193854115
    assert int(pi_211 * S) == 1311514559
    assert int(pi_mono * S) == 1507537553 or int(pi_mono * S) == 1507537554

    # 3. Verify own-stage scaling ratios at q=211, 2003
    rA_211 = A_coeff(211, Fraction(1, 4)) / A_coeff(211, Fraction(3, 20))
    rA_2003 = A_coeff(2003, Fraction(3, 10)) / A_coeff(2003, Fraction(3, 20))
    assert rA_211 < Fraction(68, 100)
    assert rA_2003 < Fraction(61, 100)
    print("VERIFY_VARIABLE_DELTA_EULER: PASS")

if __name__ == "__main__":
    main()
