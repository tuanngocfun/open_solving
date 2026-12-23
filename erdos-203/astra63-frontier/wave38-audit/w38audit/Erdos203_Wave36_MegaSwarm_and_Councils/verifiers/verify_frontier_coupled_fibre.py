#!/usr/bin/env python3
"""
Standalone Verifier 1 (Wave 36 Direction 1):
- Verifies coincidence-safety & Schur-convex greedy minimality of u_max = T // f_min
  across brute-force small cases (guarding f_min == 0).
- Independently verifies from scratch (direct G = gcd(2^L - 1, 3^L - 1), cofactor == 1)
  ALL 5 density-resistant (sum(1/e) >= 1) frontier periods eliminated by Generalized (11, 13)
  Coupled-Fibre Jamison with slack s >= 1:
    L in {180180, 240240, 288288, 432432, 576576}.
- Independently verifies smallest survivor L = 166,320 (n = 72, cofactor == 1).
Zero bare asserts; python3 -B -O safe.
"""
import math
from fractions import Fraction


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def sieve_primes(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i : limit + 1 : i] = b"\x00" * (((limit - i * i) // i) + 1)
    return [i for i in range(2, limit + 1) if sieve[i]]


def mult_order(a, p):
    order = p - 1
    n = order
    d = 2
    factors = []
    while d * d <= n:
        if n % d == 0:
            factors.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        factors.append(n)
    for f in factors:
        while order % f == 0 and pow(a, order // f, p) == 1:
            order //= f
    return order


def vp(n, q):
    c = 0
    while n % q == 0:
        n //= q
        c += 1
    return c


def primitive_root(p):
    phi = p - 1
    n = phi
    factors = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            factors.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        factors.append(n)
    for g in range(2, p):
        if all(pow(g, phi // f, p) != 1 for f in factors):
            return g
    raise RuntimeError(f"No primitive root for {p}")


def projective_dir_general(p, q, e):
    """Exact projection onto P^1(F_q) even when v_q(e) < v_q(p-1)."""
    g = primitive_root(p)
    v = vp(p - 1, q)
    w = vp(e, q)
    check(w >= 1, f"q={q} does not divide e={e}")
    exp = ((p - 1) // (q ** v)) * (q ** (w - 1))
    step = pow(g, (p - 1) // q, p)

    def dlog_sub(val):
        target = pow(val, exp, p)
        cur = 1
        for r in range(q):
            if cur == target:
                return r
            cur = (cur * step) % p
        raise RuntimeError(f"dlog_sub failed for val={val}, p={p}, q={q}")

    a = dlog_sub(2)
    b = dlog_sub(3)
    check(a != 0 or b != 0, f"Degenerate direction for p={p}, q={q}")
    if a != 0:
        inv_a = pow(a, q - 2, q)
        return (1, (b * inv_a) % q)
    return (0, 1)


def greedy_f_min(mults, r):
    ms = sorted(mults, reverse=True)
    rem = r
    sq_sum = 0
    for m_i in ms:
        take = min(m_i, rem)
        sq_sum += take * take
        rem -= take
        if rem == 0:
            break
    check(rem == 0, f"r={r} exceeds sum(mults)={sum(ms)}")
    return (r * r - sq_sum) // 2


def verify_greedy_lemma():
    # Brute-force verify greedy_f_min on sample profiles
    profiles = [(3, 2, 2, 1), (3, 3, 2, 1), (4, 3, 2, 1)]
    for ms in profiles:
        m = sum(ms)
        for r in range(1, m + 1):
            g_val = greedy_f_min(ms, r)
            # brute force all 0 <= k_i <= m_i with sum k_i = r
            best = None
            def dfs(idx, rem, cur_sq):
                nonlocal best
                if idx == len(ms):
                    if rem == 0:
                        val = (r * r - cur_sq) // 2
                        if best is None or val < best:
                            best = val
                    return
                for k in range(0, min(ms[idx], rem) + 1):
                    dfs(idx + 1, rem - k, cur_sq + k * k)
            dfs(0, r, 0)
            check(g_val == best, f"Greedy mismatch on {ms}, r={r}: {g_val} != {best}")
            if r <= max(ms):
                check(g_val == 0, f"Expected f_min=0 when r<=max(m_i) on {ms}, r={r}")
    print("[PASS] Coincidence-safe incidence lemma: greedy f_min matches brute force with 0 errors (f_min==0 guard verified).")


def factor_gcd_direct(L, primes_sieve):
    G = math.gcd((1 << L) - 1, pow(3, L) - 1)
    rem = G
    found = []
    for p in primes_sieve:
        if rem % p == 0:
            while rem % p == 0:
                rem //= p
            if p > 3:
                found.append(p)
            if rem == 1:
                break
    check(rem == 1, f"L={L} left non-trivial cofactor {rem}")
    return found


def verify_5_density_resistant_periods(primes_sieve):
    expected = [
        # (L, n, c00, c10, c01, c11, expected_r, expected_u_max)
        (180180, 63, 18, 14, 17, 14, 8, 3),
        (240240, 67, 21, 17, 16, 13, 9, 2),
        (288288, 60, 18, 14, 14, 14, 11, 1),
        (432432, 69, 21, 17, 15, 16, 10, 3),
        (576576, 68, 21, 16, 16, 15, 9, 3),
    ]
    for L, exp_n, e00, e10, e01, e11, exp_r, exp_umax in expected:
        primes = factor_gcd_direct(L, primes_sieve)
        check(len(primes) == exp_n, f"L={L}: expected {exp_n} primes, got {len(primes)}")
        orders = {}
        for p in primes:
            e = math.lcm(mult_order(2, p), mult_order(3, p))
            check(L % e == 0, f"L={L}: e={e} does not divide L")
            orders[p] = e

        total_dens = sum(Fraction(1, orders[p]) for p in primes)
        check(total_dens >= 1, f"L={L}: expected density >= 1, got {float(total_dens)}")

        c00 = [p for p in primes if orders[p] % 11 != 0 and orders[p] % 13 != 0]
        c10 = [p for p in primes if orders[p] % 11 == 0 and orders[p] % 13 != 0]
        c01 = [p for p in primes if orders[p] % 11 != 0 and orders[p] % 13 == 0]
        c11 = [p for p in primes if orders[p] % 11 == 0 and orders[p] % 13 == 0]
        check(
            (len(c00), len(c10), len(c01), len(c11)) == (e00, e10, e01, e11),
            f"L={L}: partition mismatch {(len(c00), len(c10), len(c01), len(c11))}",
        )

        dens_c00 = sum(Fraction(1, orders[p]) for p in c00)
        check(dens_c00 < 1, f"L={L}: c00 density >= 1: {float(dens_c00)}")

        # Compute direction multiplicities of c11 in AG(2, 11)
        dir_counts = {}
        for p in c11:
            d11 = projective_dir_general(p, 11, orders[p])
            dir_counts[d11] = dir_counts.get(d11, 0) + 1
        mults = sorted(dir_counts.values(), reverse=True)
        m = len(c11)
        r = (2 * 13 - 1) - len(c01)  # 25 - |c01|
        s = m - r
        check(r == exp_r and s >= 0, f"L={L}: expected r={exp_r}, got r={r}, s={s}")
        T = (m * m - sum(x * x for x in mults)) // 2
        f_min = greedy_f_min(mults, r)
        check(f_min > 0, f"L={L}: f_min == 0")
        u_max = T // f_min
        check(u_max == exp_umax, f"L={L}: expected u_max={exp_umax}, got {u_max}")
        check(len(c10) + u_max < 21, f"L={L}: |c10|+u_max={len(c10)+u_max} not < 21")
        margin = 21 - (len(c10) + u_max)
        print(
            f"[PASS] L={L:,}: n={len(primes)} (cof=1), sum(1/e)={float(total_dens):.6f}>=1, "
            f"(11,13) c=({e00},{e10},{e01},{e11}), c00={float(dens_c00):.4f}<1, "
            f"s={s}, r={r}, T={T}, f_min={f_min}, u_max={u_max}, |c10|+u_max={len(c10)+u_max}<21 (margin={margin})."
        )

    # Verify smallest survivor L = 166,320
    p166 = factor_gcd_direct(166320, primes_sieve)
    check(len(p166) == 72, f"L=166320: expected 72 primes, got {len(p166)}")
    d166 = sum(Fraction(1, math.lcm(mult_order(2, p), mult_order(3, p))) for p in p166)
    check(d166 > Fraction(119, 100), f"L=166320 density unexpected: {float(d166)}")
    print(f"[PASS] Smallest survivor L=166,320 verified: n=72 (cof=1), sum(1/e)={float(d166):.6f}.")


if __name__ == "__main__":
    verify_greedy_lemma()
    ps = sieve_primes(1_500_000)
    verify_5_density_resistant_periods(ps)
