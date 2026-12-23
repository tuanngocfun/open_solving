import math
from fractions import Fraction


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def is_prime(n):
    if n < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for p in small:
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = pow(x, 2, n)
            if x == n - 1:
                break
        else:
            return False
    return True


def pollard_rho(n):
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    for c in range(1, 200):
        x, y, d = 2, 2, 1
        while d == 1:
            x = (x * x + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            d = math.gcd(abs(x - y), n)
        if d != n:
            return d
    raise RuntimeError(f"Pollard rho failed on {n}")


def factor_int(n):
    res = {}
    if n <= 1:
        return res
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53):
        while n % p == 0:
            res[p] = res.get(p, 0) + 1
            n //= p
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if is_prime(m):
            res[m] = res.get(m, 0) + 1
        else:
            d = pollard_rho(m)
            stack.append(d)
            stack.append(m // d)
    return res


def divisors(n):
    fac = factor_int(n)
    divs = [1]
    for p, e in fac.items():
        divs = [d * (p ** k) for d in divs for k in range(e + 1)]
    return sorted(divs)


def mult_order(a, p):
    fac = factor_int(p - 1)
    ord_val = p - 1
    for q, e in fac.items():
        while ord_val % q == 0 and pow(a, ord_val // q, p) == 1:
            ord_val //= q
    return ord_val


def e_of_p(p):
    o2 = mult_order(2, p)
    o3 = mult_order(3, p)
    return math.lcm(o2, o3)


def factor_G(L):
    """Factor G = gcd(2^L - 1, 3^L - 1) completely via divisor-level gcd splitting."""
    divs = divisors(L)
    g_map = {}
    for d in divs:
        # Compute gcd(2^d - 1, 3^d - 1) cleanly; for large d, split via primitive divisors
        if d <= 20000:
            g_map[d] = math.gcd(pow(2, d) - 1, pow(3, d) - 1)
        else:
            g_map[d] = None

    # Faster exact method: collect candidate primes from all divisors d | L via recursive gcd
    # Actually for L <= 1,081,080, compute G_L directly using modular / cyclotomic-free exact primes:
    # A prime p divides gcd(2^L - 1, 3^L - 1) iff e(p) | L.
    # For any prime p | G_L, p | 2^d - 1 and p | 3^d - 1 where d = e(p) | L.
    # Even simpler: G_L = prod_{d | L} gcd(Phi_d_2, Phi_d_3)... wait: gcd(2^L - 1, 3^L - 1) can be computed
    # directly in Python for L <= 1,081,080? Wait: 2^1081080 has 325k digits, slow to gcd directly.
    # Instead, use exact identity: if d | L, any prime p | gcd(2^L - 1, 3^L - 1) has ord_p(2) | L and ord_p(3) | L.
    # Better yet: factor via gcd of Phi_d(2) and 3^L - 1? No, use the exact relation:
    # For every prime p | G_L, p - 1 is divisible by e(p) | L, and p | gcd(2^{e(p)} - 1, 3^{e(p)} - 1).
    # We compute gcd(Phi_d(2), 3^L - 1) — no! Notice that if we compute g(d) = gcd(2^d - 1, 3^d - 1)
    # ONLY for d | L, wait: for L = 166320, 2^166320 - 1 has 50k digits, Python math.gcd takes < 0.05s!
    # Let's check: we can compute G_L = math.gcd(pow(2, L) - 1, pow(3, L) - 1) directly for L <= 1,081,080?
    # Wait: pow(2, 1081080) is 135 KB, math.gcd of two 325k-digit ints in Python 3.12 (Lehmer/HGCD) takes ~0.5s!
    # And we extract all prime factors from small divisors d | L first, then divide out from G_L and check cofactor == 1!
    G = math.gcd((1 << L) - 1, pow(3, L) - 1)
    rem = G
    primes = set()
    for d in divs:
        if rem == 1:
            break
        if d > 20000:
            continue
        gd = math.gcd(rem, math.gcd((1 << d) - 1, pow(3, d) - 1))
        if gd > 1:
            for p in factor_int(gd):
                primes.add(p)
                while rem % p == 0:
                    rem //= p
    if rem > 1:
        for p in factor_int(rem):
            primes.add(p)
            while rem % p == 0:
                rem //= p
    check(rem == 1, f"Non-trivial cofactor {rem} for L={L}")
    primes = sorted(primes)
    # Verify every prime divides G and e(p) | L
    for p in primes:
        check(pow(2, L, p) == 1 and pow(3, L, p) == 1, f"p={p} does not divide G({L})")
    return G, primes


def exact_line_set(p, M):
    """Return list of M*M bitmasks (one per shift r in <2,3> mod p) on (Z/MZ)^2."""
    e = e_of_p(p)
    check(M % e == 0, f"M={M} not divisible by e({p})={e}")
    # Map each (a, b) in (Z/MZ)^2 to 2^a * 3^b mod p
    by_val = {}
    for a in range(M):
        p2 = pow(2, a, p)
        for b in range(M):
            v = (p2 * pow(3, b, p)) % p
            idx = a * M + b
            by_val[v] = by_val.get(v, 0) | (1 << idx)
    check(len(by_val) == e, f"Expected {e} cosets for p={p}, got {len(by_val)}")
    return list(by_val.values()), e


def max_union_coverage(primes_list, M):
    masks_per_p = []
    sum_inv = Fraction(0)
    for p in primes_list:
        ms, e = exact_line_set(p, M)
        masks_per_p.append(ms)
        sum_inv += Fraction(1, e)

    # Fix first prime's shift by translation invariance on (Z/MZ)^2
    best = 0
    def dfs(i, cur_mask):
        nonlocal best
        if i == len(masks_per_p):
            c = cur_mask.bit_count()
            if c > best:
                best = c
            return
        for m in masks_per_p[i]:
            dfs(i + 1, cur_mask | m)

    dfs(1, masks_per_p[0][0])
    max_cov = Fraction(best, M * M)
    loss = sum_inv - max_cov
    return sum_inv, max_cov, loss


def main():
    print("=== [1] EXACT MANDATORY OVERLAP ON TORUS ===")
    s0, cov0, loss0 = max_union_coverage([5, 7, 13], 12)
    check(s0 == Fraction(1, 2), f"sum(5,7,13)={s0}")
    check(cov0 == Fraction(31, 72), f"max_cov(5,7,13)={cov0}")
    check(loss0 == Fraction(5, 72), f"loss(5,7,13)={loss0}")
    print(f"T0={{5,7,13}} on (Z/12Z)^2: sum={s0}, max_cov={cov0}, loss={loss0}")

    # CRT with p=23 (e=11, gcd(12, 11) = 1)
    check(e_of_p(23) == 11 and math.gcd(12, 11) == 1, "CRT check p=23 failed")
    cov_T = 1 - (1 - cov0) * (1 - Fraction(1, 11))
    loss_T = (s0 + Fraction(1, 11)) - cov_T
    check(cov_T == Fraction(191, 396) and loss_T == Fraction(43, 396), f"T={{5,7,13,23}} mismatch: {cov_T}, {loss_T}")
    print(f"T={{5,7,13,23}} (CRT): max_cov<={cov_T}, loss>={loss_T} ({float(loss_T):.9f})")

    s1, cov1, loss1 = max_union_coverage([5, 7, 13, 19], 36)
    check(s1 == Fraction(5, 9), f"sum(5,7,13,19)={s1}")
    check(cov1 == Fraction(103, 216), f"max_cov(5,7,13,19)={cov1}")
    check(loss1 == Fraction(17, 216), f"loss(5,7,13,19)={loss1}")
    cov_Tp = 1 - (1 - cov1) * (1 - Fraction(1, 11))
    loss_Tp = (s1 + Fraction(1, 11)) - cov_Tp
    check(cov_Tp == Fraction(623, 1188) and loss_Tp == Fraction(145, 1188), f"T' mismatch: {cov_Tp}, {loss_Tp}")
    print(f"T'={{5,7,13,19,23}} (CRT): max_cov<={cov_Tp}, loss>={loss_Tp} ({float(loss_Tp):.9f})")

    print("\n=== [2] EXPLICIT 5-PRIME COUNTEREXAMPLE TO W37-S3 JAMISON 5/9 STEP (L=166,320) ===")
    L0 = 166320
    s_step = L0 // 5
    five_primes = [41, 661, 2161, 2521, 13441]
    covered_points = set()
    for r, p in enumerate(five_primes):
        check(pow(2, L0, p) == 1 and pow(3, L0, p) == 1, f"p={p} not in G(166320)")
        w2 = pow(2, s_step, p)
        w3 = pow(3, s_step, p)
        check(w2 != 1 and pow(w2, 5, p) == 1 and w3 == 1, f"p={p} not slope (1,0) on 5x5 fibre")
        # Set -m === w2^r (mod p) via CRT; then 2^(u*s)*3^(v*s) === -m (mod p) iff u === r (mod 5)
        target = pow(w2, r, p)
        for u in range(5):
            for v in range(5):
                if (pow(w2, u, p) * pow(w3, v, p)) % p == target:
                    covered_points.add((u, v))
    check(len(covered_points) == 25, f"Expected 25/25 fibre points covered, got {len(covered_points)}")
    print(f"5 primes {five_primes} cover {len(covered_points)}/25 points of AG(2,5) fibre via CRT => 5/9 Jamison bound REFUTED!")

    print("\n=== [3] GAP-FREE MANDATORY-OVERLAP AUDIT ON ALL 10 WAVE 36 SURVIVORS ===")
    targets = [
        (166320, 72, Fraction(198137, 166320), "T'", False),
        (277200, 81, Fraction(335017, 277200), "T'", False),
        (360360, 82, Fraction(410933, 360360), "T'", False),
        (480480, 76, Fraction(176367, 160160), "T", True),
        (540540, 82, Fraction(148483, 135135), "T'", True),
        (600600, 84, Fraction(88057, 85800), "T", True),
        (720720, 99, Fraction(900149, 720720), "T'", False),
        (864864, 80, Fraction(886547, 864864), "T'", True),
        (960960, 83, Fraction(1061779, 960960), "T", True),
        (1081080, 109, Fraction(13891, 11880), "T'", False),
    ]
    elim_count = 0
    for L, exp_n, exp_sum, t_name, exp_elim in targets:
        _, primes = factor_G(L)
        check(len(primes) == exp_n, f"L={L}: n={len(primes)} != {exp_n}")
        tot = sum(Fraction(1, e_of_p(p)) for p in primes)
        check(tot == exp_sum, f"L={L}: sum={tot} != {exp_sum}")
        # Check subset membership
        t_set = {5, 7, 13, 23} if t_name == "T" else {5, 7, 13, 19, 23}
        check(t_set.issubset(set(primes)), f"L={L}: {t_name} not subset of primes")
        loss_val = loss_T if t_name == "T" else loss_Tp
        max_cov_upper = tot - loss_val
        deficit = 1 - max_cov_upper
        is_elim = deficit > 0
        check(is_elim == exp_elim, f"L={L}: elim={is_elim} != {exp_elim}")
        if is_elim:
            elim_count += 1
        status = "ELIMINATED (TRUE, ZERO-GAP)" if is_elim else "SURVIVES"
        print(f"L={L:7d} | n={len(primes):3d} | sum={str(tot):14s} | {t_name:2s} | max_cov<={float(max_cov_upper):.6f} | deficit={str(deficit):16s} ({float(deficit):+.6f}) | {status}")

    check(elim_count == 5, f"Expected 5 new unconditional eliminations, got {elim_count}")
    print("\nPASS: verify_w37_mandatory_overlap_and_jamison_counterexample.py (5/10 unconditionally eliminated, 5/9 Jamison refuted)")


if __name__ == "__main__":
    main()
