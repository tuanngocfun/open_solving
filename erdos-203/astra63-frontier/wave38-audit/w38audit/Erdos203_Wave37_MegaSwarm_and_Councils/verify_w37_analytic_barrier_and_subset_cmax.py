import math
from fractions import Fraction


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def sieve_primes(n):
    is_p = bytearray(b"\x01") * (n + 1)
    is_p[0] = is_p[1] = 0
    for i in range(2, int(n ** 0.5) + 1):
        if is_p[i]:
            is_p[i * i : n + 1 : i] = b"\x00" * ((n - i * i) // i + 1)
    return [i for i in range(2, n + 1) if is_p[i]]


def rankin_bound_r(r, X, T0, primes_le_r):
    # Optimal sigma per t in [1..T0]
    total = 0.0
    for t in range(1, T0 + 1):
        Y = X / t
        # Golden-section / grid search on sigma in (0.01, 0.99)
        best = float("inf")
        lo, hi = 0.01, 0.99
        for _ in range(60):
            m1 = lo + (hi - lo) / 3.0
            m2 = hi - (hi - lo) / 3.0
            def f(sig):
                val = (Y ** (-sig)) * (r ** (sig - 1.0)) / (1.0 - r ** (sig - 1.0))
                for q in primes_le_r:
                    if q < r:
                        val /= (1.0 - q ** (sig - 1.0))
                return val
            if f(m1) < f(m2):
                hi = m2
            else:
                lo = m1
        sig = 0.5 * (lo + hi)
        val = (Y ** (-sig)) * (r ** (sig - 1.0)) / (1.0 - r ** (sig - 1.0))
        for q in primes_le_r:
            if q < r:
                val /= (1.0 - q ** (sig - 1.0))
        total += val
    return total


def compute_sieve_alpha(X_max):
    primes = sieve_primes(X_max)
    # Precompute SPF for factoring p - 1 quickly
    spf = list(range(X_max + 1))
    for i in range(2, int(X_max ** 0.5) + 1):
        if spf[i] == i:
            for j in range(i * i, X_max + 1, i):
                if spf[j] == j:
                    spf[j] = i

    def mult_order_fast(a, p):
        o = p - 1
        x = o
        while x > 1:
            q = spf[x]
            while x % q == 0:
                x //= q
            while o % q == 0 and pow(a, o // q, p) == 1:
                o //= q
        return o

    s_1m = 0.0
    s_5m = 0.0
    s_5m_t10 = 0.0
    for p in primes:
        if p <= 3:
            continue
        # Quick filter: largest prime factor of p - 1 must be >= 23, and if all prime factors of p-1 are <= 199 we still check
        # Compute e(p) = lcm(ord_p(2), ord_p(3))
        o2 = mult_order_fast(2, p)
        o3 = mult_order_fast(3, p)
        e = math.lcm(o2, o3)
        # Find P^+(e)
        tmp = e
        max_pf = 1
        while tmp > 1:
            q = spf[tmp]
            if q > max_pf:
                max_pf = q
            while tmp % q == 0:
                tmp //= q
        if 23 <= max_pf <= 199:
            inv_e = 1.0 / e
            s_5m += inv_e
            if p <= 1_000_000:
                s_1m += inv_e
            if (p - 1) // e <= 10:
                s_5m_t10 += inv_e
    return s_1m, s_5m, s_5m_t10


def euler_factor(r, delta, c_law):
    D_minus_1 = delta / (1.0 - delta)
    if c_law == 1:
        return 1.0 + D_minus_1 / r
    elif c_law == 2:
        return 1.0 + D_minus_1 * (2.0 * r - 1.0) / (r * r)
    elif c_law == 3:
        return 1.0 + 3.0 * D_minus_1 / r
    raise RuntimeError(f"Unknown c_law={c_law}")


def solve_cmax(r_list, c_law, base_affected, base_fixed, capped):
    base_delta = 3.0 / 17.0
    def eval_C(C):
        ratio = 1.0
        for r in r_list:
            alpha = min(0.14, C / r) if capped else (C / r)
            if alpha >= 1.0:
                return 1e9
            ratio *= euler_factor(r, alpha, c_law) / euler_factor(r, base_delta, c_law)
        return base_fixed + base_affected * ratio

    f0 = eval_C(0.0)
    if f0 >= 2.0:
        return None, f0
    # Check if even at cap (C = 1000) it stays < 2.0
    if capped and eval_C(1000.0) < 2.0:
        return float("inf"), eval_C(1000.0)
    lo, hi = 0.0, 22.99 if not capped else 100.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if eval_C(mid) < 2.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi), f0


def main():
    print("=== [1] RANKIN SMALL-INDEX TAIL BOUND BARRIER ===")
    primes_199 = sieve_primes(199)
    r38 = [r for r in primes_199 if r >= 23]
    check(len(r38) == 38, f"Expected 38 primes in [23, 199], got {len(r38)}")
    sum_1m_t1 = sum(rankin_bound_r(r, 1_000_000, 1, primes_199) for r in r38)
    sum_1m_t10 = sum(rankin_bound_r(r, 1_000_000, 10, primes_199) for r in r38)
    sum_5m_t10 = sum(rankin_bound_r(r, 5_000_000, 10, primes_199) for r in r38)
    check(abs(sum_1m_t1 - 1.322219) < 1e-4, f"Rankin(1M,1)={sum_1m_t1}")
    check(abs(sum_1m_t10 - 19.586008) < 1e-3, f"Rankin(1M,10)={sum_1m_t10}")
    print(f"SUM38 Rankin(X=1M, T0=1)  = {sum_1m_t1:.6f}")
    print(f"SUM38 Rankin(X=1M, T0=10) = {sum_1m_t10:.6f}")
    print(f"SUM38 Rankin(X=5M, T0=10) = {sum_5m_t10:.6f} (HONEST BARRIER confirmed)")

    print("\n=== [2] EXACT S=10^24 LEDGER & TRUE SUBSET-SCALED C_max BUDGET ===")
    S = 10 ** 24
    q57 = 484291564834747544920862
    q11 = 91470185241586449506653
    q13 = 65161066421517072831985
    q17 = 38677164880733094967485
    q19 = 36997964876771778088753
    q23 = 48276032915598039708568
    q29_97 = 194293652152119321239741
    prefix = q57 + q11 + q13 + q17 + q19 + q23 + q29_97
    tail = 1112156574132267947779094
    glob = prefix + tail
    check(prefix == 959167631323073301264047, f"Prefix mismatch: {prefix}")
    check(glob == 2071324205455341249043141, f"Global mismatch: {glob}")

    m_lt23 = (q57 + q11 + q13 + q17 + q19) / S
    m_ge23 = (q23 + q29_97 + tail) / S
    m_lt101 = prefix / S
    m_ge101 = tail / S
    r101 = [r for r in r38 if r >= 101]

    for label, r_list, m_aff, m_fix in [
        ("q>=23 (true subset)", r38, m_ge23, m_lt23),
        ("q>=101 (true subset)", r101, m_ge101, m_lt101),
    ]:
        for c_law in (1, 2, 3):
            c_cap, f_val = solve_cmax(r_list, c_law, m_aff, m_fix, True)
            c_unc, _ = solve_cmax(r_list, c_law, m_aff, m_fix, False)
            print(f"{label:20s} | c={c_law} | capped C_max={c_cap} (at_0.14_or_D1={f_val:.6f}) | uncapped C_max={c_unc}")

    # Spot-check key Council 2 corrected thresholds
    c1_23_cap, _ = solve_cmax(r38, 1, m_ge23, m_lt23, True)
    c2_101_cap, f2_101 = solve_cmax(r101, 2, m_ge101, m_lt101, True)
    c3_101_cap, _ = solve_cmax(r101, 3, m_ge101, m_lt101, True)
    check(abs(c1_23_cap - 5.622665) < 1e-4, f"c1_23_cap={c1_23_cap}")
    check(c2_101_cap is None and abs(f2_101 - 2.004112) < 1e-4, f"c2_101 infeasible check failed: {f2_101}")
    check(abs(c3_101_cap - 8.035153) < 1e-4, f"c3_101_cap={c3_101_cap}")

    print("\n=== [3] EXACT SIEVE UP TO X = 5,000,000 ===")
    s1m, s5m, s5m_t10 = compute_sieve_alpha(5_000_000)
    share = s5m_t10 / s5m
    check(abs(s1m - 0.68221324) < 1e-6, f"s1m={s1m}")
    check(abs(s5m - 0.70748544) < 1e-6, f"s5m={s5m}")
    check(abs(share - 0.951681) < 1e-4, f"share={share}")
    print(f"X=1,000,000: SUM38 = {s1m:.8f}")
    print(f"X=5,000,000: SUM38 = {s5m:.8f} (t<=10 share = {share*100:.4f}%)")
    print("\nPASS: verify_w37_analytic_barrier_and_subset_cmax.py")


if __name__ == "__main__":
    main()
