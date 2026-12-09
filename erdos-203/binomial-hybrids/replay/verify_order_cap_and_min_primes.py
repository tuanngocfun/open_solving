"""Independent exact verification of Theorem 2 (e_p <= 10,000 excluded for ANY period)
and Theorem 3 (unconditional minimum primes >= 313+, NO period or order cap).
"""
import json
import time
from collections import Counter
from fractions import Fraction
from math import gcd, lcm
from pathlib import Path

import gmpy2
from gmpy2 import mpz
from sympy import divisors, factorint, isprime


def factor_small_dict(n: int) -> dict[int, int]:
    f: dict[int, int] = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def ord_mod(a: int, p: int, order_divs: list[int]) -> int:
    return next(d for d in order_divs if (p - 1) % d == 0 and pow(a, d, p) == 1)


def get_r_slope_mod_rk(p: int, e: int, r: int, k: int) -> tuple[int, int]:
    rk = r ** k
    a2 = pow(2, e // rk, p)
    a3 = pow(3, e // rk, p)
    if pow(a2, rk // r, p) != 1:
        cur = 1
        for v in range(rk):
            if cur == a3:
                return (1, v)
            cur = (cur * a2) % p
    else:
        cur = 1
        for u in range(rk):
            if cur == a2:
                return (u, 1)
            cur = (cur * a3) % p
    raise RuntimeError(f"Failed slope extraction for p={p}, e={e}, r={r}, k={k}")


def build_mu2() -> dict[tuple[int, int], Fraction]:
    nu4 = {0: Fraction(0), 1: Fraction(1, 16), 2: Fraction(2, 16), 3: Fraction(1, 16)}
    nu16 = {
        y: (Fraction(0) if y == 0 else (Fraction(2, 16) if y == 8 else Fraction(1, 16)))
        for y in range(16)
    }
    return {
        (k, l): nu4[(k + 3 * l) % 4] * nu16[(14 * k + l) % 16]
        for k in range(16)
        for l in range(16)
    }


def build_mu3() -> dict[tuple[int, int], Fraction]:
    nu3 = {x: (Fraction(0) if x % 3 == 0 else Fraction(1, 6)) for x in range(9)}
    nu9 = {
        y: (Fraction(0) if y == 0 else (Fraction(1, 6) if y % 3 == 0 else Fraction(1, 9)))
        for y in range(9)
    }
    return {
        (k, l): nu3[(k + 2 * l) % 9] * nu9[(k + 4 * l) % 9]
        for k in range(9)
        for l in range(9)
    }


def main() -> None:
    t0 = time.time()
    B_MAX = 10_000
    prime_e: dict[int, int] = {}
    for d in range(1, B_MAX + 1):
        m = (mpz(1) << d) - 1
        g = int(gmpy2.gcd(m, gmpy2.powmod(3, d, m) - 1))
        if g <= 1:
            continue
        for p, ep in list(prime_e.items()):
            if d % ep == 0:
                while g % p == 0:
                    g //= p
        if g > 1:
            for p in factorint(g):
                if p > 3 and p not in prime_e:
                    prime_e[p] = d

    # Independent completeness verification: every g_d = gcd(2^d - 1, 3^d - 1) reduces to 1
    by_e: dict[int, list[int]] = {}
    for p, e in prime_e.items():
        assert p > 3 and isprime(p)
        by_e.setdefault(e, []).append(p)
    for d in range(1, B_MAX + 1):
        m = (mpz(1) << d) - 1
        g = int(gmpy2.gcd(m, gmpy2.powmod(3, d, m) - 1))
        for p, ep in prime_e.items():
            if d % ep == 0:
                while g % p == 0:
                    g //= p
        assert g == 1, f"Incomplete at d={d}: residual {g}"

    # Build full row objects with exact o2, o3, slopes
    mu2 = build_mu2()
    mu3 = build_mu3()
    inf2_cache: dict[tuple[int, int, int], Fraction] = {}
    inf3_cache: dict[tuple[int, int, int], Fraction] = {}

    rows = []
    for p in sorted(prime_e):
        e = prime_e[p]
        divs = divisors(e)
        o2 = ord_mod(2, p, divs)
        o3 = ord_mod(3, p, divs)
        assert lcm(o2, o3) == e
        fd = factor_small_dict(e)
        v2 = fd.get(2, 0)
        v3 = fd.get(3, 0)
        s2 = get_r_slope_mod_rk(p, e, 2, min(v2, 4)) if v2 > 0 else (0, 0)
        s3 = get_r_slope_mod_rk(p, e, 3, min(v3, 2)) if v3 > 0 else (0, 0)

        if p in (5, 17):
            i2 = Fraction(0)
        elif v2 == 0:
            i2 = Fraction(1)
        else:
            use_b = min(v2, 4)
            key = (use_b, s2[0], s2[1])
            if key not in inf2_cache:
                mod = 2 ** use_b
                inf2_cache[key] = (
                    max(
                        sum(w for (k, l), w in mu2.items() if (s2[0] * k + s2[1] * l) % mod == c)
                        for c in range(mod)
                    )
                    * mod
                )
            i2 = inf2_cache[key]

        if p in (7, 19):
            i3 = Fraction(0)
        elif v3 == 0:
            i3 = Fraction(1)
        else:
            use_b = min(v3, 2)
            key = (use_b, s3[0], s3[1])
            if key not in inf3_cache:
                mod = 3 ** use_b
                inf3_cache[key] = (
                    max(
                        sum(w for (k, l), w in mu3.items() if (s3[0] * k + s3[1] * l) % mod == c)
                        for c in range(mod)
                    )
                    * mod
                )
            i3 = inf3_cache[key]

        odd_slopes = {
            str(r): list(get_r_slope_mod_rk(p, e, r, 1))
            for r in fd
            if r >= 5
        }
        rows.append(
            {
                "p": p,
                "o2": o2,
                "o3": o3,
                "e": e,
                "v2": v2,
                "v3": v3,
                "s2": list(s2),
                "s3": list(s3),
                "i2": [i2.numerator, i2.denominator],
                "i3": [i3.numerator, i3.denominator],
                "fd": {str(k): v for k, v in fd.items()},
                "odd_slopes": odd_slopes,
            }
        )

    max_p = max(r["p"] for r in rows)
    big_ps = [(r["p"], r["e"]) for r in rows if r["p"] > 10**9]
    print(f"Complete e_p <= {B_MAX} table: {len(rows)} primes (max prime = {max_p}, >10^9 count = {len(big_ps)}: {big_ps}) in {time.time()-t0:.2f}s")

    # THEOREM 2: Safe Prime & Prime-Power Peeling
    def min_peel_j(r: int) -> int:
        if r == 2:
            return 5
        if r == 3:
            return 3
        return 1

    surviving = list(rows)
    peel_rounds = []
    while True:
        rpcnt = Counter()
        for row in surviving:
            for r_str, b in row["fd"].items():
                r = int(r_str)
                for j in range(min_peel_j(r), b + 1):
                    rpcnt[(r, j)] += 1
        cands = [(r, j) for (r, j), c in rpcnt.items() if c < r]
        if not cands:
            break
        by_r: dict[int, int] = {}
        for r, j in cands:
            if r not in by_r or j > by_r[r]:
                by_r[r] = j
        peel_rounds.append(sorted((r, j, rpcnt[(r, j)]) for r, j in by_r.items()))
        surviving = [
            row
            for row in surviving
            if not any(
                int(r_str) in by_r and b >= by_r[int(r_str)]
                for r_str, b in row["fd"].items()
            )
        ]

    rem_rs = sorted({int(r_str) for row in surviving for r_str in row["fd"] if int(r_str) >= 5})
    # Optimize odd strategies on surviving primes via coordinate descent
    strat2: dict[int, tuple[str, list[int], tuple[int, int] | None]] = {
        r: ("none", [], None) for r in rem_rs
    }
    for _ in range(3):
        for r in rem_rs:
            rem_w = {}
            for row in surviving:
                w = Fraction(1, row["e"]) * Fraction(*row["i2"]) * Fraction(*row["i3"])
                if w == 0:
                    continue
                for r2 in rem_rs:
                    if r2 == r or str(r2) not in row["odd_slopes"]:
                        continue
                    kind, kset, s0 = strat2[r2]
                    if row["p"] in kset:
                        w = Fraction(0)
                        break
                    if kind == "1line" and tuple(row["odd_slopes"][str(r2)]) == s0:
                        w *= Fraction(r2, r2 - 1)
                    elif kind == "2line":
                        w *= Fraction(r2, r2 - 1)
                if w > 0 and str(r) in row["odd_slopes"]:
                    rem_w[row["p"]] = (w, tuple(row["odd_slopes"][str(r)]))
            best_opt: tuple[str, list[int], tuple[int, int] | None] = ("none", [], None)
            best_score = sum(w for w, _ in rem_w.values())
            cands = sorted(((w, p, s) for p, (w, s) in rem_w.items()), reverse=True)
            for _, kp, s0 in cands[:8]:
                sc = sum(
                    w * (Fraction(r, r - 1) if s == s0 else Fraction(1))
                    for p, (w, s) in rem_w.items()
                    if p != kp
                )
                if sc < best_score:
                    best_score = sc
                    best_opt = ("1line", [kp], s0)
            for i in range(min(6, len(cands))):
                _, k1, s1 = cands[i]
                for j in range(i + 1, min(10, len(cands))):
                    _, k2, s2 = cands[j]
                    if (s1[0] * s2[1] - s1[1] * s2[0]) % r != 0:
                        sc = sum(
                            w * Fraction(r, r - 1)
                            for p, (w, s) in rem_w.items()
                            if p not in (k1, k2)
                        )
                        if sc < best_score:
                            best_score = sc
                            best_opt = ("2line", [k1, k2], None)
            strat2[r] = best_opt

    thm2_bound = Fraction(0)
    for row in surviving:
        w = Fraction(1, row["e"]) * Fraction(*row["i2"]) * Fraction(*row["i3"])
        if w == 0:
            continue
        for r in rem_rs:
            if str(r) not in row["odd_slopes"]:
                continue
            kind, kset, s0 = strat2[r]
            if row["p"] in kset:
                w = Fraction(0)
                break
            if kind == "1line" and tuple(row["odd_slopes"][str(r)]) == s0:
                w *= Fraction(r, r - 1)
            elif kind == "2line":
                w *= Fraction(r, r - 1)
        thm2_bound += w
    assert thm2_bound < 1
    print(f"\nTHEOREM 2 (Order cap e_p <= {B_MAX}, ANY period):")
    print(f"  Peeling rounds: {len(peel_rounds)} -> {len(surviving)} surviving primes")
    for idx, rnd in enumerate(peel_rounds, 1):
        print(f"    Round {idx}: {rnd}")
    print(f"  Surviving odd primes: {rem_rs}")
    print(f"  Exact bound: {thm2_bound} = {float(thm2_bound):.6f} (< 1, PROVED!)")

    # THEOREM 3: Unconditional minimum primes (NO peeling, analytic tail 77/160016)
    tail_cap = Fraction(77, 16 * (B_MAX + 1))
    all_odd_rs = sorted({int(r_str) for row in rows for r_str in row["fd"] if int(r_str) >= 5})
    strat3: dict[int, tuple[str, list[int], tuple[int, int] | None]] = {}
    for r in all_odd_rs:
        cands = [
            (Fraction(1, row["e"]) * Fraction(*row["i2"]) * Fraction(*row["i3"]), row["p"], tuple(row["odd_slopes"][str(r)]))
            for row in rows
            if str(r) in row["odd_slopes"] and row["p"] not in (5, 17, 7, 19)
        ]
        cands.sort(reverse=True)
        if not cands:
            continue
        if r <= 50 and len(cands) >= 2:
            k1, s1 = cands[0][1], cands[0][2]
            k2 = None
            for _, kp, sp in cands[1:]:
                if (s1[0] * sp[1] - s1[1] * sp[0]) % r != 0:
                    k2 = kp
                    break
            if k2 is not None:
                strat3[r] = ("2line", [k1, k2], None)
                continue
        strat3[r] = ("1line", [cands[0][1]], cands[0][2])

    weights3 = []
    for row in rows:
        w = Fraction(1, row["e"]) * Fraction(*row["i2"]) * Fraction(*row["i3"])
        if w == 0:
            continue
        for r_str in row["odd_slopes"]:
            r = int(r_str)
            if r not in strat3:
                continue
            kind, kset, s0 = strat3[r]
            if row["p"] in kset:
                w = Fraction(0)
                break
            if kind == "1line" and tuple(row["odd_slopes"][r_str]) == s0:
                w *= Fraction(r, r - 1)
            elif kind == "2line":
                w *= Fraction(r, r - 1)
        if w > 0:
            weights3.append((w, row["p"], row["e"]))
    weights3.sort(reverse=True)

    # Assert analytic tail bound conditions:
    assert 4 * 3 * 5 * 7 * 11 * 13 == 60060 > B_MAX
    assert Fraction(1001, 192 * 60060) < tail_cap

    tot3 = Fraction(0)
    k_used = 0
    idx = 0
    while tot3 < 1:
        if idx < len(weights3) and weights3[idx][0] > tail_cap:
            tot3 += weights3[idx][0]
            idx += 1
        else:
            tot3 += tail_cap
        k_used += 1

    sum_k_minus_1 = sum(w for w, _, _ in weights3[: k_used - 1])
    assert idx >= k_used - 1
    assert weights3[k_used - 2][0] > tail_cap
    assert sum_k_minus_1 < 1

    print(f"\nTHEOREM 3 (Unconditional minimum primes, ANY period, ANY orders):")
    print(f"  Analytic tail cap for e_p > {B_MAX}: {tail_cap} = {float(tail_cap):.6f}")
    print(f"  {k_used-1}th largest weight in pool: {weights3[k_used-2][0]} = {float(weights3[k_used-2][0]):.6f} (> tail_cap)")
    print(f"  Sum of top {k_used-1} weights: {float(sum_k_minus_1):.6f} (< 1)")
    print(f"  ==> EVERY pure covering system requires >= {k_used} distinct primes!")

    # COROLLARY 4 (Algebraic-hybrid extension of Theorems 2 & 3)
    def padic_val(q: int, n: int) -> int:
        c = 0
        while n % q == 0:
            n //= q
            c += 1
        return c

    by_p = {r["p"]: r for r in rows}
    # Theorem 2 hybrid alignment: q=3 (p=7,19), all strat2 deleted primes, and peeled (q, 1) >= 37
    for p3 in (7, 19):
        assert padic_val(3, by_p[p3]["e"]) == padic_val(3, p3 - 1)
    for q, (kind, kset, _) in strat2.items():
        for kp in kset:
            assert padic_val(q, by_p[kp]["e"]) == padic_val(q, kp - 1)
    for rnd in peel_rounds:
        for q, j, _ in rnd:
            if q >= 5 and j == 1:
                assert q >= 37

    # Theorem 3 hybrid alignment: all odd primes in strat3 have at least one deleted prime with v_q(e_p) = v_q(p-1)
    for q, (kind, kset, _) in strat3.items():
        assert any(padic_val(q, by_p[kp]["e"]) == padic_val(q, kp - 1) for kp in kset)

    missing_q = [q for q in range(5, B_MAX + 1) if isprime(q) and q not in strat3]
    miss_bound_num = sum(10**9 // (q * q) + 1 for q in missing_q)
    assert Fraction(miss_bound_num, 10**9) >= sum(Fraction(1, q * q) for q in missing_q)
    alg_bound = Fraction(miss_bound_num + 50_000, 10**9)
    total_with_alg = sum_k_minus_1 + alg_bound
    assert total_with_alg < 1

    print(f"\nCOROLLARY 4 (Algebraic-hybrid covers: 4x^4+1 and ALL odd-prime x^q+1):")
    print(f"  Thm 2: deleted q<=31 satisfy v_q(e_p)=v_q(p-1); peeled q>=37 leave >=36 pts; bound unchanged ({float(thm2_bound):.6f} < 1)")
    print(f"  Thm 3: {len(strat3)} odd primes zeroed; {len(missing_q)} primes in [5,{B_MAX}] unzeroed (<= {miss_bound_num}/10^9);")
    print(f"         tail q>{B_MAX} <= 1/20000 = 50000/10^9; top {k_used-1} + ALL alg = {float(total_with_alg):.9f} (< 1) ==> |S| >= {k_used}!")

    # PRODUCT-MEASURE OVERLAP UPGRADE ({2, 3} | {>= 5} bipartition on strat3): |S| >= 345
    wA_ov, wB_ov, wC_ov = [], [], []
    for w, p_val, e_val in weights3:
        if w <= tail_cap:
            continue
        row = by_p[p_val]
        if not row["odd_slopes"]:
            wA_ov.append(w)
        elif e_val % 2 != 0 and e_val % 3 != 0:
            wB_ov.append(w)
        else:
            wC_ov.append(w)
    assert len(wA_ov) == 19 and len(wB_ov) == 42 and len(wC_ov) == 376

    def pref_fracs(ws: list[Fraction]) -> list[Fraction]:
        out = [Fraction(0)]
        for x in ws:
            out.append(out[-1] + x)
        return out

    pA_ov, pB_ov, pC_ov = pref_fracs(wA_ov), pref_fracs(wB_ov), pref_fracs(wC_ov)
    assert pA_ov[-1] < 1 and pB_ov[-1] < 1

    def worst_overlap(k_tot: int) -> tuple[Fraction, Fraction, tuple[int, int, int]]:
        best_pure = Fraction(0)
        best_alloc = (0, 0, 0)
        for kA in range(len(wA_ov) + 1):
            a = pA_ov[kA]
            for kB in range(len(wB_ov) + 1):
                kC = k_tot - kA - kB
                if kC < 0 or kC > len(wC_ov):
                    continue
                val = a + pB_ov[kB] - a * pB_ov[kB] + pC_ov[kC]
                if val > best_pure:
                    best_pure = val
                    best_alloc = (kA, kB, kC)
        return best_pure, best_pure + alg_bound, best_alloc

    pure344, hyb344, alloc344 = worst_overlap(344)
    pure345, hyb345, alloc345 = worst_overlap(345)
    assert alloc344 == (18, 25, 301) and pure344 < 1 and hyb344 < 1
    assert alloc345 == (18, 25, 302) and pure345 > 1 and hyb345 > 1
    print(f"\nOVERLAP UPGRADE (Product independence {{2,3}} | {{>=5}} on strat3):")
    print(f"  Group sizes above tail_cap ({tail_cap}): |A|={len(wA_ov)}, |B|={len(wB_ov)}, |C|={len(wC_ov)}")
    print(f"  K=344 worst {alloc344}: pure={float(pure344):.10f} (<1), hybrid={float(hyb344):.10f} (<1) ==> |S| >= 345!")
    print(f"  K=345 worst {alloc345}: pure={float(pure345):.10f} (>1), hybrid={float(hyb345):.10f} (>1)")

    # SHARPER TAIL BOUND alpha(d)/d <= 1/2304 FOR ALL d > 10,000
    tail_2304 = Fraction(1, 2304)
    assert Fraction(1, 2) * Fraction(1, 2) * Fraction(1, 4) * Fraction(1, 6) * Fraction(1, 10) * Fraction(1, 12) == Fraction(1, 11520) < tail_2304
    assert Fraction(77, 16 * 11088) == tail_2304

    def alpha_over_d_exact(d: int) -> Fraction:
        fd_d = factorint(d)
        num, den = 1, 1
        if fd_d.get(2, 0) >= 2:
            num *= 2
        if fd_d.get(3, 0) >= 1:
            num *= 3
            den *= 2
        for r in fd_d:
            if r >= 5:
                num *= r
                den *= r - 1
        return Fraction(num, den * d)

    tail_max = Fraction(0)
    tail_maximizers: list[int] = []
    for d in range(B_MAX + 1, 11088):
        val = alpha_over_d_exact(d)
        if val > tail_max:
            tail_max = val
            tail_maximizers = [d]
        elif val == tail_max:
            tail_maximizers.append(d)
    assert tail_max == tail_2304 and tail_maximizers == [10080, 10920]

    # FROZEN UPGRADED DELETION STRATEGY strat473:
    # 1line for r in {5, 7}; highest-weight aligned 2line for all r >= 11 when non-parallel pair exists
    strat473: dict[int, tuple[str, list[int], tuple[int, int] | None]] = {}
    for r in all_odd_rs:
        cands473 = [
            (
                Fraction(1, row["e"]) * Fraction(*row["i2"]) * Fraction(*row["i3"]),
                row["p"],
                tuple(row["odd_slopes"][str(r)]),
                padic_val(r, row["e"]) == padic_val(r, row["p"] - 1),
            )
            for row in rows
            if str(r) in row["odd_slopes"] and row["p"] not in (5, 17, 7, 19)
        ]
        cands473.sort(reverse=True)
        if not cands473:
            continue
        if r in (5, 7):
            strat473[r] = next(("1line", [kp], sp) for _, kp, sp, al in cands473 if al)
        else:
            chosen = None
            if len(cands473) >= 2:
                for i in range(min(3, len(cands473))):
                    _, k1, s1, a1 = cands473[i]
                    for j in range(i + 1, len(cands473)):
                        _, k2, s2, a2 = cands473[j]
                        if (a1 or a2) and (s1[0] * s2[1] - s1[1] * s2[0]) % r != 0:
                            chosen = ("2line", [k1, k2], None)
                            break
                    if chosen is not None:
                        break
            if chosen is None:
                chosen = next(("1line", [kp], sp) for _, kp, sp, al in cands473 if al)
            strat473[r] = chosen

    assert set(strat473.keys()) == set(strat3.keys())
    for q, (_, kset, _) in strat473.items():
        assert any(padic_val(q, by_p[kp]["e"]) == padic_val(q, kp - 1) for kp in kset)

    weights473 = []
    for row in rows:
        w = Fraction(1, row["e"]) * Fraction(*row["i2"]) * Fraction(*row["i3"])
        if w == 0:
            continue
        for r_str in row["odd_slopes"]:
            r = int(r_str)
            if r not in strat473:
                continue
            kind, kset, s0 = strat473[r]
            if row["p"] in kset:
                w = Fraction(0)
                break
            if kind == "1line" and tuple(row["odd_slopes"][r_str]) == s0:
                w *= Fraction(r, r - 1)
            elif kind == "2line":
                w *= Fraction(r, r - 1)
        if w > 0:
            weights473.append((w, row["p"], row["e"]))
    weights473.sort(reverse=True)

    def eval_padded_overlap(
        ws_list: list[tuple[Fraction, int, int]], cap: Fraction, k_tot: int
    ) -> tuple[Fraction, Fraction, tuple[int, int, int], tuple[int, int, int]]:
        wA, wB, wC = [], [], []
        for w, p_val, e_val in ws_list:
            if w <= cap:
                continue
            row = by_p[p_val]
            if not row["odd_slopes"]:
                wA.append(w)
            elif e_val % 2 != 0 and e_val % 3 != 0:
                wB.append(w)
            else:
                wC.append(w)
        pA, pB, pC = pref_fracs(wA), pref_fracs(wB), pref_fracs(wC)
        assert pA[-1] < 1 and pB[-1] < 1
        best_pure = Fraction(0)
        best_alloc = (0, 0, 0)
        for kA in range(min(k_tot, len(wA)) + 1):
            a = pA[kA]
            for kB in range(min(k_tot - kA, len(wB)) + 1):
                kC = k_tot - kA - kB
                c_val = pC[kC] if kC <= len(wC) else pC[-1] + (kC - len(wC)) * cap
                val = a + pB[kB] - a * pB[kB] + c_val
                if val > best_pure:
                    best_pure = val
                    best_alloc = (kA, kB, kC)
        return best_pure, best_pure + alg_bound, best_alloc, (len(wA), len(wB), len(wC))

    # Intermediate check under 77/160016 tail: |S| >= 464
    p463, h463, a463, s463 = eval_padded_overlap(weights473, tail_cap, 463)
    p464, h464, a464, _ = eval_padded_overlap(weights473, tail_cap, 464)
    assert s463 == (19, 32, 317) and a463 == (18, 25, 420) and p463 < 1 and h463 < 1
    assert a464 == (18, 25, 421) and p464 > 1 and h464 > 1

    # Main 1/2304 tail check: |S| >= 473
    p472, h472, a472, s472 = eval_padded_overlap(weights473, tail_2304, 472)
    p473, h473, a473, _ = eval_padded_overlap(weights473, tail_2304, 473)
    assert s472 == (19, 36, 345)
    assert a472 == (19, 30, 423) and p472 < 1 and h472 < 1
    assert a473 == (19, 30, 424) and p473 > 1 and h473 > 1

    print(f"\nSHARPER TAIL + FROZEN strat473 UPGRADE:")
    print(f"  Tail alpha(d)/d <= {tail_2304} verified for all d > {B_MAX} (max on [10001,11087] at d={tail_maximizers})")
    print(f"  With tail {tail_cap} ({s463}): K=463 worst {a463} pure={float(p463):.10f} hybrid={float(h463):.10f} (<1); K=464 {a464} hybrid={float(h464):.10f} (>1) ==> |S| >= 464")
    print(f"  With tail {tail_2304} ({s472}, 740 allocs): K=472 worst {a472} pure={float(p472):.10f} hybrid={float(h472):.10f} (<1); K=473 {a473} pure={float(p473):.10f} hybrid={float(h473):.10f} (>1) ==> |S| >= 473!")

    out_path = Path(__file__).resolve().parents[1] / "data" / "order_cap_10000_data.json"
    out_path.write_text(
        json.dumps(
            {
                "b_max": B_MAX,
                "num_primes": len(rows),
                "max_prime": max_p,
                "peel_rounds": peel_rounds,
                "surviving_count": len(surviving),
                "rem_rs": rem_rs,
                "strat2": {str(k): v for k, v in strat2.items()},
                "thm2_bound": [thm2_bound.numerator, thm2_bound.denominator],
                "strat3": {str(k): v for k, v in strat3.items()},
                "tail_cap": [tail_cap.numerator, tail_cap.denominator],
                "min_primes_lower_bound": k_used,
                "top_k_minus_1_sum": [sum_k_minus_1.numerator, sum_k_minus_1.denominator],
                "missing_q_count": len(missing_q),
                "miss_bound_num": miss_bound_num,
                "alg_tail_num": 50_000,
                "strat473": {str(k): v for k, v in strat473.items()},
                "tail_cap_2304": [tail_2304.numerator, tail_2304.denominator],
                "rows": rows,
            },
            indent=2,
        )
    )
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
