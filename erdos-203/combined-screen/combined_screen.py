"""Combined exact-rational pool screening for Erdős #203 (Astra lifting + r-primary + safe peeling).

Implements Astra 6.2's four instructions for screening finite prime pools S subset P_{>3}:
  1. Exact lifting sums L19 (base N_19) and L_Thm2 (base M_Thm2 = lcm{e_p : e_p <= 10,000}),
     including primes with e_p > 10,000 dividing M_Thm2 (weight 1), rejecting strictly on < 1.
  2. Certified weighted bounds: W19 (fixed Theorem 1 base measure extended uniformly over shifts)
     and W_peel (freshly certified Lemma 4 safe peeling + r-primary coordinate descent on S itself).
  3. Explicit completeness labeling per pool and detailed inspection of the first pool passing the baseline tests.
  4. Reproducible exact Fraction output and structured JSON + Markdown artifacts.
"""
from __future__ import annotations

import json
import math
import signal
import time
from collections import Counter
from fractions import Fraction
from pathlib import Path

import gmpy2
from gmpy2 import mpz
from sympy import divisors, factorint, isprime, primerange

BASE_DIR = Path(__file__).resolve().parent.parent / "binomial-hybrids" / "data"
OUT_DIR = Path(__file__).resolve().parent

FOLLOW_UP_EXCLUSIONS = {
    "OrderCap_20000_complete": "tools/verify_overlap_pools.py",
    "Smooth_41_le100000": "tools/verify_overlap_pools.py",
    "Smooth_43_le100000": "verify_smooth_43_exclusion.py",
}

N13 = math.lcm(*range(1, 14))
N17 = math.lcm(*range(1, 18))
N19 = math.lcm(*range(1, 20))

# Exact primes zeroed by Theorem 1's base measure mu^(19)
THM1_DELETED_2_3 = {5, 17, 7, 19}
THM1_DELETED_ODD = {11, 31, 71, 29, 23, 67, 53, 79, 409, 307, 191, 457}
THM1_DELETED_ALL = THM1_DELETED_2_3 | THM1_DELETED_ODD
THM1_ODD_RS = (5, 7, 11, 13, 17, 19)


class FactorTimeoutError(Exception):
    """Raised when factoring a large cofactor exceeds the per-call budget."""


def _timeout_handler(signum: int, frame: object) -> None:
    raise FactorTimeoutError()


def factor_small_dict(n: int) -> dict[int, int]:
    """Factor a small positive integer n cleanly into {prime: exp}."""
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
    """Compute exact multiplicative order of a modulo p using divisors of p-1 or e_p."""
    return next(d for d in order_divs if (p - 1) % d == 0 and pow(a, d, p) == 1)


def get_r_slope_mod_rk(p: int, e: int, r: int, k: int) -> tuple[int, int]:
    """Extract normalized slope vector (u, v) in (Z/r^k Z)^2 for <2,3> mod p projected mod r^k."""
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
    """Build Theorem 1's 2-primary measure mu2 on (Z/16Z)^2."""
    nu4 = {0: Fraction(0), 1: Fraction(1, 16), 2: Fraction(2, 16), 3: Fraction(1, 16)}
    nu16 = {
        y: (Fraction(0) if y == 0 else (Fraction(2, 16) if y == 8 else Fraction(1, 16)))
        for y in range(16)
    }
    mu2 = {
        (k, l): nu4[(k + 3 * l) % 4] * nu16[(14 * k + l) % 16]
        for k in range(16)
        for l in range(16)
    }
    assert sum(mu2.values()) == 1
    return mu2


def build_mu3() -> dict[tuple[int, int], Fraction]:
    """Build Theorem 1's 3-primary measure mu3 on (Z/9Z)^2."""
    nu3 = {x: (Fraction(0) if x % 3 == 0 else Fraction(1, 6)) for x in range(9)}
    nu9 = {
        y: (Fraction(0) if y == 0 else (Fraction(1, 6) if y % 3 == 0 else Fraction(1, 9)))
        for y in range(9)
    }
    mu3 = {
        (k, l): nu3[(k + 2 * l) % 9] * nu9[(k + 4 * l) % 9]
        for k in range(9)
        for l in range(9)
    }
    assert sum(mu3.values()) == 1
    return mu3


def mod_mersenne(x: mpz, n: int) -> mpz:
    """Fast reduction modulo 2^n - 1."""
    while x.bit_length() > n:
        hi = x >> n
        lo = x - (hi << n)
        x = lo + hi
    return x


def pow3_mod_mersenne(n: int) -> mpz:
    """Compute 3^n mod (2^n - 1) without materializing 3^n."""
    res = mpz(1)
    base = mpz(3)
    e = n
    while e:
        if e & 1:
            res = mod_mersenne(res * base, n)
        e >>= 1
        if e:
            base = mod_mersenne(base * base, n)
    return res


class PrimeRowBuilder:
    """Builds and verifies prime metadata rows using shared caches for mu2/mu3 inflation."""

    def __init__(self, known_rows: list[dict]) -> None:
        self.mu2 = build_mu2()
        self.mu3 = build_mu3()
        self.inf2_cache: dict[tuple[int, int, int], Fraction] = {}
        self.inf3_cache: dict[tuple[int, int, int], Fraction] = {}
        self.by_p: dict[int, dict] = {}
        for row in known_rows:
            self._validate_row(row)
            self.by_p[row["p"]] = row

    def _validate_row(self, row: dict) -> None:
        p, e, o2, o3 = row["p"], row["e"], row["o2"], row["o3"]
        assert p > 3 and isprime(p)
        assert pow(2, o2, p) == 1 and pow(3, o3, p) == 1
        assert math.lcm(o2, o3) == e

    def _inf2(self, p: int, v2: int, s2: tuple[int, int]) -> Fraction:
        if p in (5, 17):
            return Fraction(0)
        if v2 == 0:
            return Fraction(1)
        use_b = min(v2, 4)
        key = (use_b, s2[0], s2[1])
        if key not in self.inf2_cache:
            mod = 2 ** use_b
            best = max(
                sum(w for (k, l), w in self.mu2.items() if (s2[0] * k + s2[1] * l) % mod == c)
                for c in range(mod)
            )
            self.inf2_cache[key] = best * mod
        return self.inf2_cache[key]

    def _inf3(self, p: int, v3: int, s3: tuple[int, int]) -> Fraction:
        if p in (7, 19):
            return Fraction(0)
        if v3 == 0:
            return Fraction(1)
        use_b = min(v3, 2)
        key = (use_b, s3[0], s3[1])
        if key not in self.inf3_cache:
            mod = 3 ** use_b
            best = max(
                sum(w for (k, l), w in self.mu3.items() if (s3[0] * k + s3[1] * l) % mod == c)
                for c in range(mod)
            )
            self.inf3_cache[key] = best * mod
        return self.inf3_cache[key]

    def get_or_build(self, p: int, e_hint: int | None = None) -> dict:
        """Return cached verified row for prime p, or compute exact o2, o3, e_p, and slopes."""
        if p in self.by_p:
            return self.by_p[p]
        assert p > 3 and isprime(p), f"Invalid prime {p}"
        if e_hint is not None:
            assert pow(2, e_hint, p) == 1 and pow(3, e_hint, p) == 1
            divs = divisors(e_hint)
            o2 = next(d for d in divs if pow(2, d, p) == 1)
            o3 = next(d for d in divs if pow(3, d, p) == 1)
            e = math.lcm(o2, o3)
        else:
            divs = divisors(p - 1)
            o2 = ord_mod(2, p, divs)
            o3 = ord_mod(3, p, divs)
            e = math.lcm(o2, o3)
        assert pow(2, o2, p) == 1 and pow(3, o3, p) == 1 and math.lcm(o2, o3) == e
        fd = factor_small_dict(e)
        v2 = fd.get(2, 0)
        v3 = fd.get(3, 0)
        s2 = get_r_slope_mod_rk(p, e, 2, min(v2, 4)) if v2 > 0 else (0, 0)
        s3 = get_r_slope_mod_rk(p, e, 3, min(v3, 2)) if v3 > 0 else (0, 0)
        i2 = self._inf2(p, v2, s2)
        i3 = self._inf3(p, v3, s3)
        odd_slopes = {
            str(r): list(get_r_slope_mod_rk(p, e, r, 1))
            for r in fd
            if r >= 5
        }
        row = {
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
        self.by_p[p] = row
        return row


def frac_info(val: Fraction) -> dict:
    """Serialize an exact Fraction cleanly alongside a 9-digit float preview."""
    return {
        "num": val.numerator,
        "den": val.denominator,
        "str": f"{val.numerator}/{val.denominator}",
        "float": round(float(val), 9),
    }


def compute_w17_n17(rows17: list[dict], builder: PrimeRowBuilder) -> Fraction:
    """Reproduce exact Theorem-style r-primary bound on N17 (expected 93511/165888)."""
    w_peel, details = compute_w_peel(rows17, disable_peel=True)
    del details
    return w_peel


def compute_w19(rows: list[dict]) -> Fraction:
    """Screen W19: Fixed Theorem 1 base measure mu^(19) extended uniformly over shifts."""
    total = Fraction(0)
    for row in rows:
        p = row["p"]
        if p in THM1_DELETED_ALL:
            continue
        w = Fraction(1, row["e"]) * Fraction(*row["i2"]) * Fraction(*row["i3"])
        for r in THM1_ODD_RS:
            if str(r) in row["fd"]:
                w *= Fraction(r, r - 1)
        total += w
    return total


def compute_w_peel(rows: list[dict], disable_peel: bool = False) -> tuple[Fraction, dict]:
    """Screen W_peel: Freshly certified Lemma 4 safe peeling + coordinate descent on S itself."""
    def min_peel_j(r: int) -> int:
        if r == 2:
            return 5
        if r == 3:
            return 3
        return 1

    surviving = list(rows)
    peel_rounds: list[list[list[int]]] = []
    if not disable_peel:
        while True:
            rpcnt: Counter[tuple[int, int]] = Counter()
            for row in surviving:
                for r_str, b in row["fd"].items():
                    r = int(r_str)
                    for j in range(min_peel_j(r), b + 1):
                        rpcnt[(r, j)] += 1
            cands = [(r, j) for (r, j), c in rpcnt.items() if 0 < c < r]
            if not cands:
                break
            by_r: dict[int, int] = {}
            for r, j in cands:
                assert 0 < rpcnt[(r, j)] < r
                if r not in by_r or j > by_r[r]:
                    by_r[r] = j
            peel_rounds.append([[r, j, rpcnt[(r, j)]] for r, j in sorted(by_r.items())])
            surviving = [
                row
                for row in surviving
                if not any(
                    int(r_str) in by_r and b >= by_r[int(r_str)]
                    for r_str, b in row["fd"].items()
                )
            ]

    surv_ps = {row["p"] for row in surviving}
    rem_rs = sorted({int(r_str) for row in surviving for r_str in row["fd"] if int(r_str) >= 5})
    strat: dict[int, tuple[str, list[int], tuple[int, int] | None]] = {
        r: ("none", [], None) for r in rem_rs
    }

    for _ in range(3):
        for r in rem_rs:
            rem_w: dict[int, tuple[Fraction, tuple[int, int]]] = {}
            for row in surviving:
                p = row["p"]
                w = Fraction(1, row["e"]) * Fraction(*row["i2"]) * Fraction(*row["i3"])
                if w == 0:
                    continue
                for r2 in rem_rs:
                    if r2 == r or str(r2) not in row["odd_slopes"]:
                        continue
                    kind, kset, s0 = strat[r2]
                    if p in kset:
                        w = Fraction(0)
                        break
                    if kind == "1line" and tuple(row["odd_slopes"][str(r2)]) == s0:
                        w *= Fraction(r2, r2 - 1)
                    elif kind == "2line":
                        w *= Fraction(r2, r2 - 1)
                if w > 0 and str(r) in row["odd_slopes"]:
                    rem_w[p] = (w, tuple(row["odd_slopes"][str(r)]))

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
                partner_indices = list(range(i + 1, min(10, len(cands))))
                if not any(
                    (s1[0] * cands[j][2][1] - s1[1] * cands[j][2][0]) % r != 0
                    for j in partner_indices
                ):
                    for j in range(min(10, len(cands)), len(cands)):
                        if (s1[0] * cands[j][2][1] - s1[1] * cands[j][2][0]) % r != 0:
                            partner_indices.append(j)
                            break
                for j in partner_indices:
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
            strat[r] = best_opt

    # Verify every chosen deletion is valid on surviving primes
    surv_by_p = {row["p"]: row for row in surviving}
    for r, (kind, kset, s0) in strat.items():
        for kp in kset:
            assert kp in surv_ps
        if kind == "2line":
            assert len(kset) == 2
            s1 = surv_by_p[kset[0]]["odd_slopes"][str(r)]
            s2 = surv_by_p[kset[1]]["odd_slopes"][str(r)]
            assert (s1[0] * s2[1] - s1[1] * s2[0]) % r != 0

    total = Fraction(0)
    surv_weights: list[tuple[Fraction, dict]] = []
    for row in surviving:
        w = Fraction(1, row["e"]) * Fraction(*row["i2"]) * Fraction(*row["i3"])
        if w > 0:
            for r in rem_rs:
                if str(r) not in row["odd_slopes"]:
                    continue
                kind, kset, s0 = strat[r]
                if row["p"] in kset:
                    w = Fraction(0)
                    break
                if kind == "1line" and tuple(row["odd_slopes"][str(r)]) == s0:
                    w *= Fraction(r, r - 1)
                elif kind == "2line":
                    w *= Fraction(r, r - 1)
        total += w
        if w > 0:
            surv_weights.append((w, row))

    surv_weights.sort(key=lambda x: (-x[0], x[1]["p"]))
    rem_r_counts = {
        str(r): sum(1 for row in surviving if str(r) in row["fd"])
        for r in rem_rs
    }
    return total, {
        "peel_rounds_count": len(peel_rounds),
        "peel_rounds_summary": [len(rnd) for rnd in peel_rounds],
        "peel_rounds": peel_rounds,
        "surviving_count": len(surviving),
        "rem_rs": rem_rs,
        "rem_r_counts": rem_r_counts,
        "strat": {str(k): [v[0], v[1], list(v[2]) if v[2] else None] for k, v in strat.items()},
        "top_surviving": [
            {"p": r["p"], "e": r["e"], "w_peel": frac_info(w)}
            for w, r in surv_weights[:15]
        ],
    }


def screen_pool(
    name: str,
    group: str,
    completeness: str,
    rows: list[dict],
    m_thm2: int,
) -> dict:
    """Evaluate all four necessary screens L19, L_Thm2, W19, W_peel on pool rows."""
    # Deduplicate and sort by p
    unique = {row["p"]: row for row in rows}
    pool_rows = [unique[p] for p in sorted(unique)]

    # Screen 1: L19
    l19_terms: list[tuple[Fraction, dict]] = []
    l19 = Fraction(0)
    for row in pool_rows:
        e = row["e"]
        if N19 % e != 0:
            term = Fraction(math.gcd(e, N19), e)
            l19 += term
            l19_terms.append((term, row))

    # Screen 2: L_Thm2 (MUST include primes with e_p > 10,000 even when e_p | M_Thm2)
    l_thm2_terms: list[tuple[Fraction, dict, bool]] = []
    l_thm2 = Fraction(0)
    dividing_m_thm2_gt10000 = 0
    for row in pool_rows:
        e = row["e"]
        if e > 10_000:
            div_m = m_thm2 % e == 0
            if div_m:
                dividing_m_thm2_gt10000 += 1
            term = Fraction(math.gcd(e, m_thm2), e)
            l_thm2 += term
            l_thm2_terms.append((term, row, div_m))

    # Screen 3: W19
    w19 = compute_w19(pool_rows)

    # Screen 4: W_peel
    w_peel, peel_meta = compute_w_peel(pool_rows)

    pass_l19 = l19 >= 1
    pass_l_thm2 = l_thm2 >= 1
    pass_w19 = w19 >= 1
    pass_w_peel = w_peel >= 1
    survives_all = pass_l19 and pass_l_thm2 and pass_w19 and pass_w_peel

    l19_terms.sort(key=lambda x: (-x[0], x[1]["e"], x[1]["p"]))
    l_thm2_terms.sort(key=lambda x: (-x[0], x[1]["e"], x[1]["p"]))

    return {
        "name": name,
        "group": group,
        "completeness": completeness,
        "size": len(pool_rows),
        "max_e": max(r["e"] for r in pool_rows),
        "max_p": max(r["p"] for r in pool_rows),
        "L19": frac_info(l19),
        "L_Thm2": frac_info(l_thm2),
        "dividing_M_thm2_gt10000": dividing_m_thm2_gt10000,
        "W19": frac_info(w19),
        "W_peel": frac_info(w_peel),
        "pass": {
            "L19": pass_l19,
            "L_Thm2": pass_l_thm2,
            "W19": pass_w19,
            "W_peel": pass_w_peel,
            "ALL": survives_all,
        },
        "peel_meta": peel_meta,
        "top_L19": [
            {"p": r["p"], "e": r["e"], "gcd_N19": math.gcd(r["e"], N19), "weight": frac_info(t)}
            for t, r in l19_terms[:15]
        ],
        "top_L_Thm2": [
            {
                "p": r["p"],
                "e": r["e"],
                "divides_M_Thm2": div_m,
                "weight": frac_info(t),
            }
            for t, r, div_m in l_thm2_terms[:15]
        ],
    }


def factor_period_pool(
    name: str,
    n_period: int,
    known_by_e_divs: list[dict],
    small_primes: list[int],
    builder: PrimeRowBuilder,
    timeout_s: int = 30,
) -> list[dict] | None:
    """Factor gcd(2^N - 1, 3^N - 1) completely; return None if cofactor exceeds timeout_s."""
    t0 = time.time()
    r = pow3_mod_mersenne(n_period)
    m = (mpz(1) << n_period) - 1
    g = gmpy2.gcd(m, r - 1)

    primes_found: set[int] = set()
    for row in known_by_e_divs:
        if n_period % row["e"] == 0:
            p = row["p"]
            if g % p == 0:
                primes_found.add(p)
                while g % p == 0:
                    g //= p
    for p in small_primes:
        if g % p == 0:
            primes_found.add(p)
            while g % p == 0:
                g //= p
        if g == 1:
            break

    if g > 1:
        if gmpy2.is_prime(g):
            primes_found.add(int(g))
            g = mpz(1)
        else:
            old_handler = signal.signal(signal.SIGALRM, _timeout_handler)
            signal.alarm(timeout_s)
            try:
                fac = factorint(int(g))
                signal.alarm(0)
                signal.signal(signal.SIGALRM, old_handler)
                for pf in fac:
                    primes_found.add(int(pf))
                g = mpz(1)
            except FactorTimeoutError:
                signal.alarm(0)
                signal.signal(signal.SIGALRM, old_handler)
                print(
                    f"[SKIP] {name} (N={n_period}): cofactor {len(str(int(g)))} digits exceeded {timeout_s}s factorint budget"
                )
                return None

    assert g == 1
    rows = [builder.get_or_build(p) for p in sorted(primes_found)]
    for row in rows:
        assert n_period % row["e"] == 0
    print(f"Factored {name} (N={n_period}): {len(rows)} primes in {time.time() - t0:.2f}s")
    return rows


def sweep_orders(
    orders: list[int],
    prime_e: dict[int, int],
    builder: PrimeRowBuilder,
    timeout_s: int = 30,
) -> tuple[dict[int, int], list[int]]:
    """Sweep a downward-closed list of exact orders d, populating prime_e[p] = d."""
    t0 = time.time()
    skipped_ds: list[int] = []
    # Index already-known primes by e for quick filtering
    known_by_e: dict[int, list[int]] = {}
    for p, e in prime_e.items():
        known_by_e.setdefault(e, []).append(p)

    for d in orders:
        m = (mpz(1) << d) - 1
        g = gmpy2.gcd(m, gmpy2.powmod(3, d, m) - 1)
        if g <= 1:
            continue
        # Remove every prime whose e_p strictly divides d (and any matching e_p == d already seeded)
        for div in divisors(d):
            for p in known_by_e.get(div, ()):
                if g % p == 0:
                    while g % p == 0:
                        g //= p
        if g <= 1:
            continue
        # Fast p = k*d + 1 arithmetic progression scan since every residual prime has e_p = d | p-1
        step = d if d % 2 == 0 else 2 * d
        cand = d + 1 if d % 2 == 0 else 2 * d + 1
        for _ in range(300):
            if cand % 3 != 0 and g % cand == 0 and gmpy2.is_prime(cand):
                while g % cand == 0:
                    g //= cand
                prime_e[cand] = d
                known_by_e.setdefault(d, []).append(cand)
                if g == 1:
                    break
            cand += step
        if g > 1:
            if gmpy2.is_prime(g):
                pi = int(g)
                prime_e[pi] = d
                known_by_e.setdefault(d, []).append(pi)
                g = mpz(1)
            else:
                old_handler = signal.signal(signal.SIGALRM, _timeout_handler)
                signal.alarm(timeout_s)
                try:
                    fac = factorint(int(g))
                    signal.alarm(0)
                    signal.signal(signal.SIGALRM, old_handler)
                    for pf in fac:
                        pi = int(pf)
                        if pi > 3 and pi not in prime_e:
                            prime_e[pi] = d
                            known_by_e.setdefault(d, []).append(pi)
                    g = mpz(1)
                except FactorTimeoutError:
                    signal.alarm(0)
                    signal.signal(signal.SIGALRM, old_handler)
                    skipped_ds.append(d)
                    print(
                        f"  [WARN] order d={d}: cofactor {len(str(int(g)))} digits timed out after {timeout_s}s"
                    )
                    continue
        # Build & assert row completeness for newly found primes at d
        for pi in known_by_e.get(d, ()):
            if pi not in builder.by_p:
                row = builder.get_or_build(pi, e_hint=d)
                assert row["e"] == d, f"Expected e_{pi}={d}, got {row['e']}"
    print(f"Swept {len(orders)} orders (up to {max(orders) if orders else 0}) in {time.time() - t0:.2f}s; skipped={len(skipped_ds)}")
    return prime_e, skipped_ds


def smooth_numbers_upto(primes: list[int], limit: int) -> list[int]:
    """Generate sorted positive integers <= limit whose prime factors lie in primes."""
    vals = [1]
    for q in primes:
        nxt = []
        for x in vals:
            v = x
            while v <= limit:
                nxt.append(v)
                v *= q
        vals = nxt
    vals.sort()
    return vals


def render_markdown_report(summary: dict) -> str:
    """Render the four baseline tests and link the separate exclusions."""
    follow_ups = {
        name: "tools/verify_overlap_pools.py" if path == "verify_overlap_pools.py" else path
        for name, path in summary.get("follow_up_exclusions", FOLLOW_UP_EXCLUSIONS).items()
    }
    lines = [
        "# Erdős #203 Combined Pure-Prime Pool Screen",
        "",
        "Generated from exact rational (`fractions.Fraction`) arithmetic using:",
        f"- $N_{{17}} = {N17}$",
        f"- $N_{{19}} = {N19}$",
        f"- $M_{{\\mathrm{{Thm2}}}} = \\mathrm{{lcm}}\\{{e_p : e_p \\le 10{{,}}000\\}}$ ({summary['M_Thm2_digits']} digits, {summary['M_Thm2_bits']} bits)",
        "",
        "> Erdős Problem #203 remains open. A failed baseline test excludes the listed pool and all of its subsets. A pool that passes all four tests can still be excluded by a separate argument listed in the last column.",
        "",
        "Reproduce on Linux with Python 3, SymPy and gmpy2 using `python3 combined_screen.py`. The reported bounds are computational results for pure prime pools and rely on the manuscript’s covering arguments.",
        "",
        "## Baseline Screening Table",
        "",
        "The [overlap verifier](tools/verify_overlap_pools.py) replays the exclusions for joint orders up to 20,000 and for 41-smooth joint orders up to 100,000. The [43-smooth verifier](verify_smooth_43_exclusion.py) replays the finite calculations for the pure-cover exclusion at 43-smooth joint orders up to 100,000 from the [2,156-prime certificate](smooth_43_certificate.json). The [manuscript](../binomial-hybrids/paper.pdf) gives the proofs.",
        "",
        "The separate [47-smooth pure-cover candidate](notes/SMOOTH_47_CANDIDATE.md) applies only to joint orders at most 100,000 inside the exact 47-smooth pool. Neon reported an independent replay of the pinned candidate; this is not an Erdős Problem a Day verdict. See [audit status and reproduction](notes/NEON_REAUDIT.md). The four baseline values below are unchanged.",
        "",
        "The separate [53-smooth swapped-fiber pilot](notes/SWAPPED_53_PILOT.md) improved the available escape lower bound but did not make it positive. It does not certify a 53-smooth exclusion.",
        "",
        "| Group | Pool | Size | Completeness | $L_{19}$ (pass $\\ge 1$) | $L_{\\mathrm{Thm2}}$ (pass $\\ge 1$) | $W_{19}$ (pass $\\ge 1$) | $W_{\\mathrm{peel}}$ (pass $\\ge 1$) | Baseline result | Follow-up exclusion |",
        "|---|---|---:|---|---|---|---|---|---|---|",
    ]
    candidates = {"Smooth_47_le100000": "notes/SMOOTH_47_CANDIDATE.md"}
    for res in summary["results"]:
        def cell(key: str) -> str:
            info = res[key]
            status = "PASS" if res["pass"][key] else "FAIL"
            s = info["str"]
            if len(s) > 26:
                return f"`{info['float']:.6f}` ({status})"
            return f"`{s}` ({info['float']:.6f}, {status})"

        verdict = "Passes all four" if res["pass"]["ALL"] else "Excluded"
        verifier = follow_ups.get(res["name"])
        candidate = candidates.get(res["name"])
        if verifier:
            follow_up = f"[Excluded]({verifier})"
        elif candidate:
            follow_up = f"[47-smooth candidate, independently replayed]({candidate})"
        else:
            follow_up = "—"
        lines.append(
            f"| {res['group']} | `{res['name']}` | {res['size']} | {res['completeness']} | "
            f"{cell('L19')} | {cell('L_Thm2')} | {cell('W19')} | {cell('W_peel')} | {verdict} | {follow_up} |"
        )

    if summary["skipped_pools"]:
        lines.extend(["", "## Skipped Pools (Factorization Budget)", ""])
        for item in summary["skipped_pools"]:
            lines.append(f"- `{item['name']}`: {item['reason']}")

    first = summary.get("first_survivor")
    lines.extend(["", "## First Pool Passing All Four Baseline Tests", ""])
    if first is None:
        lines.append("No pool in Groups B–D passed all four baseline tests.")
    else:
        verifier = follow_ups.get(first["name"])
        if verifier:
            lines.extend([f"This pool is [excluded by a separate argument]({verifier}).", ""])
        lines.extend([
            f"**Pool** `{first['name']}` ({first['size']} primes, completeness: {first['completeness']})",
            f"- `L19` = `{first['L19']['str']}` ($\\approx {first['L19']['float']:.9f}$)",
            f"- `L_Thm2` = `{first['L_Thm2']['str']}` ($\\approx {first['L_Thm2']['float']:.9f}$, primes with $e_p > 10{{,}}000$ dividing $M_{{\\mathrm{{Thm2}}}}$: **{first['dividing_M_thm2_gt10000']}**)",
            f"- `W19` = `{first['W19']['str']}` ($\\approx {first['W19']['float']:.9f}$)",
            f"- `W_peel` = `{first['W_peel']['str']}` ($\\approx {first['W_peel']['float']:.9f}$)",
            f"- Peeling on `{first['name']}`: {first['peel_meta']['peel_rounds_count']} rounds -> {first['peel_meta']['surviving_count']} surviving primes; blocking odd primes `rem_rs` = `{first['peel_meta']['rem_rs']}` with surviving prime counts `{first['peel_meta']['rem_r_counts']}`",
            "",
            "### Largest Contributions in This Pool",
            "",
            "| Rank | Top $L_{19}$ primes ($p, e_p$, weight) | Top $L_{\\mathrm{Thm2}}$ primes ($p, e_p$, div-$M_{\\mathrm{Thm2}}$, weight) | Top $W_{\\mathrm{peel}}$ surviving primes ($p, e_p$, weight) |",
            "|---:|---|---|---|",
        ])
        for idx in range(15):
            a = first["top_L19"][idx] if idx < len(first["top_L19"]) else None
            b = first["top_L_Thm2"][idx] if idx < len(first["top_L_Thm2"]) else None
            c = first["peel_meta"]["top_surviving"][idx] if idx < len(first["peel_meta"]["top_surviving"]) else None
            ca = f"`{a['p']}` ($e={a['e']}$, `{a['weight']['str']}`)" if a else "—"
            cb = f"`{b['p']}` ($e={b['e']}$, {'div $M$' if b['divides_M_Thm2'] else 'non-div'}, `{b['weight']['str']}`)" if b else "—"
            cc = f"`{c['p']}` ($e={c['e']}$, `{c['w_peel']['float']:.6f}`)" if c else "—"
            lines.append(f"| {idx + 1} | {ca} | {cb} | {cc} |")
    lines.append("")
    return "\n".join(lines)


def main() -> None:
    t_start = time.time()
    (OUT_DIR / "data").mkdir(parents=True, exist_ok=True)

    p19_data = json.loads((BASE_DIR / "period19_data.json").read_text())
    cap_data = json.loads((BASE_DIR / "order_cap_10000_data.json").read_text())

    rows19 = p19_data["rows19"]
    rows17 = [r for r in rows19 if N17 % r["e"] == 0]
    assert len(rows17) == 192 and len(rows19) == 322
    assert p19_data["our17"] == [93511, 165888]
    cap10k_rows = cap_data["rows"]

    builder = PrimeRowBuilder(cap10k_rows)
    # Also register any N19 primes with e_p > 10,000 into builder
    for r in rows19:
        builder.get_or_build(r["p"], e_hint=r["e"])
    for r in rows17:
        builder.get_or_build(r["p"], e_hint=r["e"])

    m_thm2 = 1
    for r in cap10k_rows:
        m_thm2 = math.lcm(m_thm2, r["e"])
    m_thm2_str = str(m_thm2)
    print(f"Loaded base tables: N17={len(rows17)}, N19={len(rows19)}, Cap10k={len(cap10k_rows)}, M_Thm2={len(m_thm2_str)} digits")

    # Confirm N17 W17 bound
    rows17_built = [builder.by_p[r["p"]] for r in rows17]
    rows19_built = [builder.by_p[r["p"]] for r in rows19]
    w17_n17 = compute_w17_n17(rows17_built, builder)
    assert w17_n17 == Fraction(93511, 165888), f"Unexpected W17: {w17_n17}"
    print(f"Calibration N17 W17 = {w17_n17} (gap = {1 - w17_n17} = {float(1 - w17_n17):.6f})")

    results: list[dict] = []
    skipped_pools: list[dict] = []

    # --- GROUP A: Reference & Boundary Calibration ---
    assert m_thm2 % N19 == 0
    r_257 = builder.get_or_build(257, e_hint=256)
    r_65537 = builder.get_or_build(65537, e_hint=65536)
    r_193 = builder.get_or_build(193, e_hint=96)
    r_353 = builder.get_or_build(353, e_hint=352)

    # N17 reference row (record exact W17 and confirm 70 primes > 10,000 divide M_Thm2)
    res_n17 = screen_pool(
        "N17_complete",
        "A (Calibration)",
        "Complete for period N17 (12,252,240)",
        rows17_built,
        m_thm2,
    )
    res_n17["W17"] = frac_info(w17_n17)
    assert res_n17["size"] == 192
    assert Fraction(res_n17["L19"]["num"], res_n17["L19"]["den"]) == 0
    assert Fraction(res_n17["L_Thm2"]["num"], res_n17["L_Thm2"]["den"]) == Fraction(70, 1)
    assert res_n17["dividing_M_thm2_gt10000"] == 70
    assert Fraction(res_n17["W_peel"]["num"], res_n17["W_peel"]["den"]) == Fraction(93511, 165888)
    results.append(res_n17)

    res_n19 = screen_pool(
        "N19_complete",
        "A (Calibration)",
        "Complete for period N19 (232,792,560)",
        rows19_built,
        m_thm2,
    )
    assert res_n19["size"] == 322
    assert Fraction(res_n19["L19"]["num"], res_n19["L19"]["den"]) == 0
    assert Fraction(res_n19["L_Thm2"]["num"], res_n19["L_Thm2"]["den"]) == Fraction(168, 1)
    assert res_n19["dividing_M_thm2_gt10000"] == 168
    assert Fraction(res_n19["W19"]["num"], res_n19["W19"]["den"]) == Fraction(71495179, 119439360)
    results.append(res_n19)

    res_257_65537 = screen_pool(
        "N19_plus_257_65537",
        "A (Calibration)",
        "Explicit subset (N19 + {257, 65537})",
        rows19_built + [r_257, r_65537],
        m_thm2,
    )
    assert res_257_65537["size"] == 324
    assert Fraction(res_257_65537["L19"]["num"], res_257_65537["L19"]["den"]) == Fraction(257, 4096)
    assert not res_257_65537["pass"]["L19"]
    assert Fraction(res_257_65537["L_Thm2"]["num"], res_257_65537["L_Thm2"]["den"]) == Fraction(5377, 32)
    assert res_257_65537["pass"]["L_Thm2"]
    assert not res_257_65537["pass"]["W19"] and not res_257_65537["pass"]["W_peel"]
    assert not res_257_65537["pass"]["ALL"]
    results.append(res_257_65537)

    res_193_353 = screen_pool(
        "N19_plus_193_353",
        "A (Calibration)",
        "Explicit subset (N19 + {193, 353})",
        rows19_built + [r_193, r_353],
        m_thm2,
    )
    assert res_193_353["size"] == 324
    assert Fraction(res_193_353["L19"]["num"], res_193_353["L19"]["den"]) == Fraction(1, 1)
    assert res_193_353["pass"]["L19"] is True  # Strict < 1 rejection rule!
    assert Fraction(res_193_353["L_Thm2"]["num"], res_193_353["L_Thm2"]["den"]) == Fraction(168, 1)
    assert res_193_353["pass"]["L_Thm2"] is True
    assert not res_193_353["pass"]["W19"]
    assert not res_193_353["pass"]["W_peel"]
    assert not res_193_353["pass"]["ALL"]
    results.append(res_193_353)

    res_cap10k = screen_pool(
        "OrderCap_10000_complete",
        "A (Calibration)",
        "Complete for e_p <= 10,000",
        cap10k_rows,
        m_thm2,
    )
    assert res_cap10k["size"] == 1859
    assert Fraction(res_cap10k["L_Thm2"]["num"], res_cap10k["L_Thm2"]["den"]) == 0
    assert not res_cap10k["pass"]["L_Thm2"]
    assert Fraction(res_cap10k["W_peel"]["num"], res_cap10k["W_peel"]["den"]) == Fraction(183441121, 203212800)
    results.append(res_cap10k)

    res_cap10k_65537 = screen_pool(
        "OrderCap_10000_plus_65537",
        "A (Calibration)",
        "Explicit subset (e_p <= 10,000 + {65537})",
        cap10k_rows + [r_65537],
        m_thm2,
    )
    assert res_cap10k_65537["size"] == 1860
    assert Fraction(res_cap10k_65537["L_Thm2"]["num"], res_cap10k_65537["L_Thm2"]["den"]) == Fraction(1, 32)
    assert not res_cap10k_65537["pass"]["L_Thm2"]
    assert not res_cap10k_65537["pass"]["W_peel"]
    results.append(res_cap10k_65537)
    print("All Group A calibration assertions passed!")

    # --- GROUP B: New Complete Periods Outside Both N19 and e_p <= 10,000 ---
    small_primes_5m = list(primerange(5, 5_000_000))
    for name, n_period in [
        ("Period_23xN13_complete", 23 * N13),
        ("Period_2xN17_complete", 2 * N17),
        ("Period_3xN17_complete", 3 * N17),
        ("Period_5xN17_complete", 5 * N17),
    ]:
        rows_b = factor_period_pool(name, n_period, cap10k_rows, small_primes_5m, builder, timeout_s=30)
        if rows_b is None:
            skipped_pools.append({"name": name, "reason": f"G_{n_period} cofactor exceeded 30s factorint budget"})
            continue
        results.append(
            screen_pool(
                name,
                "B (Complete Period)",
                f"Complete for period {n_period}",
                rows_b,
                m_thm2,
            )
        )

    # --- GROUP C: Complete Order-Cap Extensions Beyond 10,000 ---
    prime_e: dict[int, int] = {r["p"]: r["e"] for r in cap10k_rows}
    prime_e, skip_15k = sweep_orders(list(range(10_001, 15_001)), prime_e, builder, timeout_s=30)
    rows_15k = [builder.by_p[p] for p, e in sorted(prime_e.items()) if e <= 15_000]
    comp_15k = "Complete for e_p <= 15,000" if not skip_15k else f"Incomplete (skipped {len(skip_15k)} orders)"
    res_15k = screen_pool("OrderCap_15000_complete", "C (Order Cap)", comp_15k, rows_15k, m_thm2)
    results.append(res_15k)

    cert15_path = OUT_DIR / "data" / "order_cap_15000_certificate.json"
    cert15_path.write_text(
        json.dumps(
            {
                "b_max": 15_000,
                "num_primes": len(rows_15k),
                "peel_rounds": res_15k["peel_meta"]["peel_rounds"],
                "surviving_count": res_15k["peel_meta"]["surviving_count"],
                "rem_rs": res_15k["peel_meta"]["rem_rs"],
                "strat": res_15k["peel_meta"]["strat"],
                "exact_bound": [res_15k["W_peel"]["num"], res_15k["W_peel"]["den"]],
                "rows": rows_15k,
            },
            indent=2,
        )
    )
    print(f"Wrote {cert15_path}")

    prime_e, skip_20k = sweep_orders(list(range(15_001, 20_001)), prime_e, builder, timeout_s=30)
    rows_20k = [builder.by_p[p] for p, e in sorted(prime_e.items()) if e <= 20_000]
    comp_20k = "Complete for e_p <= 20,000" if (not skip_15k and not skip_20k) else f"Incomplete (skipped {len(skip_15k) + len(skip_20k)} orders)"
    results.append(screen_pool("OrderCap_20000_complete", "C (Order Cap)", comp_20k, rows_20k, m_thm2))

    # --- GROUP D: K-Smooth Orders <= 100,000 ---
    smooth_primes_53 = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53]
    smooth_all = smooth_numbers_upto(smooth_primes_53, 100_000)
    smooth_gt20k = [d for d in smooth_all if d > 20_000]
    prime_e, skip_smooth = sweep_orders(smooth_gt20k, prime_e, builder, timeout_s=30)

    n19_rows = [builder.by_p[r["p"]] for r in rows19]
    ks = [19, 23, 29, 31, 37, 41, 43, 47, 53]
    for K in ks:
        allowed = [q for q in smooth_primes_53 if q <= K]
        smooth_k_ds = set(smooth_numbers_upto(allowed, 100_000))
        k_skipped = [d for d in (skip_15k + skip_20k + skip_smooth) if d in smooth_k_ds]
        comp_str = (
            f"Complete for {K}-smooth e_p <= 100,000 (NOT complete for period)"
            if not k_skipped
            else f"Incomplete {K}-smooth <= 100,000 (skipped {len(k_skipped)} orders)"
        )
        rows_k = [builder.by_p[p] for p, e in sorted(prime_e.items()) if e in smooth_k_ds]
        results.append(
            screen_pool(f"Smooth_{K}_le100000", "D (Smooth <= 100k)", comp_str, rows_k, m_thm2)
        )
        results.append(
            screen_pool(
                f"N19_union_Smooth_{K}_le100000",
                "D (N19 U Smooth)",
                f"Explicit subset (N19 U {K}-smooth e_p <= 100,000)",
                n19_rows + rows_k,
                m_thm2,
            )
        )

    first_survivor = next(
        (res for res in results if res["group"] != "A (Calibration)" and res["pass"]["ALL"]),
        None,
    )

    summary = {
        "N17": N17,
        "N19": N19,
        "M_Thm2_digits": len(m_thm2_str),
        "M_Thm2_bits": m_thm2.bit_length(),
        "elapsed_seconds": round(time.time() - t_start, 2),
        "skipped_orders": {"15k": skip_15k, "20k": skip_20k, "smooth_gt20k": skip_smooth},
        "skipped_pools": skipped_pools,
        "results": results,
        "first_survivor": first_survivor,
        "follow_up_exclusions": FOLLOW_UP_EXCLUSIONS,
    }

    json_path = OUT_DIR / "data" / "combined_screen_results.json"
    md_path = OUT_DIR / "combined_screen_report.md"
    json_path.write_text(json.dumps(summary, indent=2))
    md_path.write_text(render_markdown_report(summary))

    print(f"\nCompleted {len(results)} pool screens in {summary['elapsed_seconds']}s.")
    print(f"Wrote {json_path}")
    print(f"Wrote {md_path}")
    for res in results:
        tag = "PASSES ALL FOUR BASELINE TESTS" if res["pass"]["ALL"] else "EXCLUDED BY BASELINE"
        verifier = FOLLOW_UP_EXCLUSIONS.get(res["name"])
        if verifier:
            tag += f" | EXCLUDED BY FOLLOW-UP ({verifier})"
        print(
            f"  {res['name']:30s} | n={res['size']:4d} | L19={res['L19']['float']:.5f} "
            f"| L2={res['L_Thm2']['float']:.5f} (divM={res['dividing_M_thm2_gt10000']}) "
            f"| W19={res['W19']['float']:.5f} | Wp={res['W_peel']['float']:.5f} | {tag}"
        )


if __name__ == "__main__":
    main()
