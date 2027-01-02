import itertools
import json
import math
from fractions import Fraction
from pathlib import Path

PKG_ROOT = Path(__file__).resolve().parent.parent
CENSUS = json.loads((PKG_ROOT / "data" / "census_35000.json").read_text())
SUPPORT = [tuple(x) for x in CENSUS["support"]]


def prime_divisors(n):
    res = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            res.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        res.append(n)
    return res


def power(e, q):
    n = 1
    while e % q == 0:
        n *= q
        e //= q
    return n


def peel_pool(cap):
    pool = {p: e for p, e in SUPPORT if e <= cap}
    rem = dict(pool)
    steps = 0
    while rem:
        qs = sorted(set().union(*(set(prime_divisors(e)) for e in set(rem.values()))))
        opt = []
        for q in qs:
            affected = [p for p, e in rem.items() if e % q == 0]
            mass = sum(Fraction(1, power(rem[p], q)) for p in affected)
            if mass < 1:
                opt.append((len(affected), q, affected))
        if not opt:
            break
        _, _, affected = max(opt, key=lambda x: (x[0], x[1]))
        for p in affected:
            del rem[p]
        steps += 1
    return pool, rem, steps


def quotient_fibers(p, e, m=60):
    d = math.gcd(e, m)
    a = pow(2, e // d, p)
    b = pow(3, e // d, p)
    aa = [pow(a, x, p) for x in range(m)]
    bb = [pow(b, y, p) for y in range(m)]
    fibers = {}
    for i in range(m):
        ai = aa[i]
        base = i * m
        for j in range(m):
            r = (ai * bb[j]) % p
            fibers[r] = fibers.get(r, 0) | (1 << (base + j))
    return tuple(sorted(fibers.values()))


def direction_mod_q(p, e, q):
    g2 = pow(2, e // q, p)
    g3 = pow(3, e // q, p)
    if g2 == 1 and g3 == 1:
        return None
    if g2 == 1:
        return (1, 0)
    cur = 1
    for r in range(q):
        if cur == g3:
            return (r, 1)
        cur = (cur * g2) % p
    return None


def eval_m60_pivot(cap, transverse=False, m=60, pivot=23):
    pool, rem, steps = peel_pool(cap)
    P = math.lcm(*rem.values())
    ep = rem[pivot]
    centers = {5, 7, 11, 13}
    cf = []
    groups = {}
    scale = P * ep
    piv_dir = direction_mod_q(pivot, ep, ep) if transverse else None
    for p, e in sorted(rem.items()):
        if p == pivot:
            continue
        d = math.gcd(e, m)
        ff = quotient_fibers(p, e, m)
        if p in centers:
            cf.append(ff + (0,))
        else:
            tail = e // d
            if math.gcd(tail, ep) == 1:
                factor = ep - 1
            elif transverse:
                ldir = direction_mod_q(p, e, ep)
                factor = (ep - 1) if (ldir is not None and ldir != piv_dir) else ep
            else:
                factor = ep
            w = d * (P // e) * factor
            groups[ff] = groups.get(ff, 0) + w
    full = (1 << (m * m)) - 1
    best = 0
    states = 0
    for fs in itertools.product(*cf):
        u = fs[0] | fs[1] | fs[2] | fs[3]
        r = full ^ u
        val = u.bit_count() * scale + r.bit_count() * P + sum(
            max((r & f).bit_count() for f in ff) * w for ff, w in groups.items()
        )
        if val > best:
            best = val
        states += 1
    bound = Fraction(best, m * m * scale)
    return {
        "cap": cap,
        "transverse": transverse,
        "pool_size": len(pool),
        "peel_steps": steps,
        "residual_size": len(rem),
        "states": states,
        "bound_exact": f"{bound.numerator}/{bound.denominator}",
        "bound_float": round(float(bound), 12),
        "strict_lt_1": bound < 1,
    }


def main():
    res = {
        "codex_p23_1350": eval_m60_pivot(1350, transverse=False),
        "transverse_p23_1350": eval_m60_pivot(1350, transverse=True),
        "codex_p23_1400": eval_m60_pivot(1400, transverse=False),
        "transverse_p23_1400": eval_m60_pivot(1400, transverse=True),
        "transverse_p23_1420": eval_m60_pivot(1420, transverse=True),
        "transverse_p23_1440": eval_m60_pivot(1440, transverse=True),
    }
    if res["codex_p23_1350"]["bound_exact"] != "1102520570029/1142762100480":
        raise RuntimeError(f"Mismatch on Codex cap-1350: {res['codex_p23_1350']['bound_exact']}")
    if res["transverse_p23_1350"]["bound_exact"] != "60412763947651/62851915526400":
        raise RuntimeError(f"Mismatch on transverse cap-1350: {res['transverse_p23_1350']['bound_exact']}")
    if res["transverse_p23_1420"]["bound_exact"] != "7470580883319511/7479377947641600":
        raise RuntimeError(f"Mismatch on transverse cap-1420: {res['transverse_p23_1420']['bound_exact']}")
    print(json.dumps(res, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
