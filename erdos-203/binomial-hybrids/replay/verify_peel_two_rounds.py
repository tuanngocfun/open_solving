"""Independently exercise the two CRT lifts against original modular powers."""
import json
import random
from math import gcd

from gen_peel_round1_survivors import CERT, HERE
from gen_peel_round2_blocks import round2_data
from verify_peel43_rows import require
from verify_peel_higher_rows import rebuild


def hit(x, y, p):
    return pow(2, x, p) * pow(3, y, p) % p


def lift(blocks, extra, x, y, target):
    a, b, period = 0, 0, 1

    def merge(m, u, v):
        nonlocal a, b, period
        require(gcd(period, m) == 1, "noncoprime CRT moduli")
        inv = pow(period, -1, m)
        a += period * ((u - a) * inv % m)
        b += period * ((v - b) * inv % m)
        period *= m

    for q, j, rows in blocks:
        upper, lower = q**j, q**(j-1)
        projected = [(p, e // upper, pow(target[p], e // upper, p)) for p, e, _, _ in rows]
        cell = next((u, v) for u in range(x % lower, upper, lower)
                    for v in range(y % lower, upper, lower)
                    if all(pow(hit(u, v, p), d, p) != z for p, d, z in projected))
        merge(upper, *cell)
    for m in extra:
        merge(m, x % m, y % m)
    require(all(a % m == x % m and b % m == y % m for m in extra),
            "untouched CRT coordinate changed")
    return a, b


def main():
    cert = json.loads(CERT.read_bytes())
    first, survivors = rebuild(cert, (HERE / "lean" / "PeelHigherBatch.lean").read_text())
    second, extra, period, core = round2_data(cert, survivors)
    first = [(q, j, rows) for (q, j), rows in first.items()]
    rng = random.Random(203_43_2)
    core_ps = {r["p"] for r in core}
    for _ in range(20):
        x, y = rng.randrange(10**9), rng.randrange(10**9)
        target = {}
        for r in cert["rows"]:
            p = r["p"]
            if p in core_ps:
                value = (hit(x, y, p) + rng.randrange(1, p)) % p
            else:
                value = (0, hit(x, y, p), rng.randrange(p))[rng.randrange(3)]
            target[p] = value
        u, v = lift(second, extra, x, y, target)
        require(all(hit(u, v, p) == hit(x, y, p) for p in core_ps), "a Round 2 survivor moved")
        require(all(hit(u, v, r["p"]) != target[r["p"]] for r in survivors),
                "Round 2 failed to preserve avoidance")
        a, b = lift(first, [], u, v, target)
        require(all(hit(a, b, r["p"]) == hit(u, v, r["p"]) for r in survivors),
                "a Round 1 survivor moved")
        require(all(hit(a, b, p) != z for p, z in target.items()), "combined lift failed")
    reduced = period // 43
    require(all(reduced % m == 0 for m in extra if m != 43),
            "omission witness changed another untouched coordinate")
    require(all(reduced % q**(j-1) == 0 for q,j,_ in second),
            "omission witness changed an affected lower coordinate")
    require(hit(reduced, 0, 431) != hit(0, 0, 431),
            "omission witness did not move the core hit")
    print("20 direct-power fixtures passed for the composed 2040 → 2067 → 2156 lift.")
    print("Omitting only mod 43 changes the original hit at p=431.")


if __name__ == "__main__":
    main()
