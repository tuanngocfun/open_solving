"""Rebuild the higher-power data and partition of the first peel round."""

from math import gcd, isqrt, prod
from pathlib import Path
import json
import random
import re
import sys

from verify_peel43_rows import EXPECTED_COUNTS, recompute, require

HERE = Path(__file__).resolve().parents[1]


def higher_rows(cert, q, j, n):
    lower = q ** (j - 1)
    upper = lower * q
    selected = [r for r in cert["rows"] if r["e"] % upper == 0]
    require(len(selected) == n, f"wrong row count in ({q},{j})")
    out = []
    for row in selected:
        p, e = row["p"], row["e"]
        require(p > 3 and all(p % i for i in range(2, isqrt(p) + 1)), f"not prime: {p}")
        require(e % (upper * q) != 0, f"higher valuation at {p}")
        require(pow(2, e, p) == pow(3, e, p) == 1, f"joint order fails at {p}")
        require(all(e % k or pow(2, e // k, p) != 1 or pow(3, e // k, p) != 1
                    for k in range(2, e + 1)), f"joint order not minimal at {p}")
        g, h = pow(2, e // upper, p), pow(3, e // upper, p)
        swap = pow(g, lower, p) == 1
        if swap:
            g, h = h, g
        require(pow(g, upper, p) == 1 and pow(g, lower, p) != 1,
                f"wrong generator order at {p}")
        slope = next((i for i in range(upper) if pow(g, i, p) == h), None)
        require(slope is not None, f"missing slope at {p}")
        if q >= 5:
            reduced = (slope % q, 1) if swap else (1, slope % q)
            require(list(reduced) == row["odd_slopes"][str(q)],
                    f"direction mismatch at {p}")
        out.append((p, e, slope, swap))
    return sorted(out)


def match_block(source, q, j, rows):
    block = re.search(rf"^def rows{q} : List PowerRow :=\s*\[([^\]]*)\]", source, re.M)
    require(block is not None, f"missing Lean rows for {q}")
    literals = re.findall(r"⟨\s*(\d+),\s*(\d+),\s*(\d+),\s*(true|false)\s*⟩", block[1])
    lean_rows = [(int(p), int(e), int(s), swap == "true") for p,e,s,swap in literals]
    require(lean_rows == rows, f"Lean block ({q},{j}) does not match rebuilt rows")
    lower = q**(j-1)
    definition = re.search(rf"^def block{q} : LocalBlock :=\s*checkedPowerBlock (\d+) (\d+) ",
                           source, re.M)
    require(definition is not None and tuple(map(int, definition.groups())) == (q, lower),
            f"wrong Lean modulus for ({q},{j})")


def rebuild(cert, source):
    round_one = cert["smooth43_peel_rounds"][0]
    blocks = {}
    higher = []
    for q, j, n in round_one:
        if j == 2:
            rows = [(p,e,s,False) for p,e,s in recompute(cert, q)]
        else:
            rows = higher_rows(cert, q, j, n)
            match_block(source, q, j, rows)
            higher.append(q)
        blocks[q,j] = rows
    require(set(EXPECTED_COUNTS) == {q for q,j,_ in round_one if j == 2},
            "square partition changed")
    defined = re.search(r"^def firstRoundBlocks : List LocalBlock :=\s*\[([^\]]*)\] \+\+ squareBlocks",
                        source, re.M)
    require(defined is not None and list(map(int, re.findall(r"block(\d+)", defined[1]))) == higher,
            "Lean first-round assembly differs from the ledger")
    ids = [p for rows in blocks.values() for p,_,_,_ in rows]
    require(len(set(ids)) == len(ids) == 89, "expected 89 distinct first-round rows")
    require(sum(len(blocks[q,j]) for q,j,_ in round_one if j != 2) == 28,
            "expected 28 higher-power rows")
    removed = set(ids)
    surviving = [r for r in cert["rows"] if r["p"] not in removed]
    lower_period = prod(q**(j-1) for q,j,_ in round_one)
    require(len(surviving) == 2067 and all(lower_period % r["e"] == 0 for r in surviving),
            "surviving orders must divide the lower period")
    return blocks, surviving


def smoke_tests(blocks, surviving):
    """Independent direct-power and CRT checks; not the universal proof."""
    rng = random.Random(203_29_3)
    for _ in range(30):
        x, y = (rng.randrange(10**9) for _ in range(2))
        A = B = 0
        modulus = 1
        full_targets = {}
        for (q,j), rows in blocks.items():
            lower, upper = q**(j-1), q**j
            targets = {}
            for p,e,_,_ in rows:
                mode = rng.randrange(3)
                z = 0 if mode == 0 else rng.randrange(p)
                if mode == 1:
                    z = pow(2, rng.randrange(100000), p) * pow(3, rng.randrange(100000), p) % p
                targets[p] = pow(z, e//upper, p)
                full_targets[p] = z
            X,Y = next((a,b) for a in range(x%lower, upper, lower)
                       for b in range(y%lower, upper, lower)
                       if all(pow(pow(2,a,p)*pow(3,b,p)%p, e//upper, p) != targets[p]
                              for p,e,_,_ in rows))
            require(gcd(modulus, upper) == 1, "non-coprime CRT grid")
            inv = pow(modulus, -1, upper)
            A += modulus * (((X-A)*inv) % upper)
            B += modulus * (((Y-B)*inv) % upper)
            modulus *= upper
        require(all(A % q**(j-1) == x % q**(j-1) and B % q**(j-1) == y % q**(j-1)
                    for q,j in blocks), "lower cells not preserved")
        require(all(pow(2,A,p)*pow(3,B,p)%p != t for p,t in full_targets.items()),
                "an original prime target was not avoided")
        require(all(pow(2,A,r["p"])*pow(3,B,r["p"]) % r["p"] ==
                    pow(2,x,r["p"])*pow(3,y,r["p"]) % r["p"] for r in surviving),
                "a survivor hit moved")
    print("30 direct-power examples passed, including all 2067 survivor values per example.")


if __name__ == "__main__":
    cert = json.loads((HERE.parent / "combined-screen" / "smooth_43_certificate.json").read_text())
    blocks, surviving = rebuild(cert, (HERE / "lean" / "PeelHigherBatch.lean").read_text())
    print("All 89 first-round rows match: 61 square, 28 higher-power; 2067 survivor orders divide the lower period.")
    if "--fixtures" in sys.argv:
        smoke_tests(blocks, surviving)
