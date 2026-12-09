"""Direct-power spot checks of the concrete base/fiber projection."""
import json
import random
from math import gcd

from gen_peel_round1_survivors import CERT, HERE
from gen_peel_round2_blocks import round2_data
from verify_peel43_rows import require
from verify_peel_higher_rows import rebuild
from verify_peel_two_rounds import hit


def main():
    cert = json.loads(CERT.read_bytes())
    _, survivors = rebuild(cert, (HERE / "lean" / "PeelHigherBatch.lean").read_text())
    _, _, period, core = round2_data(cert, survivors)
    base, residue = divmod(period, 43)
    require(residue == 0 and gcd(base, 43) == 1, "wrong period decomposition")
    inv = pow(base, -1, 43)
    rng = random.Random(43_203)
    old = [r["p"] for r in core if r["e"] % 43]
    fresh = [r["p"] for r in core if r["e"] % 43 == 0]
    require((len(old), len(fresh)) == (1855, 185), "wrong partition")
    for _ in range(20):
        x, y = rng.randrange(base), rng.randrange(base)
        u, v = rng.randrange(43), rng.randrange(43)
        a, b = x + base * ((u - x) * inv % 43), y + base * ((v - y) * inv % 43)
        require((a % base, b % base, a % 43, b % 43) == (x, y, u, v),
                "CRT reconstruction failed")
        require(all(hit(a, b, p) == hit(x, y, p) for p in old), "old hit moved")
        require(all(pow(hit(a, b, p), 43, p) == hit(43*x, 43*y, p)
                    for p in fresh), "fresh projected event moved")
    # Dropping the projection is not valid even for a single core prime.
    require(431 in fresh and hit(base, 0, 431) != hit(0, 0, 431),
            "the unprojected hit should change at fixed base coordinates")
    print("20 direct-power checks passed on all 1,855 old and 185 fresh rows.")
    print("At p=431 the actual hit can change within one base fiber; its projection cannot.")


if __name__ == "__main__":
    main()
