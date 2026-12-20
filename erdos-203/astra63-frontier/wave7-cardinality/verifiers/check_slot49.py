"""Verify saturated price envelopes for extending the checked slot 49.

The covered order census and the local deletion-law lemma are premises.
This code checks the rational cap comparisons, not those premises.
"""
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
import json
from math import gcd, isqrt, prod
from pathlib import Path
import sys

if not __debug__:
    sys.exit("Do not use python -O.")

HERE = Path(__file__).resolve().parent
H, K = 600_000, 49

def require(test, message):
    if not test:
        raise ValueError(message)

def main():
    spec = spec_from_file_location("wave7_low", HERE / "verify_noncube_hardened.py")
    low = module_from_spec(spec)
    spec.loader.exec_module(low)
    deps = low.resolve_deps(HERE.parent / "dependencies")
    f = low.load_frontier_base(deps)
    _, census = low.load_json_strict(deps["census_mixed100k"])
    _, tails = low.load_json_strict(deps["odd_tails"])
    keys = ({(0, g) for g in (9, 16, 18, 36, 48, 72, 144)}
            | {(1, 1)} | {(2, 2**a * 3**b) for a,b in product(range(5), range(3)) if a or b})
    caps = {(b,g): F(*values[K]) for b,g,values in tails}
    require(len(tails) == len(keys) and set(caps) == keys, "Wrong tail partition")
    require(all(len(values) == K + 1 for _,_,values in tails), "Wrong number of cap slots")
    variable = {q:len(a) for q,a in f.anchors.items() if q <= 97 and len(a) >= 2}
    for q, n in variable.items():
        local = [F(q*q,q*q-1), F(q,q-1)] + [
            F(q*(q-1),(q-1)*(q-j+1)-1) for j in range(2,n)]
        require(max(local) <= f.fl[q], f"Unsound full factor at {q}")
    require(F(25,24)**7 <= 5 and all(c**7 <= q for q,c in f.fl.items()),
            "Bad local seventh-power inequality")
    for (b,g), c in caps.items():
        require(c > 0 and ((H+1)*c >= 1 if b == 0 else g*(H+1)**6*c**7 >= 1),
                f"Bad beyond-H guard at {(b,g)}")

    extra = tuple(tuple(row) for row in census["extra"])
    supports = [(sum(variable.get(q,0) for q in f.fac(e)),p,e)
                for p,e,*_ in f.finite_profiles(extra) if p != 37]
    require(len(supports) == 6159 and max(supports)[0] <= K, "Unsaturated genuine finite row")
    orders = {r[0] for r in census["orders"]}
    require(len(orders) == len(census["orders"]), "Duplicate listed order")
    spf = list(range(H+1))
    for q in range(2,isqrt(H)+1):
        if spf[q] == q:
            for m in range(q*q,H+1,q):
                if spf[m] == m:
                    spf[m] = q
    worst = (F(0),0)
    wide, checked = 0, 0
    for e in range(40_001,H+1):
        if e in orders:
            continue
        checked += 1
        parts = []
        x = e
        while x > 1:
            q = spf[x]
            parts.append(q)
            while x % q == 0:
                x //= q
        g = gcd(e,144)
        b = 0 if parts[-1] <= 3 else 1 if g == 1 else 2
        ratio = prod((f.fl.get(q,F(q*q,q*q-1)) for q in parts if q >= 5), start=F(1,e)) / caps[b,g]
        require(ratio <= 1, f"Saturated finite tail fails at {e}: {ratio}")
        if sum(variable.get(q,0) for q in parts) > K:
            wide += 1
            worst = max(worst,(ratio,e))
    require((checked, wide, worst) == (546860,94,(F(37,207),500714)), "Unexpected replay summary")
    print(json.dumps({"status":"PASS","analytic_types":len(keys),"genuine_rows":len(supports),
        "max_genuine_support":max(supports)[0],"omitted_orders_checked":checked,
        "support_exceeds_49":wide,"worst_large_support_order":worst[1],
        "worst_large_support_ratio":str(worst[0])},indent=2))

if __name__ == "__main__":
    main()
