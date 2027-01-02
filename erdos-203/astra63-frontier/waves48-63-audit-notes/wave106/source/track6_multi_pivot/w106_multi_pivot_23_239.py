import itertools
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

PKG_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PKG_ROOT / "track1_mod36_pivot"))
from w106_transverse_pivot_and_anchors import peel_pool, quotient_fibers


def eval_multi_pivot(cap, pivots, m=60):
    _, rem, _ = peel_pool(cap)
    P = math.lcm(*rem.values())
    piv_orders = [rem[q] for q in pivots]
    E_piv = 1
    for ep in piv_orders:
        E_piv *= ep
    surv_num = 1
    for ep in piv_orders:
        surv_num *= (ep - 1)
    piv_union_num = E_piv - surv_num
    scale = P * E_piv
    centers = {5, 7, 11, 13}
    piv_set = set(pivots)
    cf = []
    groups = {}
    for p, e in sorted(rem.items()):
        if p in piv_set:
            continue
        d = math.gcd(e, m)
        ff = quotient_fibers(p, e, m)
        if p in centers:
            cf.append(ff + (0,))
        else:
            tail = e // d
            num_factor = 1
            for ep in piv_orders:
                num_factor *= (ep - 1) if math.gcd(tail, ep) == 1 else ep
            w = d * (P // e) * num_factor
            groups[ff] = groups.get(ff, 0) + w
    full = (1 << (m * m)) - 1
    best = 0
    for fs in itertools.product(*cf):
        u = fs[0] | fs[1] | fs[2] | fs[3]
        r = full ^ u
        val = u.bit_count() * scale + r.bit_count() * P * piv_union_num + sum(
            max((r & f).bit_count() for f in ff) * w for ff, w in groups.items()
        )
        if val > best:
            best = val
    bound = Fraction(best, m * m * scale)
    return {
        "cap": cap,
        "pivots": list(pivots),
        "residual_size": len(rem),
        "bound_exact": f"{bound.numerator}/{bound.denominator}",
        "bound_float": round(float(bound), 12),
        "strict_lt_1": bound < 1,
    }


def main():
    out = {
        "single_p23_1359": eval_multi_pivot(1359, [23]),
        "single_p23_1360": eval_multi_pivot(1360, [23]),
        "two_pivot_23_239_1360": eval_multi_pivot(1360, [23, 239]),
        "two_pivot_23_239_1427": eval_multi_pivot(1427, [23, 239]),
        "two_pivot_23_239_1428": eval_multi_pivot(1428, [23, 239]),
    }
    if out["two_pivot_23_239_1427"]["bound_exact"] != "424845110725879/424964656116000":
        raise RuntimeError(f"Mismatch at cap 1427: {out['two_pivot_23_239_1427']['bound_exact']}")
    if not out["two_pivot_23_239_1427"]["strict_lt_1"]:
        raise RuntimeError("Expected 2-pivot (23, 239) at cap 1427 < 1")
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
