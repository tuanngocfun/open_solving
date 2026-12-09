"""Bounded 53 pilot: freeze q<=43 measures and try pairs of mod-47 anchors."""

from collections import defaultdict
from fractions import Fraction as F
import json
import math

from screen_smooth_47 import CERT, REPORT, build, peel, require
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from verify_smooth_43_exclusion import extract_slope, factor_int
from verify_smooth_47_candidate import (
    RULES, SMALL_MEASURES, TWO_THREE_KILLED, odd_local_caps, small_cap,
)

def fixed_measure_pilot(old):
    """Freeze the candidate's measures at q <= 43, then optimize only two
    deletion rows at 47. Compute an escape lower bound for the 53-free core,
    not the actual escaping mass and not a test of every product measure.
    """
    killed = TWO_THREE_KILLED | {p for ids, _ in RULES.values() for p in ids}
    caps = {q: odd_local_caps(q, tuple(extract_slope(p, old[p], q, 1) for p in ids), ray)
            for q, (ids, ray) in RULES.items()}

    def stripped_weight(p, e):
        if p in killed:
            return F(0)
        w = F(1)
        for q, k in factor_int(e).items():
            if q == 47:
                require(k == 1, 'pilot assumes no surviving 47-squared old row')
            elif q in SMALL_MEASURES:
                t = min(k, 4 if q == 2 else 2)
                w *= small_cap(q, t, extract_slope(p, e, q, t)) / q**(k - t)
            else:
                w *= caps[q][extract_slope(p, e, q, 1)] / q**(k - 1)
        return w

    weights = {p: stripped_weight(p, e) for p, e in old.items()}
    base = [p for p, e in old.items() if e % 47]
    A = sum(weights[p] for p in base if set(factor_int(old[p])) <= {2, 3})
    # L = 1 - W + A*B. For a row counted in the odd family B its
    # net coefficient in W-A*B is (1-A), otherwise it is 1.
    cost = {p: w*(1-A if math.gcd(old[p], 6) == 1 else 1) for p, w in weights.items()}
    L0 = 1 - sum(cost[p] for p in base)
    normal = {p: extract_slope(p, e, 47, 1) for p, e in old.items() if e % 47 == 0}
    require((1, 11) not in normal.values(), 'doubled normal is no longer empty among old rows')
    H = defaultdict(F)
    for p, n in normal.items():
        H[n] += cost[p]
    uniform_floor = L0 - sum(H.values()) / 47
    # On an old row, a non-deleted direction costs 1/47 and either
    # deleted direction costs 1/46. The two actual anchor rows cost zero.
    # The doubled direction only affects 53-divisible rows, not this floor.
    best = None
    ids = sorted(normal)
    pairs = 0
    for i, p in enumerate(ids):
        for v in ids[i + 1:]:
            n, m = normal[p], normal[v]
            if n == m:
                continue
            pairs += 1
            L = uniform_floor - (H[n] + H[m])/(46*47) + (cost[p] + cost[v])/46
            if best is None or L > best[0]:
                best = L, p, v
    L, p, v = best
    chosen = {normal[p], normal[v]}
    # Recompute the winning floor as 1-W+A*B from row weights, not H.
    replay_weights = {t: (F(0) if t in (p, v) else w/(46 if normal[t] in chosen else 47))
                      if t in normal else w for t, w in weights.items()}
    B = sum(w for t, w in replay_weights.items() if math.gcd(old[t], 6) == 1)
    require(F(0) <= A <= 1 and F(0) <= B <= 1 and 1 - sum(replay_weights.values()) + A*B == L,
            'best 47 anchor-pair floor did not replay')
    require(pairs == 14918 and (p, v) == (283, 941) and L == F(-1104814361490879645064899855721,
                                               71785422341863138491054151680000),
            'fixed-measure pilot regression')
    return {'candidate_pairs': pairs, 'best_anchor_pair': [p, v], 'best_escape_floor': str(L),
            'uniform_47_baseline_floor': str(uniform_floor),
            'interpretation': 'No positive certified floor in this fixed family; not evidence of a cover.'}



if __name__ == "__main__":
    # screen_smooth_53.py checks that the 53-free core is exactly this
    # 47-smooth core (including no resurrections). Reuse it for the pilot.
    prior = build(False)
    require(json.dumps(prior, indent=2, sort_keys=True) + "\n" == REPORT.read_text(),
            "47-smooth seed differs from committed census")
    rows = {r["p"]: r["e"] for r in json.loads(CERT.read_text())["rows"] + prior["new_rows"]}
    core, _ = peel(rows)
    require(len(core) == 2236, "unexpected 53-free core size")
    print(json.dumps(fixed_measure_pilot({p: rows[p] for p in core}), indent=2))
