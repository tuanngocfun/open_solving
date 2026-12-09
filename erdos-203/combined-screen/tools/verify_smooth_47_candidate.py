"""Exact arithmetic replay of the 47-smooth pure-cover proof candidate.

The cone/ray reweighting and reverse-lift argument are in SMOOTH_47_CANDIDATE.md.
This is a Python replay for independent review, not Lean or a public verdict.
Use --full to recheck all gcd indices instead of relying on the reviewed 43 seed.
"""
from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
import json
import math

from screen_smooth_47 import CERT, REPORT, build, require
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from verify_smooth_43_exclusion import (
    build_mu2, build_mu3, expect_rejection, extract_slope, factor_int, replay_peeling, verify_certificate,
)

F = Fraction
# Frozen from the numerical exploration. No optimization is required to replay.
RULES = {
    5: ((11,), None), 7: ((29,), None),
    11: ((23, 67), (1, 3)), 13: ((53, 79), (0, 1)),
    17: ((409, 307), (1, 6)), 19: ((191, 457), (1, 16)),
    23: ((47, 139), (1, 12)), 29: ((59, 349), (1, 18)),
    31: ((311, 373), (1, 11)), 37: ((149, 223), (1, 19)),
    41: ((83, 1559), (1, 36)), 43: ((431, 173), (1, 40)),
}
SMALL_DELETIONS = {
    2: ((5, 2, (1, 3)), (17, 4, (14, 1))),
    3: ((7, 1, (1, 2)), (19, 2, (1, 4))),
}
TWO_THREE_KILLED = {p for rules in SMALL_DELETIONS.values() for p, _, _ in rules}


def normals(q):
    return [(1, t) for t in range(q)] + [(0, 1)]


def check_47_direction_gate(counts):
    """Check the two nontrivial blocking-set conditions separately."""
    directions = set(normals(47))
    require(set(counts) <= directions and all(c > 0 for c in counts.values()),
            "47 direction gate: invalid histogram")
    missing = directions.difference(counts)
    require(missing, "47 direction gate: all 48 directions present")
    require(max(counts.values(), default=0) < 47,
            "47 direction gate: at least 47 parallel rows")
    return 3 * (47 + 1) // 2 - 1


def test_47_direction_gate(verified_counts):
    # Deliberately start at the production gate: an earlier slope or census
    # rejection would not test either pencil condition.
    affine = verified_counts.copy()
    affine[(1, 11)] = 1
    expect_rejection(lambda: check_47_direction_gate(affine),
                     "47 direction gate: all 48 directions present")
    parallel = verified_counts.copy()
    direction, _ = parallel.most_common(1)[0]
    parallel[direction] = 46
    require(check_47_direction_gate(parallel) == 71,
            "47 direction gate: 46 parallel rows must pass")
    parallel[direction] = 47
    expect_rejection(lambda: check_47_direction_gate(parallel),
                     "47 direction gate: at least 47 parallel rows")


def odd_local_caps(q, deleted, extra):
    """Enumerate the actual local measure at every point and every offset."""
    options = normals(q)
    require(len(deleted) in (1, 2) and len(set(deleted)) == len(deleted)
            and all(n in options for n in deleted), f"Bad deletion normals modulo {q}")
    if extra is not None:
        require(len(deleted) == 2 and extra in options and extra not in deleted,
                f"Extra ray must lie outside both deleted lines modulo {q}")
    points = []
    for x in range(q):
        for y in range(q):
            if all((a*x + b*y) % q for a, b in deleted):
                w = 2 if extra is not None and (extra[0]*x + extra[1]*y) % q == 0 else 1
                points.append((x, y, w))
    den = sum(w for _, _, w in points)
    if extra is not None:
        require(den == q*(q - 1), f"Incorrect ray normalization modulo {q}")
    result = {}
    for a, b in options:
        hist = [0] * q
        for x, y, w in points:
            hist[(a*x + b*y) % q] += w
        result[a, b] = F(max(hist), den)
        if extra is not None:
            formula = F(1, q - 1) if (a, b) in deleted else F(2 if (a, b) == extra else 1, q)
            require(result[a, b] == formula, f"Ray histogram disagrees with formula modulo {q}")
    return result


SMALL_MEASURES = {2: build_mu2(), 3: build_mu3()}


@lru_cache(maxsize=None)
def small_cap(q, k, direction):
    m = q**k
    u, v = direction
    hist = [F(0) for _ in range(m)]
    for (x, y), w in SMALL_MEASURES[q].items():
        hist[(u*x + v*y) % m] += w
    return max(hist)


def arithmetic(seed, census, *, double_rays=True):
    entries = [
        {"p": r["p"], "e": r["e"], "fd": {str(q): k for q, k in factor_int(r["e"]).items()}}
        for r in [*seed["rows"], *census["new_rows"]]
    ]
    core = replay_peeling(entries, census["peel_rounds"])
    old = [r for r in core if "47" not in r["fd"]]
    new = [r for r in core if "47" in r["fd"]]
    require((len(entries), len(core), len(old), len(new)) == (2339, 2236, 2061, 175),
            "47 proof candidate: unexpected pool size")
    require(all(r["fd"]["47"] == 1 for r in new), "47 direction gate: higher valuation")
    old_by_p = {r["p"]: r for r in old}
    require(TWO_THREE_KILLED <= old_by_p.keys(), "Missing designated small-prime exclusions")
    for q, ((p1, k1, n1), (p2, k2, n2)) in SMALL_DELETIONS.items():
        require((n1[0]*n2[1] - n1[1]*n2[0]) % q != 0,
                f"Small-factor translations are incompatible modulo {q}")
        for p, k, (u, v) in ((p1, k1, n1), (p2, k2, n2)):
            e = old_by_p[p]["e"]
            require(factor_int(e).get(q) == k and extract_slope(p, e, q, k) == (u, v)
                    and not any(mass for (x, y), mass in SMALL_MEASURES[q].items()
                                if (u*x + v*y) % q**k == 0),
                    f"Small-factor deletion failed for p={p}")
    caps = {}
    killed = set(TWO_THREE_KILLED)
    for q, (ids, extra) in RULES.items():
        require(all(p in old_by_p and q in factor_int(old_by_p[p]["e"]) for p in ids),
                f"Bad deletion rows modulo {q}")
        require(not killed.intersection(ids), f"Duplicate deletion row modulo {q}")
        killed.update(ids)
        deleted = tuple(extract_slope(p, old_by_p[p]["e"], q, 1) for p in ids)
        caps[q] = odd_local_caps(q, deleted, extra if double_rays else None)

    def w(row, strip47=False):
        p, e = row["p"], row["e"]
        if p in killed:
            return F(0)
        out = F(1)
        for q, k in factor_int(e).items():
            if strip47 and q == 47:
                continue
            if q in SMALL_MEASURES:
                t = min(k, 4 if q == 2 else 2)
                out *= small_cap(q, t, extract_slope(p, e, q, t)) / q**(k - t)
            elif q in caps:
                out *= caps[q][extract_slope(p, e, q, 1)] / q**(k - 1)
            else:
                out /= q**k
        return out

    ws = [(r, w(r)) for r in old]
    total = sum(x for _, x in ws)
    a = sum(x for r, x in ws if set(r["fd"]) <= {"2", "3"})
    b = sum(x for r, x in ws if math.gcd(r["e"], 6) == 1)
    require(0 <= a <= 1 and 0 <= b <= 1, "Overflowing bipartition weights")
    escape = 1 - total + a*b
    require(escape > 0, f"Escape gate: nonpositive lower bound {escape}")

    direction_counts = Counter(extract_slope(r["p"], r["e"], 47, 1) for r in new)
    report_hist = {(a, b): c for a, b, c in census["core_47"]["directions_with_counts"] if c}
    require(direction_counts == report_hist, "47 direction histogram disagreement")
    threshold = check_47_direction_gate(direction_counts)
    missing = [n for n in normals(47) if n not in direction_counts]
    require(missing == [(1, 11)] and max(direction_counts.values()) == 7,
            "47 direction gate: no certified nontrivial blocking-set bound")
    threshold = 3 * (47 + 1) // 2 - 1
    terms = [min(F(1), w(r, strip47=True) / escape) for r in new]
    mean = sum(terms)
    require(mean < threshold, f"Capped-mean gate: {mean} >= {threshold}")
    return {
        "old_weight_upper": total, "two_three_weight_upper": a, "odd_weight_upper": b,
        "escape_floor": escape, "capped_mean_upper": mean,
        "terms_capped_at_one": sum(x == 1 for x in terms),
        "line_lower_bound": threshold, "slack": threshold - mean,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="recheck all 9,639 gcd indices")
    args = parser.parse_args()
    seed = json.loads(CERT.read_text())
    verify_certificate(seed)
    census = build(args.full)
    require(json.dumps(census, indent=2, sort_keys=True) + "\n" == REPORT.read_text(), "Recomputed census differs from pinned report")
    result = arithmetic(seed, census)
    require(result["escape_floor"] == F(14022278371315184780020918752247, 1444872543306436787500792074240000)
            and result["capped_mean_upper"] == F(892160744931224037349539750405097, 14022278371315184780020918752247)
            and result["terms_capped_at_one"] == 31, "Exact arithmetic regression")
    test_47_direction_gate(Counter({
        (a, b): c for a, b, c in census["core_47"]["directions_with_counts"] if c
    }))
    try:
        arithmetic(seed, census, double_rays=False)
    except ValueError as exc:
        require(str(exc).startswith("Escape gate:"), f"Unexpected uniform-control failure: {exc}")
        print(f"Negative control reached the intended gate: {exc}")
    else:
        raise AssertionError("Replacing the double-ray measures should fail the escape gate")
    for name, val in result.items():
        print(f"{name}: {val} (~{float(val):.11f})")
    print("47-smooth candidate finite arithmetic passed; this is not an unrestricted exclusion.")


if __name__ == "__main__":
    main()
