"""Exact, offset-uniform numerical pilot for the 47-smooth research handoff.

Use the separately replayed census as input. This script neither searches
for arbitrary-offset witnesses nor claims a 47-smooth exclusion.
Requires the same SymPy/gmpy2 dependencies as combined_screen.py.
"""
from __future__ import annotations

import argparse
import json
import math
from fractions import Fraction
from functools import lru_cache

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from combined_screen import PrimeRowBuilder, compute_w_peel
from verify_smooth_43_exclusion import (
    CERT_PATH, HERE, build_mu2, build_mu3, replay_peeling, verify_certificate,
)

F = Fraction


def critical_mass(weights: list[F], threshold: int) -> F:
    """Solve sum min(1,w/E)=threshold by checking the exact linear pieces."""
    weights = sorted(weights, reverse=True)
    if sum(w > 0 for w in weights) < threshold:
        return F(0)
    tail = sum(weights)
    for k in range(threshold):
        candidate = tail / (threshold - k)
        if (k == 0 or weights[k - 1] >= candidate) and weights[k] <= candidate:
            if sum(min(F(1), w / candidate) for w in weights) != threshold:
                raise ValueError("Critical mass does not reproduce the threshold")
            return candidate
        tail -= weights[k]
    raise ValueError("No critical mass found")


def configure(rows: list[dict]):
    """Reoptimize a product strategy on these already-peeled old rows."""
    _, meta = compute_w_peel(rows, disable_peel=True)
    strat = {int(r): (kind, ids, tuple(slope) if slope else None)
             for r, (kind, ids, slope) in meta["strat"].items()}
    by_p = {r["p"]: r for r in rows}
    base_measures = {2: build_mu2(), 3: build_mu3()}

    def upper(row: dict, strip: tuple[int, ...] = ()) -> F:
        d = row["e"]
        for q in strip:
            d //= q ** row["fd"].get(str(q), 0)
        w = F(1, d) * F(*row["i2"]) * F(*row["i3"])
        for sr, normal in row["odd_slopes"].items():
            q = int(sr)
            if q in strip or q not in strat:
                continue
            kind, killed, s0 = strat[q]
            if row["p"] in killed:
                return F(0)
            if kind == "2line" or (kind == "1line" and tuple(normal) == s0):
                w *= F(q, q - 1)
        return w

    @lru_cache(maxsize=None)
    def small_r_min(q: int, k: int, normal: tuple[int, int]) -> F:
        modulus = q**k
        hist = [F(0) for _ in range(modulus)]
        u, v = normal
        for (x, y), mass in base_measures[q].items():
            hist[(u*x + v*y) % modulus] += mass
        return min(hist)

    exclusions = {
        q: tuple(tuple(by_p[p]["odd_slopes"][str(q)]) for p in killed)
        for q, (_, killed, _) in strat.items() if killed
    }
    for q, normals in exclusions.items():
        if len(normals) == 2:
            (u, v), (s, t) = normals
            if (u*t - v*s) % q == 0:
                raise ValueError(f"Dependent deleted directions modulo {q}")

    @lru_cache(maxsize=None)
    def odd_r_min(q: int, normal: tuple[int, int]) -> F:
        removed = exclusions.get(q, ())
        if not removed:
            return F(1, q)
        # Translate one excluded line to zero, or translate the unique
        # intersection of two nonparallel excluded lines to zero. This
        # permutes the possible offsets of the row being bounded.
        u, v = normal
        hist = [0] * q
        for x in range(q):
            for y in range(q):
                if all((a*x + b*y) % q for a, b in removed):
                    hist[(u*x + v*y) % q] += 1
        return F(min(hist), sum(hist))

    def lower(row: dict) -> F:
        if upper(row) == 0:
            return F(0)
        w = F(1)
        for sq, exponent in row["fd"].items():
            q = int(sq)
            if q in base_measures:
                k = min(exponent, 4 if q == 2 else 2)
                w *= small_r_min(q, k, tuple(row[f"s{q}"])) / q**(exponent - k)
            else:
                w *= odd_r_min(q, tuple(row["odd_slopes"][sq])) / q**(exponent - 1)
        return w

    return upper, lower


def overlap(rows: list[dict], upper):
    total = sum(map(upper, rows))
    a = sum(upper(r) for r in rows if not r["odd_slopes"])
    b = sum(upper(r) for r in rows if math.gcd(r["e"], 6) == 1)
    if not (0 <= a <= 1 and 0 <= b <= 1):
        raise ValueError("Disjoint-coordinate overlap majorants exceed one")
    return total, 1 - total + a*b


def best_bipartition(rows: list[dict], upper):
    """Maximize the two independent-block correction over every factor split."""
    factors = sorted({int(q) for r in rows for q in r["fd"]})
    if not 2 <= len(factors) <= 14:
        raise ValueError("Expected 2..14 complementary factors")
    bits = {q: 1 << i for i, q in enumerate(factors)}
    ws = [upper(r) for r in rows]
    den = math.lcm(*(w.denominator for w in ws))
    sums = [0] * (1 << len(factors))
    for row, w in zip(rows, ws, strict=True):
        mask = sum(bits[int(q)] for q in row["fd"])
        sums[mask] += w.numerator * (den // w.denominator)
    for bit in bits.values():
        for mask in range(len(sums)):
            if mask & bit:
                sums[mask] += sums[mask ^ bit]
    full = len(sums) - 1
    # Fix the first factor on the left to count each split once.
    pairs = ((sums[m] * sums[full ^ m], m) for m in range(1, full, 2)
             if sums[m] <= den and sums[full ^ m] <= den)
    best, mask = max(pairs, default=(0, 1))
    return F(1) - F(sums[full], den) + F(best, den*den), [
        [q for q in factors if mask & bits[q]],
        [q for q in factors if not mask & bits[q]],
    ]


def forest_correction(rows: list[dict], lower, anchors: int):
    """Kruskal on a bounded edge set; only disjoint supports get an edge."""
    candidates = sorted(
        ((lower(r), r["p"], r["e"]) for r in rows), reverse=True,
    )
    candidates = [(w, p, e) for w, p, e in candidates if w > 0]
    edges = []
    for i, (w, p, e) in enumerate(candidates[:anchors]):
        for w2, p2, e2 in candidates[i+1:]:
            if math.gcd(e, e2) == 1:
                edges.append((w*w2, p, p2))
    parent = {p: p for _, p, _ in candidates}

    def root(p):
        while parent[p] != p:
            parent[p] = parent[parent[p]]
            p = parent[p]
        return p

    forest = []
    for w, p, q in sorted(edges, reverse=True):
        p0, q0 = root(p), root(q)
        if p0 != q0:
            parent[p0] = q0
            forest.append([p, q, str(w)])
    return sum((F(w) for _, _, w in forest), F(0)), forest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--anchors", type=int, default=32, choices=range(1, 65), metavar="1..64")
    args = parser.parse_args()
    reviewed = json.loads(CERT_PATH.read_text())
    verify_certificate(reviewed)
    census = json.loads((HERE / "data" / "smooth_47_census.json").read_text())
    builder = PrimeRowBuilder([])
    rows = [builder.get_or_build(r["p"], r["e"]) for r in [*reviewed["rows"], *census["new_rows"]]]
    core = replay_peeling(rows, census["peel_rounds"])
    # Use the same fresh 47 core for both pilots, not the reviewed 43 core.
    old = [r for r in core if "47" not in r["fd"]]
    base = [r for r in old if "43" not in r["fd"]]
    pure43 = [r for r in old if "43" in r["fd"]]
    new47 = [r for r in core if "47" in r["fd"]]
    if (len(old), len(base), len(pure43), len(new47)) != (2061, 1875, 186, 175):
        raise ValueError("Unexpected cohort sizes; rerun census before interpreting the pilot")
    upper, lower = configure(old)
    if any(not 0 <= lower(r) <= upper(r) <= 1 for r in old):
        raise ValueError("Inconsistent local/product mass bounds")
    total, direct_floor = overlap(old, upper)
    critical = critical_mass([upper(r, (47,)) for r in new47], 71)
    best_direct, best_direct_split = best_bipartition(old, upper)
    correction, forest = forest_correction(old, lower, args.anchors)
    # Combine only on disjoint *row families*: the bipartition covers
    # A and B; the forest below only subtracts overlap among other rows.
    left, right = map(set, best_direct_split)
    remainder = [r for r in old if (support := set(map(int, r["fd"])))
                 and not (support <= left or support <= right)]
    remainder_correction, remainder_forest = forest_correction(remainder, lower, args.anchors)
    combined_floor = best_direct + remainder_correction
    threshold = total - 1 + critical
    upper41, _ = configure(base)
    _, base_floor = overlap(base, upper41)
    best_base, best_base_split = best_bipartition(base, upper41)
    if not 0 < base_floor <= best_base:
        raise ValueError("No positive base floor for the marginal diagnostics")
    def caps(rs, strip, floor):
        return sum(min(F(1), upper41(r, strip) / floor) for r in rs)

    print(json.dumps({
        "status": "pilot only; no 47-smooth exclusion certified",
        "direct_overlap_escape_floor": str(direct_floor),
        "best_direct_bipartition_floor": str(best_direct),
        "best_direct_bipartition": best_direct_split,
        "critical_positive_escape_mass": str(critical),
        "required_forest_correction_strictly_above": str(threshold),
        "forest_correction": str(correction),
        "forest_slack": str(correction - threshold),
        "forest_anchors_requested": args.anchors,
        "forest_edges": forest,
        "disjoint_family_combined_floor": str(combined_floor),
        "disjoint_family_combined_slack": str(combined_floor - critical),
        "remainder_forest_edges": remainder_forest,
        "base41_escape_floor": str(base_floor),
        "best_base41_bipartition_floor": str(best_base),
        "best_base41_bipartition": best_base_split,
        "marginal_pure43_mean_upper": str(caps(pure43, (43,), base_floor)),
        "marginal_all47_mean_upper": str(caps(new47, (43, 47), base_floor)),
        "best_base_marginal_pure43_mean_upper": str(caps(pure43, (43,), best_base)),
        "best_base_marginal_all47_mean_upper": str(caps(new47, (43, 47), best_base)),
    }, indent=2))


if __name__ == "__main__":
    main()
