"""Exact pure-cover replay for joint orders at most 35,000; stdlib only."""
import json
from collections import defaultdict
from pathlib import Path

from screen_smooth_47 import peel, require, residual
from verify_mod36_smooth53 import (
    CERTIFICATE as BASE_MEASURES, coefficients, evaluate, factor_int, is_prime_exact, negative_controls,
    orbit_representatives,
)

DATA = Path(__file__).resolve().parents[1] / 'data'
CAP = 35_000


def verify_pool():
    rows = {}
    by_order = defaultdict(list)
    for line in (DATA / 'order35000_pool.txt').read_text().splitlines():
        p, e = map(int, line.split())
        require(p > 3 and p not in rows and 1 <= e <= CAP and is_prime_exact(p),
                f'invalid prime/order pair {(p, e)}')
        require(pow(2, e, p) == pow(3, e, p) == 1 and
                all(pow(2, e//q, p) != 1 or pow(3, e//q, p) != 1
                    for q in factor_int(e)), f'inexact joint order at {p}')
        rows[p] = e
        by_order[e].append(p)
    for d in range(1, CAP + 1):
        require(residual(d, by_order) == 1, f'nonunit gcd residual at order {d}')
    require(len(rows) == 5713, 'unexpected complete pool size')

    # Omit a real prime at its minimal order, not a malformed input.
    by_order[106].remove(107)
    require(residual(106, by_order) == 107, 'omission test did not expose prime 107')
    return rows


def main():
    raw = verify_pool()
    live, rounds = peel(raw)
    require(len(live) == 1704 and [len(r) for r in rounds] == [1065, 2],
            'unexpected reverse-peeling ledger')
    print(f'{CAP} unit gcd residuals; {len(raw)} -> {len(live)} primes; '
          'omission exposes residual 107', flush=True)
    core = {p: raw[p] for p in sorted(live)}
    cert = json.loads((DATA / 'order35000_mod36.json').read_text())
    anchors = {int(q): ps for q, ps in cert['anchors'].items()}
    require(all(q >= 5 and is_prime_exact(q) for q in anchors),
            'deletion coordinates must be odd primes at least five')
    groups = coefficients(core, anchors)
    reps = orbit_representatives(core)
    weights = json.loads(BASE_MEASURES.read_text())["weights"]
    require(len(weights) == len(reps), 'one vector is required per orbit')
    bounds = [evaluate(groups, rep, w) for rep, w in zip(reps, weights)]
    for rep, bound in zip(reps, bounds):
        print(rep, f'{float(bound):.12f}', bound)
    negative_controls(core, anchors, groups, reps[0], weights[0])
    worst = max(bounds)
    print('worst=', worst, 'at', reps[bounds.index(worst)], 'escape >=', float(1-worst))
    require(worst < 1, 'no strict exclusion obtained')


if __name__ == '__main__':
    main()
