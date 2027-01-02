"""Exact pure-cover replay for joint orders at most 60,000 (and 50k/52k/55k); stdlib only."""
import argparse
import hashlib
import json
from collections import defaultdict
from pathlib import Path

from screen_smooth_47 import peel, require, residual
from verify_mod36_smooth53 import (
    coefficients, evaluate, factor_int, is_prime_exact, negative_controls,
    orbit_representatives,
)

HERE = Path(__file__).resolve().parent
POOL_FILE = HERE / 'order60000_pool.txt'
EXPECTED_POOL_SHA256 = '383a2fc8df914c40741cc94e2d13317d83ddf6ec7c476203d455b2cba213a6c9'


def verify_pool(cap, check_gcds=False):
    rows = {}
    by_order = defaultdict(list)
    text = POOL_FILE.read_text()
    sha = hashlib.sha256(text.encode()).hexdigest()
    require(sha == EXPECTED_POOL_SHA256, f'pool sha256 mismatch: {sha}')
    for line in text.splitlines():
        p, e = map(int, line.split())
        if e > cap:
            continue
        require(p > 3 and p not in rows and 1 <= e <= cap and is_prime_exact(p),
                f'invalid prime/order pair {(p, e)}')
        require(pow(2, e, p) == pow(3, e, p) == 1 and
                all(pow(2, e // q, p) != 1 or pow(3, e // q, p) != 1
                    for q in factor_int(e)), f'inexact joint order at {p}')
        rows[p] = e
        by_order[e].append(p)
    if check_gcds:
        for d in range(1, cap + 1):
            require(residual(d, by_order) == 1, f'nonunit gcd residual at order {d}')
    # Omit a real prime at its minimal order, not a malformed input.
    by_order[106].remove(107)
    require(residual(106, by_order) == 107, 'omission test did not expose prime 107')
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--cert', required=True, help='path to certificate JSON')
    ap.add_argument('--check-gcds', action='store_true', help='recheck all unit gcd residuals up to cap')
    args = ap.parse_args()

    cert = json.loads(Path(args.cert).read_text())
    cap = cert['cap']
    raw = verify_pool(cap, check_gcds=args.check_gcds)
    require(len(raw) == cert['raw_primes'], f'raw prime count mismatch: {len(raw)} != {cert["raw_primes"]}')
    live, rounds = peel(raw)
    require(len(live) == cert['live_primes'] and [len(r) for r in rounds] == cert['peel_levels'],
            'unexpected reverse-peeling ledger')
    gcd_note = f'{cap} unit gcd residuals; ' if args.check_gcds else 'pool sha256 verified; '
    print(f'cap={cap}: {gcd_note}{len(raw)} -> {len(live)} primes; levels={[len(r) for r in rounds]}; '
          'omission exposes residual 107', flush=True)
    core = {p: raw[p] for p in sorted(live)}
    anchors = {int(q): ps for q, ps in cert['anchors'].items()}
    require(all(q >= 5 and is_prime_exact(q) for q in anchors),
            'deletion coordinates must be odd primes at least five')
    groups = coefficients(core, anchors)
    reps = orbit_representatives(core)
    weights = cert['weights']
    require(len(weights) == len(reps), 'one vector is required per orbit')
    bounds = [evaluate(groups, rep, w) for rep, w in zip(reps, weights)]
    for rep, bound in zip(reps, bounds):
        print(rep, f'{float(bound):.12f}', bound)
    negative_controls(core, anchors, groups, reps[0], weights[0])
    worst = max(bounds)
    require(str(worst.numerator) == cert['worst_exact_num'] and
            str(worst.denominator) == cert['worst_exact_den'],
            'worst exact Fraction mismatch vs certificate')
    print(f'worst= {worst} at {reps[bounds.index(worst)]} escape >= {float(1 - worst):.12f}')
    require(worst < 1, 'no strict exclusion obtained')
    print('PASS: strict Fraction < 1 verified')


if __name__ == '__main__':
    main()
