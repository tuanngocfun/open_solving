#!/usr/bin/env python3
"""Exact bounded 53-smooth census; no claim that these rows cannot cover.

Run with Python 3.10+. The default checks all new gcd indices at both the
47 and 53 stages against the pinned 43 seed. --full rechecks every gcd index
at the final 53 stage, including the inherited 43- and 47-smooth indices.
"""
import argparse
from collections import Counter, defaultdict
import hashlib
import json

from screen_smooth_47 import (
    CERT, REPORT, MAX_E, build, directions, discover, peel, require, residual,
    smooth_orders,
)
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from verify_smooth_43_exclusion import extract_slope

Q = 53
NEW_DIGEST = '37dc57340f821a732e6634ffbfdb4665f10f2af1d1037fdf2b5072cd5790bdf5'
FULL_DIGEST = 'f2062805441408870e04100d596b71adf6c3f60327865ed3c268adcbc3ac492c'


def digest(rows):
    return hashlib.sha256(''.join(f'{p} {rows[p]}\n' for p in sorted(rows)).encode('ascii')).hexdigest()


def census(full=False, *, return_rows=False):
    prior = build(False)
    require(json.dumps(prior, indent=2, sort_keys=True) + '\n' == REPORT.read_text(),
            '47-smooth seed differs from committed census')
    base = {row['p']: row['e'] for row in json.loads(CERT.read_text())['rows'] + prior['new_rows']}
    old_ds = smooth_orders()
    extension = []
    power = Q
    while power <= MAX_E:
        extension.extend(d * power for d in old_ds if d <= MAX_E // power)
        power *= Q
    extension.sort()
    ds = sorted(old_ds + extension)
    # Cross-check index generation using an independent sieve: strike every
    # multiple of a prime greater than 53. 1 is smooth by convention.
    sieve = bytearray([1]) * (MAX_E + 1)
    prime = bytearray([1]) * (MAX_E + 1)
    for q in range(2, MAX_E + 1):
        if prime[q]:
            for j in range(2*q, MAX_E + 1, q):
                prime[j] = 0
            if q > Q:
                for j in range(q, MAX_E + 1, q):
                    sieve[j] = 0
    require(ds == [d for d in range(1, MAX_E + 1) if sieve[d]],
            '53-smooth order sieve disagrees')
    by_e = defaultdict(list)
    for p, e in base.items():
        by_e[e].append(p)
    extra = {}
    for d in extension:
        g = residual(d, by_e)
        for p in discover(g, d):  # primality and exact joint order checked
            require(p not in base and p not in extra, f'duplicate prime {p}')
            extra[p] = d
            by_e[d].append(p)
            while g % p == 0:
                g //= p
        require(g == 1, f'nonunit gcd residual at new order {d}')
    rows = base | extra
    if full:
        for d in ds:
            require(residual(d, by_e) == 1, f'full residual failure at {d}')
    # Omit the least newly discovered prime at its exact order. This must
    # fail the completeness test itself, not a size or digest check.
    p = min(extra)
    d = extra[p]
    without = dict(by_e)
    without[d] = [r for r in by_e[d] if r != p]
    omitted = residual(d, without)
    require((p, d, omitted) == (107, 106, 107), 'omission control failed')

    old_core, _ = peel(base)
    core, rounds = peel(rows)
    require(old_core <= core, 'an old core row vanished on enlargement')
    replay = {}
    def geometry(ps, q):
        subset = {p: rows[p] for p in ps}
        hist = directions(subset, q)
        # Cross-check order-q projections against the other routine, which
        # takes discrete logs in the full primary subgroup before reducing.
        independent = Counter()
        for p, e in subset.items():
            if e % q == 0:
                f, k = e, 0
                while f % q == 0:
                    f //= q
                    k += 1
                a, b = extract_slope(p, e, q, k)
                independent[a % q, b % q] += 1
        require(independent == {(a, b): n for a, b, n in hist['directions_with_counts'] if n},
                f'direction histogram mismatch at {q}')
        return {k: hist[k] for k in ('primes', 'valuation_histogram', 'missing', 'max_multiplicity')}
    for q in (43, 47, 53):
        replay[q] = {'raw': geometry(rows, q), 'core': geometry(core, q)}
    witness = [[p, rows[p]] for p in sorted(core) if rows[p] % 47 == 0
               and extract_slope(p, rows[p], 47, 1) == (1, 11)]
    restored = sorted((base.keys() & core) - old_core)
    require((len(ds), len(extension), len(extra), len(rows), len(core), len(extra.keys() & core)) ==
            (10503, 864, 167, 2506, 2399, 163) and not restored, 'unexpected pool/peel census')
    require(digest(extra) == NEW_DIGEST and digest(rows) == FULL_DIGEST, 'row hash mismatch')
    expected = [[1, t] for t in (18, 33, 37, 40)]
    for label in ('raw', 'core'):
        h = replay[53][label]
        require(h['missing'] == expected and h['max_multiplicity'] == 8,
                'unexpected mod-53 pencil diagnostics')
    require(replay[53]['core']['valuation_histogram'] == {1: 163} and
            replay[43]['core']['missing'] == [[1, 40]] and
            replay[47]['core']['missing'] == [] and witness == [[1987819, 94658]],
            'unexpected cross-factor pencil diagnostics')
    report = {
        'scope': 'Exact finite pool and geometry census only; not a 53-smooth exclusion.',
        'limit_e_inclusive': MAX_E, 'gcd_indices_in_final_replay': len(ds) if full else len(extension),
        'order_indices': len(ds), 'new_order_indices': len(extension), 'new_rows': len(extra),
        'pool_size': len(rows), 'core_size': len(core), 'old_core_size': len(old_core),
        'old_rows_restored': restored, 'new_core_rows': len(extra.keys() & core),
        'peel_rounds': rounds, 'directions': replay, 'old_missing_47_direction_witnesses': witness,
        'new_rows_digest': digest(extra), 'all_rows_digest': digest(rows),
        'omission_control': {'p': p, 'd': d, 'residual': omitted},
    }
    return (report, rows) if return_rows else report


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full', action='store_true', help='recompute all 10,503 gcd residuals')
    args = parser.parse_args()
    print(json.dumps(census(args.full), indent=2, sort_keys=True))
