#!/usr/bin/env python3
"""Rebuild a bounded 47-smooth joint-order census. This is not an exclusion.

Run with Python 3.10+; no third-party packages required. Default: rebuild the
899 new order indices and compare to the committed census. --full also checks
all 8,740 old order indices rather than relying on the pinned 43-smooth seed.
"""
import argparse
from collections import Counter, defaultdict
import hashlib
import json
import math

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from verify_smooth_43_exclusion import (
    SMOOTH_43_PRIMES, factor_int, is_prime_exact, min_peel_j,
)

HERE = Path(__file__).resolve().parents[1]
CERT = HERE / 'smooth_43_certificate.json'
REPORT = HERE / "data" / 'smooth_47_census.json'
SEED_SHA = '34cc038975029faf9a30536e1135a13ec0fd403fa05ffdc0a2891efe40c978b0'
MAX_E = 100_000
# Discovery resource guard ONLY: an unfactored residual stops the run, rather
# than certifying completeness by assuming an upper bound on the primes.
TRIAL_LIMIT = 100_000_000


def require(condition, message):
    if not condition:
        raise ValueError(message)


def smooth_orders():
    orders = [1]
    for q in [*SMOOTH_43_PRIMES, 47]:
        base = orders[:]
        power = q
        while power <= MAX_E:
            orders.extend(n * power for n in base if n <= MAX_E // power)
            power *= q
    return sorted(orders)


def divisors(d):
    ds = [1]
    for q, a in factor_int(d).items():
        base = ds[:]
        for k in range(1, a + 1):
            ds.extend(x * q**k for x in base)
    return ds


def residual(d, by_e):
    g = math.gcd((1 << d) - 1, 3**d - 1)
    for e in divisors(d):
        for p in by_e.get(e, ()):
            while g % p == 0:
                g //= p
        if g == 1:
            break
    return g


def discover(g, d):
    # Proper divisors of d have already been processed. Every remaining prime
    # therefore has joint order d, hence is 1 mod d (and odd).
    step = math.lcm(d, 2)
    p = 1 + step
    primes = []
    while p * p <= g and p <= TRIAL_LIMIT:
        if g % p == 0:
            primes.append(p)
            while g % p == 0:
                g //= p
        p += step
    if g > 1:
        require(g <= TRIAL_LIMIT, f'unresolved residual at d={d}: {g}')
        primes.append(g)
    for p in primes:
        require(is_prime_exact(p) and pow(2, d, p) == pow(3, d, p) == 1
                and all(pow(2, d // q, p) != 1 or pow(3, d // q, p) != 1
                        for q in factor_int(d)), f'not prime with exact joint order {d}: {p}')
    return primes


def peel(rows):
    live = set(rows)
    fd = {p: factor_int(e) for p, e in rows.items()}
    rounds = []
    while True:
        counts = Counter((q, j) for p in live for q, a in fd[p].items()
                         for j in range(min_peel_j(q), a + 1))
        levels = {}
        for (q, j), count in counts.items():
            if 0 < count < q:
                levels[q] = max(levels.get(q, 0), j)
        if not levels:
            return live, rounds
        rounds.append([[q, j, counts[q, j]] for q, j in sorted(levels.items())])
        live = {p for p in live if not any(fd[p].get(q, 0) >= j for q, j in levels.items())}


def directions(rows, q):
    hist, vals = Counter(), Counter()
    for p, e in rows.items():
        if e % q == 0:
            # Use order-q projection of both bases even when q^2 | e.
            a, b = pow(2, e // q, p), pow(3, e // q, p)
            require(pow(a, q, p) == pow(b, q, p) == 1 and (a, b) != (1, 1),
                    f'invalid order-{q} projection at p={p}')
            if a == 1:
                direction = (0, 1)  # the point at infinity in this convention
            else:
                matches = [s for s in range(q) if pow(a, s, p) == b]
                require(len(matches) == 1, f'nonunique direction at p={p}, q={q}')
                direction = (1, matches[0])
            hist[direction] += 1
            vals[factor_int(e)[q]] += 1
    lines = [(1, i) for i in range(q)] + [(0, 1)]
    require(set(hist) <= set(lines), f'noncanonical direction mod {q}')
    return {'primes': sum(hist.values()), 'valuation_histogram': dict(sorted(vals.items())),
            'missing': [list(x) for x in lines if not hist[x]],
            'max_multiplicity': max(hist.values(), default=0),
            'directions_with_counts': [[a, b, hist[a, b]] for a, b in lines]}


def build(full):
    data = CERT.read_bytes()
    require(hashlib.sha256(data).hexdigest() == SEED_SHA, 'unexpected 43-smooth seed certificate hash')
    seed = {r['p']: r['e'] for r in json.loads(data)['rows']}
    by_e = defaultdict(list)
    for p, e in seed.items():
        by_e[e].append(p)
    ds = smooth_orders()
    new_ds = [d for d in ds if d % 47 == 0]
    extra = {}
    for d in new_ds:
        g = residual(d, by_e)
        for p in discover(g, d):
            require(p not in extra and p not in seed, f'duplicate p={p}')
            extra[p] = d
            by_e[d].append(p)
            while g % p == 0:
                g //= p
        require(g == 1, f'unpeeled arithmetic residual at d={d}')
    if full:
        for d in ds:
            require(residual(d, by_e) == 1, f'full replay failed at d={d}')
    require(extra, 'no new primes available for the negative completeness control')
    # Real omission: exercise the same residual path, at the missing prime's
    # exact order, not an input-parsing or slope-consistency failure.
    p = min(extra)
    d = extra[p]
    reduced = dict(by_e)
    reduced[d] = [t for t in by_e[d] if t != p]
    bad = residual(d, reduced)
    require(bad > 1 and bad % p == 0, 'negative completeness control failed')
    union = {**seed, **extra}
    old, _ = peel(seed)
    core, rounds = peel(union)
    split = Counter((union[p] % 43 == 0, union[p] % 47 == 0) for p in core)
    require(old <= core, 'old survivors missing in enlarged fixed point')
    return {
        'scope': 'Exact bounded joint-order pool and direction census only; not a 47-smooth exclusion.',
        'limit_e_inclusive': MAX_E, 'seed_sha256': SEED_SHA,
        'order_indices': len(ds), 'new_order_indices': len(new_ds),
        'new_rows': [{'p': p, 'e': extra[p]} for p in sorted(extra)],
        'pool_size': len(union), 'peel_rounds': rounds, 'core_size': len(core),
        'old_core_size': len(old), 'old_primes_restored': sorted((core & seed.keys()) - old),
        'mixed_core_primes': sorted(p for p in core if union[p] % (43 * 47) == 0),
        'core_split': {k: split[a, b] for a, b, k in [
            (False, False, 'neither'), (False, True, '47_only'),
            (True, False, '43_only'), (True, True, 'both')]},
        'new_primes_peeled': sorted(extra.keys() - core),
        'before_peel_47': directions(union, 47),
        'core_47': directions({p: union[p] for p in core}, 47),
        'core_43': directions({p: union[p] for p in core}, 43),
        'omission_control': {'p': p, 'd': d, 'nonunit_residual': bad},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full', action='store_true', help='replay every order, including the seed')
    parser.add_argument('--write-report', action='store_true', help='replace the checked-in reference census')
    args = parser.parse_args()
    census = build(args.full)
    raw = json.dumps(census, indent=2, sort_keys=True) + '\n'
    if args.write_report:
        REPORT.write_text(raw, encoding='utf-8')
    else:
        require(raw == REPORT.read_text(encoding='utf-8'), 'census differs from committed reference')
    print(f"pool={census['pool_size']}, post-peel={census['core_size']}; "
          f"missing mod 47: {census['core_47']['missing']}; "
          f"checked {census['order_indices'] if args.full else census['new_order_indices']} gcd indices. "
          "Bounded direction census only, not an exclusion.")


if __name__ == '__main__':
    main()
