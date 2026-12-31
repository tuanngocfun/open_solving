"""Standalone, read-only check of both prior22 GCD tables."""
from hashlib import sha256
import json
from multiprocessing import Pool
from pathlib import Path
import re

import gmpy2 as g

ROOT = Path(__file__).resolve().parent
PIN = '7b1dc743c0e2d23515b08a5ac0ab9761574fc19b1e455d0faccc00d97075193a'


def periods():
    raw = (ROOT / 'cohort.json').read_bytes().replace(b'\r\n', b'\n')
    if sha256(raw).hexdigest() != PIN:
        raise ValueError('cohort.json changed; review the cohort before repinning')
    ids = json.loads(raw)['prior22']
    if len(ids) != 22 or len(set(ids)) != 22:
        raise ValueError('expected 22 distinct periods')
    return ids


def table(path, ids):
    rows = {}
    for i, line in enumerate(path.read_text('ascii').splitlines(), 1):
        if not re.fullmatch(r'[1-9][0-9]*\t[1-9a-f][0-9a-f]*', line):
            raise ValueError(f'{path.name}:{i}: malformed row')
        key, value = line.split('\t')
        L = int(key)
        if L in rows or L not in ids:
            raise ValueError(f'{path.name}:{i}: duplicate or unknown period {L}')
        rows[L] = int(value, 16)
    if set(ids) != rows.keys():
        raise ValueError(f'{path.name}: missing {set(ids) - rows.keys()}')
    return rows


def direct(L):
    return L, g.gcd((g.mpz(1) << L) - 1, g.mpz(3) ** L - 1)


def main():
    ids = periods()
    tables = {name: table(ROOT / name, ids) for name in ('mods.tsv', 'realgcd.tsv')}
    with Pool(3) as workers:
        actual = dict(workers.imap_unordered(direct, ids))
    for name, expected in tables.items():
        for L in ids:
            if actual[L] != expected[L]:
                raise ValueError(f'{name}: GCD mismatch at {L}')
    print(f'PASS: {len(ids)} full GCDs matched both tables; gmpy2 {g.version()}, {g.mp_version()}')


if __name__ == '__main__':
    main()
