#!/usr/bin/env python3
"""Compare four public S18 in95 regenerated slices against pinned reference.
Requires user-provided originals; reads only public in95 members, no private queue.
This is exact artifact reconciliation, not a new direct-GMP execution.
"""
import argparse
import csv
from fractions import Fraction
import hashlib
import io
import zipfile

PINS = {
    'target': '5b0aa81ce0b1e36f4a964a427f271656425f379149255a60b815bb0d587ea2bb',
    'reference': '3413714d49bfa8d55967c305f835a6d6f9437b00c7b9c796b1f06acf2b1da610',
    '66': '55934b36fd007fb7e6e756fd7b4af648f0129e5d1e443a053db36f0535bd1ad0',
    '68': '363af894ef14fdd795e4ccddd9fdf53d3ce8323a905a78b8089945f8e7d66b2c',
    '69': '424cacf5f03f196bf58ff13768c3461eb2d0c4eeb003f8e963c6e479aeb279e5',
    '70': 'b61b47f243229543f64f67edb1cba6eae6c14b012c5eebe5250ac2b583a9c9d6',
}
SLICES = [('66', 0, 10, 's18_regen_in95_10.tsv'),
          ('68', 10, 20, 's18_regen_in95_10_20_w68.tsv'),
          ('69', 20, 60, 's18_regen_in95_20_60_w69.tsv'),
          ('70', 60, 187, 's18_regen_in95_60_187_w70.tsv')]
FIELDS = ['L', 'bits', 'nz', 'tcap', 'qS', 'qR', 'qTot', 'closed', 'G_hex']

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

def read_pinned(z, member, key):
    require(z.namelist().count(member) == 1, f'nonunique member {member}')
    blob = z.read(member)
    require(hashlib.sha256(blob).hexdigest() == PINS[key], f'SHA mismatch {key}')
    return blob

def parse_tsv(blob):
    return list(csv.DictReader(io.StringIO(blob.decode('utf-8')), delimiter='\t'))

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--w64-archive', required=True)
    for w, _, _, _ in SLICES:
        p.add_argument('--w' + w, required=True)
    args = p.parse_args()
    with zipfile.ZipFile(args.w64_archive) as z:
        target = list(map(int, read_pinned(z, 'wave_64/w64_s3/replay_inputs/s18_in95_100.txt', 'target').split()))
        refs = parse_tsv(read_pinned(z, 'wave_63/w63_s5_S18/s18_in95_100_sb_w63.tsv', 'reference'))
    refmap = {int(r['L']): r for r in refs}
    require(len(target) == len(set(target)) == len(refs) == len(refmap) == 187, 'bad cardinality')
    require(set(refmap) == set(target), 'bad reference set')
    print('target_sha', PINS['target'], 'ref_sha', PINS['reference'])
    print('target_n', len(target), 'reference_n', len(refmap))
    union = []
    for wave, start, end, tag in SLICES:
        with zipfile.ZipFile(getattr(args, 'w' + wave)) as z:
            names = [n for n in z.namelist() if n.endswith('/' + tag)]
            require(len(names) == 1, f'not one matching public slice {wave}')
            rows = parse_tsv(read_pinned(z, names[0], wave))
        periods = [int(r['L']) for r in rows]
        ordered = periods == target[start:end]
        matches = sum(r[f].strip().lower() == refmap[int(r['L'])][f].strip().lower()
                      for r in rows for f in FIELDS)
        closures = sum(Fraction(r['qTot']) == Fraction(r['qS']) + Fraction(r['qR'])
                       and 0 <= Fraction(r['qTot']) < 1 and r['closed'] == '1' for r in rows)
        require(ordered and matches == len(periods)*9 and closures == len(periods), f'mismatch {wave}')
        print(wave, 'slice', start, end, 'sha256', PINS[wave], 'ordered', ordered,
              'fields', matches, 'closures', closures, 'rows', len(periods))
        union.extend(periods)
    require(union == target and len(set(union)) == 187, 'nonbijective union')
    print('exact union', union == target, 'unique', len(set(union)), 'artifact fields', len(union)*9,
          'scope: artifact reconciliation, not direct GMP of every row')

if __name__ == '__main__':
    main()
