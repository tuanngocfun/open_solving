#!/usr/bin/env python3
"""Check closure and exact identity of public S18 union only; not a producer."""
import argparse
import hashlib
from fractions import Fraction
from pathlib import Path

BASE=Path('erdos-203/astra63-frontier/waves48-63-audit-notes')
SPECS=(
('wave66/source/02_issue3_replay_and_s18/s18_regen_in95_10.tsv','55934b36fd007fb7e6e756fd7b4af648f0129e5d1e443a053db36f0535bd1ad0',10),
('wave68/source/05_track_b_w64_provenance_and_s18_regen/s18_regen_in95_10_20_w68.tsv','363af894ef14fdd795e4ccddd9fdf53d3ce8323a905a78b8089945f8e7d66b2c',10),
('wave69/source/04_track_b_s17_191_audit_and_s18_batch40/s18_regen_in95_20_60_w69.tsv','424cacf5f03f196bf58ff13768c3461eb2d0c4eeb003f8e963c6e479aeb279e5',40),
('wave71/source/04_s18_fresh_replay_and_union/s18_fresh_in95_60_187_w71.tsv','6a45fab3614fda22a42d476ceaddf047c9cd46ce638f4b709b8cbaf9833c0b62',127),
)
REF='wave67/provenance-w64/selected/wave_63/w63_s5_S18/s18_in95_100_sb_w63.tsv'
TARGET='wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs/s18_in95_100.txt'
HEADER='L\tbits\tnz\ttcap\tqS\tqR\tqTot\tclosed\tdt_s\tG_hex'
COLS=(0,1,2,3,4,5,6,7,9)


def checked(root, path, digest):
    raw=(root/path).read_bytes()
    if hashlib.sha256(raw).hexdigest()!=digest or b'\r\n' in raw:
        raise ValueError(f'PIN {path}')
    return raw.decode().splitlines()


def rows(root,path,digest,n):
    lines=checked(root,path,digest)
    if lines[0]!=HEADER or len(lines)!=n+1:
        raise ValueError(f'SHAPE {path}')
    result=[x.split('\t') for x in lines[1:]]
    if any(len(r)!=10 for r in result):
        raise ValueError(f'WIDTH {path}')
    return result


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--repo-dir',type=Path,required=True)
    root=parser.parse_args().repo_dir/BASE
    ref=rows(root,REF,'3413714d49bfa8d55967c305f835a6d6f9437b00c7b9c796b1f06acf2b1da610',187)
    target=[int(x) for x in checked(root,TARGET,'5b0aa81ce0b1e36f4a964a427f271656425f379149255a60b815bb0d587ea2bb')]
    union=[]
    for path,digest,n in SPECS:
        union.extend(rows(root,path,digest,n))
    observed=[int(r[0]) for r in union]
    if observed!=target or observed!=sorted(set(observed)) or len(observed)!=187:
        raise ValueError('TARGET_ORDER_OR_SUPPORT')
    worst=(Fraction(0),0)
    for i,(r,s) in enumerate(zip(union,ref)):
        if any(r[c]!=s[c] for c in COLS):
            raise ValueError(f'ROW_MISMATCH {i}')
        l,bits,nz,tcap=map(int,r[:4])
        qs,qr,qt=map(Fraction,r[4:7])
        g=int(r[9],16)
        if g<1 or g.bit_length()!=bits or min(nz,tcap)<0 or min(qs,qr)<0:
            raise ValueError(f'ROW_SIGN_OR_BITS {l}')
        if qs+qr!=qt or qt>=1 or r[7]!='1':
            raise ValueError(f'ROW_NOT_CLOSED {l}')
        worst=max(worst,(qt,l))
    print('PASS: 187/187 public targets, sorted distinct; 1683/1683 non-timing fields; exact closure 187/187; G bit lengths 187/187')
    print(f'Worst exact qTot={worst[0]}, L={worst[1]}')
    print('Scope: supplied certificates, not fresh producer or exhaustive GCD; 688 delta rows outside public in95 family not certified by this run.')


if __name__=='__main__':
    main()
