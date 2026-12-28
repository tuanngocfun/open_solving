#!/usr/bin/env python3
"""Exact necessary bound for one prime per each of 2q projected tilts at p<=50M."""
from fractions import Fraction
from pathlib import Path
import argparse
p=argparse.ArgumentParser();p.add_argument('census_log',type=Path);a=p.parse_args()
lines=a.census_log.read_text().split('cutoff 50000000 ')[-1].splitlines()[1:]
if len(lines)!=18:raise ValueError('missing full 50M snapshot')
for i in range(0,len(lines),3):
    q=int(lines[i].split()[1]); pairs=[tuple(map(int,b.split(':'))) for l in lines[i+1:i+3] for b in l.split()[1:]]
    if len(pairs)!=2*q or any(e==2147483647 or e%(q*q)!=0 for e,*_ in pairs):raise ValueError('incomplete projected family')
    v=sum((Fraction(q*q,e) for e,*_ in pairs),Fraction(0))
    if v>=1:raise ValueError('budget not below 1')
    # Conservative nine-decimal enclosure, not a floating-point proof.
    up=(v.numerator*10**9+v.denominator-1)//v.denominator
    print(f'q={q}: upper <= {up//10**9}.{up%10**9:09d}; exact {v.numerator}/{v.denominator} < 1')
