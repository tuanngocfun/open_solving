#!/usr/bin/env python3
"""Component census for Wave 72 public G1/G2 hit rows."""
import argparse
from collections import defaultdict
from fractions import Fraction
from math import isqrt

def factors(n):
    d = 2
    while d*d <= n:
        if n % d == 0:
            yield d
            while n % d == 0:
                n //= d
        d = 3 if d == 2 else d+2
    if n > 1:
        yield n

def analyze(res):
    parent = list(range(len(res)))
    def find(i):
        while i != parent[i]:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    seen = {}
    for i,n in enumerate(res):
        for p in factors(n):
            if p in seen:
                a,b=find(i),find(seen[p])
                if a != b:
                    parent[a] = b
            else:
                seen[p] = i
    groups = defaultdict(list)
    for i,n in enumerate(res):
        groups[find(i)].append(n)
    scale = 10**18
    maxceil = max(sum((scale+n-1)//n for n in g) for g in groups.values())
    print('vertices',len(res),'components',len(groups),'largest_size',max(map(len,groups.values())),
          'max_component_charge_upper',str(maxceil)+'/'+str(scale))

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('hits')
    args=parser.parse_args()
    groups=defaultdict(list)
    with open(args.hits,encoding='utf-8') as f:
        for line in f:
            parts=line.split()
            if parts[0]=='H':
                q,p,e,r=map(int,parts[1:])
                if e%(q*q): raise ValueError('invalid depth')
                groups[q].append(e//(q*q))
    for q,res in sorted(groups.items()):
        print('q',q,'all',end=' '); analyze(res)
        print('q',q,'odd',end=' '); analyze([r for r in res if r%2])
    if Fraction(1,2)+Fraction(1,3)+Fraction(1,5)!=Fraction(31,30):
        raise ValueError('toy aggregate')
    uncovered=sum(x%2!=0 and x%3!=0 and x%5!=0 for x in range(30))
    if Fraction(uncovered,30)!=Fraction(4,15):
        raise ValueError('toy CRT density')
    print('toy strict improvement PASS')
if __name__=='__main__':
    main()
