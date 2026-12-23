#!/usr/bin/env python3
"""Extend factorization-free order-direction obstruction to all primes, no p/index cutoff."""
import argparse, json, sys
from pathlib import Path
from math import comb
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT/'indexfree'))
from directional_capacity import layer

def cert(q,caps):
    N=sum(caps); D=sum(c>0 for c in caps); m=max(caps)
    criteria=[]
    if N<q: criteria.append('capacity_count')
    if m<q and N-m<q: criteria.append('capacity_direction')
    if N>0 and D<=q and N<q-1+D: criteria.append('jamison')
    witness=None
    if 0<N<=2*q-2:
        # grouped exact binomial convolutions, independent from rowwise recurrence
        f=[1]
        for t,n in enumerate(caps[:-1]):
            if not n: continue
            g=[comb(n,j)*pow(t,n-j,q)%q for j in range(n+1)]
            z=[0]*(len(f)+len(g)-1)
            for j,x in enumerate(f):
                for k,y in enumerate(g):
                    z[j+k]=(z[j+k]+x*y)%q
            f=z
        witness=next(((j,N-j,f[j]) for j in range(max(0,N-q+1),min(q-1,len(f)-1)+1) if f[j]),None)
        if witness: criteria.append('polynomial')
    return dict(N=N,D=D,max_dir=m,caps=caps[:],criteria=criteria,witness=witness)

def main():
    p=argparse.ArgumentParser(); p.add_argument('--B',type=int,default=200); p.add_argument('--q',type=int,nargs='+',default=[17,19,23,29,31]);a=p.parse_args()
    for q in a.q:
        data=layer(q,1,a.B)
        caps=[0]*(q+1); hi=None; base_hi=None; first_fail=None; poly_only=[]
        by_s={row['s']:row for row in data['per_order']}
        for B in range(1,a.B+1):
            if B in by_s:
                for t,c in by_s[B]['positive_caps'].items():caps[int(t)]+=c
            c=cert(q,caps);row=dict(B=B,**c)
            if c['criteria']:
                hi=row
                if c['criteria']==['polynomial']: poly_only.append(B)
                else: base_hi=row
            elif first_fail is None:
                first_fail=row
        if caps!=data['caps']:raise RuntimeError('total histogram inconsistency')
        print(json.dumps(dict(q=q,M=1,search_B=a.B,best_certificate=hi,best_old_criteria=base_hi,first_unproved=first_fail,poly_only_B=poly_only,exact_scan_complete=True)),flush=True)
if __name__=='__main__': main()
