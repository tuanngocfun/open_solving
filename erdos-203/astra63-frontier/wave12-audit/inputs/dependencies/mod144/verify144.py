"""Exact primal-witness verification for cardinality; optimizer not trusted."""
import json
import argparse
from itertools import accumulate, repeat
from functools import lru_cache
from fractions import Fraction as F
from pathlib import Path
import frontier_base as f
from tail144 import exact_tail

S=10**9

def caps(cube,rep,weights,N,tail,extra=()):
    cells=f.safe_cells(cube,rep)
    assert len(cells)==len(weights) and all(type(x) is int and x>=0 for x in weights)
    total=sum(weights)
    assert total>0
    @lru_cache(None)
    def mass(t,lock):
        h,a,b=t
        vals=[0]*h
        for (k,l),v in zip(cells,weights):vals[(a*k+b*l)%h]+=v
        return max(vals[j] for j in f.admissible(t,cube,lock))
    def cap(c,t,lock):
        return -(-(c.numerator*mass(t,lock)*S)//(c.denominator*total))
    far=[0]*3
    for group,t,c in tail:
        far[group]=max(far[group],cap(c,t,False))
    W=[[cap(c,t,cube and lock) for p,e,g,t,c,lock in f.finite_profiles(extra) if g==group] for group in range(3)]
    for child,m in zip(W,far):child.extend(repeat(m,N))
    return W

def check(cube,rep,weights,N,tail):
    return max_splits(caps(cube,rep,weights,N,tail),N)

def max_splits(W,N):
    W=[sorted(a,reverse=True)[:N] for a in W]
    A,B,C=[list(accumulate(x,initial=0)) for x in W]
    best=(-1,None)
    for j in range(N+1):
        b=min(S,B[j]);r=N-j;lo=0;hi=r
        while lo<hi:
            i=(lo+hi)//2
            da=min(S,A[i+1])-min(S,A[i])
            diff=(S-b)*da-S*W[2][r-i-1]
            if diff>0:lo=i+1
            else:hi=i
        i=lo
        z=b*S+(S-b)*min(S,A[i])+S*C[r-i]
        best=max(best,(z,(i,j,r-i)))
    return best

def main():
    p=argparse.ArgumentParser()
    p.add_argument('witness',type=Path)
    p.add_argument('--partial',action='store_true',help='diagnostic only: does not certify a family')
    args=p.parse_args()
    witness=json.loads(args.witness.read_text())
    tail=f.tails_for(exact_tail(f.fl,40000)[0])
    for family in ('noncube','cube'):
        if family not in witness:continue
        cube=family=='cube'; case=witness[family]; N=case['budget']
        assert type(N) is int and 0<N<=10000
        reps=f.orbit_reps(cube); ws={tuple(x[0]):x[1] for x in case['weights']}
        assert len(ws)==len(case['weights'])
        if args.partial:
            assert ws and set(ws)<=set(reps)
        else:
            assert set(ws)==set(reps)
        ans=max((check(cube,r,ws[r],N,tail),r) for r in ws)
        print(family,N,ans,flush=True)
        if not args.partial:assert ans[0][0]<S*S
    assert witness and witness.keys()<={'cube','noncube'}
if __name__=='__main__':
    main()
