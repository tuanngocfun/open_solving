#!/usr/bin/env python3
"""Finite homogeneous polynomial diagnostic and exact offset existence backtracking."""
import itertools, math, json, time
from functools import lru_cache
from collections import Counter
from pathlib import Path

def h_coeff(q,c):
    n=sum(c)
    if n>2*q-2:return None
    h=[1]
    for m,k in enumerate(c[:-1]):
        for _ in range(k):
            t=[0]*(len(h)+1)
            for j,v in enumerate(h):
                t[j]=(t[j]+m*v)%q;t[j+1]=(t[j+1]+v)%q
            h=t
    return next(((i,h[i]) for i in range(max(0,n-q+1),min(len(h)-1,q-1)+1) if h[i]),None)

def exact_cover(q,c):
    # c chosen fixed directions, existential over offsets. Repeated equal lines can be
    # enlarged to distinct parallel offsets; hence exactly c distinct offsets/group suffices.
    if max(c)>=q:return True,None,0
    if sum(c)<q:return False,None,0
    if not all(0<=k<=q for k in c):raise ValueError("bad count")
    # every direction present -> pencil construction through origin
    if all(c):return True,None,0
    norm=[(1,i) for i in range(q)]+[(0,1)]
    masks=[[sum(1<<(x*q+y) for x in range(q) for y in range(q) if (a*x+b*y)%q==r) for r in range(q)] for a,b in norm]
    full=(1<<(q*q))-1
    ids=sorted((i for i,k in enumerate(c) if k),key=lambda i:-c[i])
    # Fix one line in each of first two (different) directions by translation.
    init={i:1 if j<2 else 0 for j,i in enumerate(ids)}
    rem=tuple(c[i]-init[i] for i in ids)
    hits=tuple(init[i] for i in ids)
    U=0
    for i in ids:
        if init[i]:U|=masks[i][0]
    calls=0
    @lru_cache(None)
    def dfs(union,hits,rem):
        nonlocal calls;calls+=1
        missing=full^union
        if not missing:return hits
        if missing.bit_count()>sum(rem)*q:return None
        # For each uncovered point branch on the at most one chosen line per direction through it.
        # Pick point with fewest directions having nonzero rem; rank tie by expected gain.
        chosen=None;score=None
        while missing:
            bit=missing&-missing;missing-=bit;x,y=divmod(bit.bit_length()-1,q)
            choices=[]
            for j,i in enumerate(ids):
                if rem[j]:
                    a,b=norm[i];r=(a*x+b*y)%q
                    if hits[j]>>r&1:raise RuntimeError("already hit")
                    gain=(masks[i][r]&~union).bit_count()
                    choices.append((gain,j,i,r))
            s=(len(choices),-max((x[0] for x in choices),default=0))
            if score is None or s<score:score=s;chosen=choices
            if not choices:return None
        for gain,j,i,r in sorted(chosen,reverse=True):
            h=list(hits);d=list(rem);h[j]|=1<<r;d[j]-=1
            ans=dfs(union|masks[i][r],tuple(h),tuple(d))
            if ans is not None:return ans
        return None
    ans=dfs(U,hits,rem);dfs.cache_clear()
    return ans is not None,ans,calls

def tuples(q,total,prefix=()):
    if len(prefix)==q:
        if total<q:yield prefix+(total,)
        return
    for j in range(min(q-1,total)+1):yield from tuples(q,total-j,prefix+(j,))

def search(q,max_n=12,cap=5000):
    # Check q7 cases whose top coefficient gives no exclusion and old direction and
    # Jamison tests leave them unresolved; break at first verified counterexample.
    tested=0;calls=0;t=time.monotonic()
    for N in range(q,min(max_n,2*q-2)+1):
        samples=[]
        for c in tuples(q,N):
            D=sum(x>0 for x in c);m=max(c)
            if D==q+1 or N-m<q or (D<=q and N<q-1+D):continue
            if h_coeff(q,c) is not None:continue
            # Only one representative for cyclic/affine direction shifts not necessary
            if c[0]!=m:continue
            samples.append(c)
        print('q,N,cases',q,N,len(samples),flush=True)
        for c in samples:
            ok,h,n=exact_cover(q,c);tested+=1;calls+=n
            if not ok:
                print(json.dumps(dict(q=q,N=N,counts=c,homogeneous_witness=h_coeff(q,c),cover=ok,calls=n,tested=tested,elapsed=time.monotonic()-t)))
                return
            if tested>=cap:
                print("capped",tested,calls);return
if __name__=='__main__':search(7,12,5000)
