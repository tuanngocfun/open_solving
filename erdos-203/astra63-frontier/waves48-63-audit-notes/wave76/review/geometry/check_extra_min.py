#!/usr/bin/env python3
"""Exhaustive exact check of minimum C/D multiplicity inflation over fixed base images.
Only singleton A/B and added C or D lifts projecting to their original residue sets.
"""
from pathlib import Path
import itertools,sys
from collections import Counter
q=13;m=2;Q=q*q
def require(cond,msg):
    if not cond: raise ValueError(msg)
def read(path):
    covers=[]
    for line in Path(path).read_text().splitlines():
        if not line.startswith('cover '): continue
        vals=list(map(int,line.split()[1:]))
        if vals[:6]!=[13,2,4,11,7,6]: continue
        covers.append(tuple(tuple(i for i in range(q) if mask&(1<<i)) for mask in vals[6:]))
    require(len(covers)==len(set(covers))==6,'expected six centered covers')
    return covers
def extend(basis,row,rhs):
    r={i:v%q for i,v in row.items() if v%q}; rhs%=q
    while r:
        k=min(r)
        if k not in basis:
            inv=pow(r[k],-1,q); b=dict(basis)
            b[k]=({i:v*inv%q for i,v in r.items()}, rhs*inv%q)
            return b
        old,oldrhs=basis[k]; s=r[k]
        rhs=(rhs-s*oldrhs)%q
        for i,v in old.items():
            new=(r.get(i,0)-s*v)%q
            if new:r[i]=new
            elif i in r:del r[i]
    return basis if rhs==0 else None
def solve(basis,n):
    sol=[0]*n
    for j in sorted(basis,reverse=True): 
        rr,rhs=basis[j];sol[j]=(rhs-sum(v*sol[i] for i,v in rr.items() if i!=j))%q
    return sol
def check(S,dups):
    A,B,C,D=S
    idx={(j,v):i for i,(j,v) in enumerate((j,v) for j,s in enumerate(S) for v in s)}
    dm=len(idx);extras={d:[] for d in dups}
    for i,d in enumerate(dups):extras[d].append(dm+1+i)
    fixed=[];choices=[]
    for x,y in itertools.product(A,B):
        opts=[]
        for j,n,r in ((2,x+y,1),(3,x+m*y,m)):
            z=n%q
            if z not in S[j]:continue
            base={idx[0,x]:1,idx[1,y]:r,idx[j,z]:-1}
            if j==3:base[dm]=y
            rhs=-(n//q)
            opts.append((base,rhs))
            for ex in extras.get((j,z),[]):
                extra=dict(base);del extra[idx[j,z]];extra[ex]=-1
                opts.append((extra,rhs))
        require(opts,'invalid base cover')
        (fixed if len(opts)==1 else choices).append(opts)
    state={}
    for opts in fixed:
        rr,rhs=opts[0];state=extend(state,rr,rhs)
        if state is None:return None,0,len(choices)
    n=0
    def dfs(k,b):
        nonlocal n
        if k==len(choices): return b
        for rr,rhs in choices[k]:
            n+=1
            t=extend(b,rr,rhs)
            if t is not None:
                sol=dfs(k+1,t)
                if sol is not None:return sol
        return None
    sol=dfs(0,state)
    if sol is None:return None,n,len(choices)
    z=solve(sol,dm+1+len(dups))
    lifted=[{v+q*z[idx[j,v]] for v in s} for j,s in enumerate(S)]
    for d,cols in extras.items():
        for ex in cols:lifted[d[0]].add(d[1]+q*z[ex])
    mp=m+q*z[dm]
    Ap,Bp,Cp,Dp=lifted
    require(all((x+y)%Q in Cp or (x+mp*y)%Q in Dp for x,y in itertools.product(Ap,Bp)), 'invalid lift')
    return (mp,lifted),n,len(choices)
def main(path):
    T=read(path)
    rep=min(T)
    orbit={tuple(tuple(sorted(l*x%q for x in s)) for s in rep) for l in range(1,q)}
    require(orbit==set(T),'all six must form unique dilation orbit')
    print('Representative',rep)
    options=[(j,w) for j in (2,3) for w in rep[j]]
    for extra_n in range(1,5):
        total=Counter()
        for dups in itertools.combinations_with_replacement(options,extra_n):
            result,n,vars_=check(rep,dups); total['nodes']+=n;total['classes']+=1
            if result is not None:
                print('FOUND extra_n',extra_n,'dups',dups,'lift',result,'stats',dict(total),flush=True)
                require(extra_n==4,'unexpected lift with <4 extras')
                require(sum(len(s) for s in result[1])==sum(map(len,rep))+4,'witness cardinalities')
                return
        print('NO COVER extra_n',extra_n,'stats',dict(total),flush=True)
    raise ValueError('expected four-extra witness missing')
if __name__=='__main__': main(sys.argv[1])
