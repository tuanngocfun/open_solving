#!/usr/bin/env python3
"""Exhaustive exact mod-q^2 linear-disjunction check for one duplicated C or D residue.
Only fixed base images, singleton A/B, and at most one extra lift in C or D.
Uses independent incremental elimination under every possible assignment.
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
def check(S,dup):
    A,B,C,D=S
    idx={(j,v):i for i,(j,v) in enumerate((j,v) for j,s in enumerate(S) for v in s)}
    dm=len(idx);ex=dm+1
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
            if (j,z)==dup:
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
    z=solve(sol,dm+2)
    lifted=[{v+q*z[idx[j,v]] for v in s} for j,s in enumerate(S)]
    lifted[dup[0]].add(dup[1]+q*z[ex])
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
    total=Counter()
    for j in (2,3):
        for w in rep[j]:
            result,n,vars_=check(rep,(j,w));total['nodes']+=n;total['classes']+=1
            print('extra',('C' if j==2 else 'D'),w,'branches',n,'choice_rows',vars_,'lift',result)
            if result is not None:total['lifts']+=1
    print('SUMMARY',dict(total))
if __name__=='__main__': main(sys.argv[1])
