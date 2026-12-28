#!/usr/bin/env python3
"""Independent dense, high-pivot, shortest-disjunction-first lift checker."""
from itertools import combinations_with_replacement,product
from collections import Counter
from math import comb
from pathlib import Path
import sys
q=13;m=2;Q=q*q
S=((1,2,11,12),(0,1,2,3,4,5,8,9,10,11,12),(0,1,2,6,7,11,12),(4,5,6,7,8,9))
W=({2,24,92,103},{10,21,43,66,77,100,122,133,145,156,167},{0,11,12,45,67,79,90,102,124,157,158},{9,20,44,99,123,134})
def need(test,msg):
    if not test:raise ValueError(msg)
def cov(A,B,C,D,mm,mod):return all((a+b)%mod in C or (a+mm*b)%mod in D for a in A for b in B)
def project(X):return tuple(tuple(sorted({x%q for x in s})) for s in X)
def load_and_verify(path):
    rows=[]
    for line in Path(path).read_text().splitlines():
        if not line.startswith('cover '):continue
        v=list(map(int,line.split()[1:]))
        if v[:6]!=[13,2,4,11,7,6]:continue
        need(len(v)==10 and all(0<=a<(1<<q) for a in v[6:]),'malformed tuple')
        rows.append(tuple(tuple(i for i in range(q) if a&(1<<i)) for a in v[6:]))
    # check the actual base solutions and dilation orbit; do not count all possible base covers as enumerated here.
    orbit={tuple(tuple(sorted(u*x%q for x in s)) for s in S) for u in range(1,q)}
    need(len(rows)==len(set(rows))==len(orbit)==6 and set(rows)==orbit,'cover orbit')
    need(all(tuple(map(len,s))==(4,11,7,6) and cov(*s,m,q) for s in rows),'base cover')
    need(tuple(map(len,W))==(4,11,11,6) and project(W)==S and cov(*W,m,Q),'positive witness')
    print('PASS 6 base covers verified, one dilation orbit, 44/44 direct positive witness pairs',flush=True)
def search(extras,base=S):
    n=0;cols={}
    for j,s in enumerate(base):
        for x in s:cols[j,x]=[n];n+=1
    for key in extras:cols.setdefault(key,[]).append(n);n+=1
    h=n;n+=1
    def equation(x,y,j,z,col):
        row=[0]*(n+1);row[cols[0,x][0]]=1;row[cols[1,y][0]]=(1 if j==2 else m);row[col]=-1
        if j==3:row[h]=y
        row[-1]=-(z//q)
        return tuple(v%q for v in row)
    opts=[]
    for x,y in product(base[0],base[1]):
        terms=[equation(x,y,j,z,col) for j,z in ((2,x+y),(3,x+m*y)) for col in cols.get((j,z%q),[])]
        need(terms,'base coverage missing');opts.append(terms)
    opts.sort(key=len)
    def aug(B,row):
        r=list(row)
        for k in range(n-1,-1,-1):
            if not r[k]:continue
            if k in B:
                a=r[k];t=B[k];r=[(x-a*y)%q for x,y in zip(r,t)]
            else:
                inv=pow(r[k],-1,q);return B|{k:tuple(v*inv%q for v in r)}
        return B if r[-1]==0 else None
    def go(B,i):
        if i==len(opts):return B
        for t in opts[i]:
            b=aug(B,t)
            if b is None:continue
            result=go(b,i+1)
            if result is not None:return result
        return None
    B=go({},0)
    if B is None:return None
    sol=[0]*n
    for k,t in sorted(B.items()):sol[k]=(t[-1]-sum(t[i]*sol[i] for i in range(k)))%q
    Y=[set() for _ in base]
    for (j,v),ids in cols.items():
        for i in ids:Y[j].add(v+q*sol[i])
    mm=m+q*sol[h]
    need(cov(*Y,mm,Q),'extracted witness not a cover')
    return mm,tuple(tuple(sorted(y)) for y in Y)
def main():
    load_and_verify(sys.argv[1]);slots=[(j,z) for j in (2,3) for z in range(q)]
    old={(j,z) for j in (2,3) for z in S[j]}
    counts=Counter()
    for k in range(4):
        n=0
        for ex in combinations_with_replacement(slots,k):
            need(search(ex) is None,('unexpected solution',ex));n+=1;counts[k,len(set(ex)-old)]+=1
        need(n==comb(len(slots)+k-1,k),'multiset count');print('PASS',n,'patterns, extra elements',k,flush=True)
    print('PASS exact detailed counts',sorted(counts.items()),flush=True)
    if '--four-new' in sys.argv:
        for s in range(1,5):
            n=0
            for ex in combinations_with_replacement(slots,4):
                if len(set(ex)-old)!=s:continue
                n+=1
                got=search(ex)
                if got is not None:
                    mm,Y=got;need(sum(map(len,Y))==32,'positive distinct count');need(all(set(b)<=set(y) for b,y in zip(S,project(Y))),'projection inclusion');print('Four-extra witness with new projection count',s,':',ex,mm,Y,'tested',n,flush=True);break
            else:print('No four-extra witness with new projection count',s,'tested',n,flush=True)
if __name__=='__main__':main()
