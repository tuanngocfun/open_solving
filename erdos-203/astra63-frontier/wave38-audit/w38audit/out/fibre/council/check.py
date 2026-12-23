#!/usr/bin/env python3
"""Independent exact Wave38 coupled-fibre replay; no producer import."""
from pathlib import Path
from fractions import Fraction as F
from math import gcd,isqrt,comb
from itertools import combinations
from functools import lru_cache
import json

HERE=Path(__file__).resolve().parent
def need(c,msg):
    if not c:raise ValueError(msg)
def prime(n):return n>=2 and all(n%d for d in range(2,isqrt(n)+1))
def pf(n):
    out=[]
    for i in range(2,isqrt(n)+1):
        if n%i:continue
        out.append(i)
        while n%i==0:n//=i
        if i*i>n:break
    if n>1:out.append(n)
    return out
# independent odd-index sieve
LIMIT=1500000
odd=bytearray(b'\1')*((LIMIT+1)//2);odd[0]=0
for k in range(3,isqrt(LIMIT)+1,2):
    if odd[k//2]:
        i=k*k//2;odd[i::k]=b'\0'*len(odd[i::k])
PRIMES=[2]+[2*i+1 for i in range(1,len(odd)) if odd[i]]

def census(L):
    rem=gcd((1<<L)-1,pow(3,L)-1);g0=rem
    rows=[]
    for p in PRIMES:
        if rem%p:continue
        need(p>3 and prime(p),'invalid prime')
        n=0
        while rem%p==0:
            rem//=p;n+=1
        # independent minimal order via divisors of gcd(L,p-1)
        e=gcd(L,p-1)
        for r in pf(e):
            while e%r==0 and pow(2,e//r,p)==pow(3,e//r,p)==1:e//=r
        need(pow(2,e,p)==pow(3,e,p)==1 and all(pow(2,e//r,p)!=1 or pow(3,e//r,p)!=1 for r in pf(e)),'order')
        rows.append((p,e,n))
        if rem==1:break
    need(rem==1,'incomplete census')
    return rows,g0

def direction(p,q,L):
    # use the actual fibre step L/q and direct group character row.
    u,v=pow(2,L//q,p),pow(3,L//q,p)
    need(pow(u,q,p)==pow(v,q,p)==1 and (u,v)!=(1,1),'invalid fibre')
    if u==1:return q
    a=1
    for x in range(q):
        if a==v:return x
        a=a*u%p
    raise ValueError('no slope')

@lru_cache(None)
def obstruction(q,h):
    N=sum(h); D=sum(m>0 for m in h); m=max(h)
    if N<q:return ('count',N)
    if m<q and N-m<q:return ('parallel',N,m)
    if D<=q and N<q-1+D:return ('jamison',N,D)
    if N>2*q-2:return None
    # Coefficients of X^i Y^(N-i), grouped binomial convolution.
    a=[1]
    for d,c in enumerate(h[:-1]):
        if not c:continue
        b=[comb(c,i)*pow(d,c-i,q)%q for i in range(c+1)]
        t=[0]*(len(a)+c)
        for i,u in enumerate(a):
            for j,v in enumerate(b):t[i+j]=(t[i+j]+u*v)%q
        a=t
    for i in range(max(0,N-q+1),min(q-1,len(a)-1)+1):
        if a[i]:return ('poly',i,N-i,a[i])
    return None

def hist(ds,q):
    h=[0]*(q+1)
    for d in ds:h[d]+=1
    return tuple(h)
def process(row):
    L,q,r=(row[x] for x in ('L','q1','q2'))
    need(prime(q) and prime(r) and q!=r and L%(q*r)==0 and gcd(L//(q*r),q*r)==1,'CRT')
    rows,G=census(L);cl={ij:[] for ij in [(0,0),(1,0),(0,1),(1,1)]}
    for p,e,n in rows:cl[(int(e%q==0),int(e%r==0))].append((p,e))
    base=sum((F(1,e) for p,e in cl[0,0]),F(0))
    need(base<1 and base==F(row['base']),'base')
    need([len(cl[k]) for k in cl]==row['partition'],'partition')
    a=hist([direction(p,q,L) for p,e in cl[1,0]],q)
    b=hist([direction(p,r,L) for p,e in cl[0,1]],r)
    d=[(direction(p,q,L),direction(p,r,L),p) for p,e in cl[1,1]]
    need(a==tuple(row['hist_q1'].get(str(i),0) for i in range(q+1)),'h1')
    need(b==tuple(row['hist_q2'].get(str(i),0) for i in range(r+1)),'h2')
    need([list(x) for x in d]==row['mixed'],'mixed slopes')
    weights=row['dual']['weights'];den=row['dual']['den'];edges=row['dual']['edges']
    need(type(den) is int and den>0 and all(type(w) is int and w>=0 for w in weights),'weights')
    e2=[(i,j) for i,j in combinations(range(len(d)),2) if d[i][0]!=d[j][0]]
    need(e2==[tuple(x) for x in edges] and len(weights)==len(e2),'edge identity')
    need(F(sum(weights),den)==F(row['dual']['certificate_total']),'weight total')
    masks=[((1<<i)|(1<<j),w) for (i,j),w in zip(e2,weights)]
    count=0;minr=len(d)+1;minf=len(masks)+1;eligible=[]
    for bits in range(1<<len(d)):
        h=list(b)
        for i,(_,s,_) in enumerate(d):
            if bits>>i&1:h[s]+=1
        if obstruction(r,tuple(h)):continue
        eligible.append(bits)
        seen=[w for edge,w in masks if bits&edge==edge]
        need(sum(seen)>=den,'dual violation '+str(bits))
        count+=1;minr=min(minr,bits.bit_count());minf=min(minf,len(seen))
    need((count,minr,minf)==(row['eligible'],row['rmin'],row['fmin']),'subset counts')
    # Check monotonicity of relaxed eligibility. Not required for proof because
    # every eligible subset is checked, but relevant to LP discovery pruning.
    eset=set(eligible);nonmonotone=0
    for s in eligible:
        for i in range(len(d)):
            if not s>>i&1 and (s|(1<<i)) not in eset:nonmonotone+=1
    U=min(sum(weights)//den,len(e2)//minf)
    need(U==row['u_max'],'U')
    witnesses=[]
    for k in range(q+1):
        aug=list(a);aug[k]+=U
        ob=obstruction(q,tuple(aug))
        witnesses.append([k,list(ob) if ob else None])
    need(witnesses==row['augment'] and any(x[1] for x in witnesses),'first-fibre obstruction')
    print(json.dumps(dict(L=L,primes=len(rows),gcd_bits=G.bit_length(),maxp=max(p for p,e,n in rows),base=str(base),partition=row['partition'],subsets=1<<len(d),eligible=count,rmin=minr,fmin=minf,nonmonotone_edges=nonmonotone,capacity_U=U,witness=next(w for w in witnesses if w[1]),status='PASS')),flush=True)

if __name__=='__main__':
    rows=[json.loads(s) for s in (HERE.parent/'replay.jsonl').read_text().splitlines()]
    need([row['L'] for row in rows]==[120120,180180,240240,288288,432432,576576],'period list')
    for row in rows:process(row)
