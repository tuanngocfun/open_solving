#!/usr/bin/env python3
"""Exact m=-1 integer matrix evaluation and universal arithmetic-progression covers."""
from math import comb,gcd,isqrt
from itertools import combinations,permutations,product
from functools import lru_cache

def need(c,msg):
    if not c:raise ValueError(msg)

@lru_cache(None)
def prodpol(c,d):
    if min(c,d)<0:return {}
    p={(c-i,i):comb(c,i) for i in range(c+1)};s={(d-j,j):(-1)**j*comb(d,j) for j in range(d+1)};o={}
    for (x,y),v in p.items():
      for (u,w),z in s.items():o[x+u,y+w]=o.get((x+u,y+w),0)+v*z
    return o

def coeff(u,v,c,d):return prodpol(c,d).get((u,v),0)
def det(M):
    n=len(M);z=0
    for p in permutations(range(n)):
        inv=sum(p[i]>p[j] for i in range(n) for j in range(i+1,n));v=(-1)**inv
        for i,j in enumerate(p):v*=M[i][j]
        z+=v
    return z

def factors(n):
    n=abs(n);o=[]
    for p in range(2,isqrt(n)+1):
        if p*p>n:break
        if n%p:continue
        o.append(p)
        while n%p==0:n//=p
    if n>1:o.append(n)
    return o

def prime(q):return q>=2 and all(q%d for d in range(2,isqrt(q)+1))

def main():
    generic=[];rank=[];exception=[];finer=[]
    for a in range(3,12):
      for d in range(2,(a+9)//2+1):
        b=11;c=a+9-d;t=(a,b,c,d);mx=max(t)
        K=coeff(a-1,b-1,c,d)
        M1=[[coeff(a-2+i,b-1-i,c-1,d),coeff(a-2+i,b-1-i,c,d-1)] for i in range(2)]
        D=det(M1);M2=[]
        for u,v in ((a-3,b-1),(a-2,b-2),(a-1,b-3)):
            M2.append([-coeff(u+2,v,c,d) if u+2>=a else 0,-coeff(u,v+2,c,d) if v+2>=b else 0,coeff(u,v,c-2,d),coeff(u,v,c,d-2)])
        G=gcd(*(det([[row[j] for j in cs] for row in M2]) for cs in combinations(range(4),3)))
        if K==0:
            generic.append(t);need(D and all(p<=mx for p in factors(D)),('centering',t,D))
            if G==0:rank.append(t)
            else:need(all(p<=mx for p in factors(G)),('unexpected rank',t,G))
            print('generic',t,'centering',D,'M2 minors gcd',G)
        else:
            for q in factors(K):
                if q>mx:
                    need(D%q and G%q,('exceptional centering or rank',t,q,D,G))
                    exception.append((t,q));print('nongeneric',t,q,'centering mod q',D%q,'M2 gcd mod q',G%q)
    need(len(generic)==6 and len(rank)==4 and len(exception)==4,'census')
    print('PASS all 61 shapes, 6 generic K0 roots, 4 generic M2 rank drops, 4 proper nongeneric roots no rank drops')
    # Infinite family: if |x-y|>k then |x+y|<=10-(k+1)=9-k.
    for k in (1,2,3,4):
        t=(11,11,19-2*k,2*k+1);need(t in rank,('shape',t))
        A=B=list(range(-5,6));C=list(range(-(9-k),10-k));D=list(range(-k,k+1))
        need(tuple(map(len,(A,B,C,D)))==t,'sizes')
        need(all(abs(x+y)+abs(x-y)==2*max(abs(x),abs(y))<=10 and (x+y in C or x-y in D) for x,y in product(A,B)),'integer covering')
        n=0
        for q in range(max(t)+1,201):
            if not prime(q):continue
            AA,BB,CC,DD=map(lambda x:set(v%q for v in x),(A,B,C,D))
            need(tuple(map(len,(AA,BB,CC,DD)))==t and all(sum(S)%q==0 for S in (AA,BB,CC,DD)),'proper centered projection')
            need(all((x+y)%q in CC or (x-y)%q in DD for x,y in product(AA,BB)),('modular cover',t,q));n+=1
        print('INFINITE FAMILY',t,'integer 121/121 covered, modular direct checks',n,'proper primes <=200')
if __name__=='__main__':main()
