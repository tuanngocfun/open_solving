#!/usr/bin/env python3
"""Independent witness replay using trial division and grouped binomial products."""
from collections import Counter
from math import comb,isqrt
from pathlib import Path
import json

def need(c,m):
    if not c: raise RuntimeError(m)

def divisors(n):
    ans=[]
    d=2
    while d*d<=n:
        if n%d==0:
            ans.append(d)
            while n%d==0:n//=d
        d+=1
    if n>1:ans.append(n)
    return ans

def order(p):
    need(p>=5 and all(p%d!=0 for d in range(2,isqrt(p)+1)),('prime',p))
    n=p-1
    for r in divisors(n):
        while n%r==0 and pow(2,n//r,p)==pow(3,n//r,p)==1:n//=r
    need((p-1)%n==0 and pow(2,n,p)==pow(3,n,p)==1,('order',p,n))
    need(all(pow(2,n//r,p)!=1 or pow(3,n//r,p)!=1 for r in divisors(n)),('minimal',p,n))
    return n

def convolve(a,b,q):
    c=[0]*(len(a)+len(b)-1)
    for i,v in enumerate(a):
        for j,w in enumerate(b):
            c[i+j]=(c[i+j]+v*w)%q
    return c

for f in ('pilot_2m_i2.json','pilot_500k_i3.json'):
    data=json.loads((Path(__file__).parent/f).read_text())
    removed=set()
    for row in data['polynomial']['polynomial_logs']:
        q,N,depth=row['q'],row['N'],row['depth']
        cnt=Counter()
        need(N==len(row['ps'])==len(set(row['ps'])),('row identities',q))
        for p in row['ps']:
            e=order(p)
            need(p<=data['pmax'] and (p-1)//e<=data['index'],('scope',p,e))
            need(e%q**depth==0 and e%q**(depth+1)!=0,('depth',p,e))
            a,b=pow(2,e//q,p),pow(3,e//q,p)
            if a==1:
                need(b!=1,('trivial',p,e,q))
                cnt[q]+=1
            else:
                matches=[j for j in range(q) if pow(a,j,p)==b]
                need(len(matches)==1,('direction',p,e,q))
                cnt[matches[0]]+=1
        need(dict(cnt)=={int(k):v for k,v in row['counts'].items()},('histogram',q))
        poly=[1]
        for m,n in cnt.items():
            if m==q:continue
            # Coefficients [X^j] of (X+m)^n; Y tracks homogeneous degree.
            poly=convolve(poly,[comb(n,j)*pow(m,n-j,q)%q for j in range(n+1)],q)
        i,s=row['witness']
        need(i<q and N-i<q and i>=0 and N-i>=0 and poly[i]==s and s!=0,('witness',q,N,i,s))
        removed.update(row['ps'])
        print(f,q,depth,N,i,N-i,s,'PASS')
    J=set(data['jamison']['remaining_ps']); P=set(data['polynomial']['remaining_ps'])
    need(P<=J and J-P==removed&J,('delta',f,len(removed)))
    need(len(J-P)==data['jamison']['remaining']-data['polynomial']['remaining'],('count',f))
    print(f,'union',len(removed),'new beyond Jamison',len(J-P),'PASS')
