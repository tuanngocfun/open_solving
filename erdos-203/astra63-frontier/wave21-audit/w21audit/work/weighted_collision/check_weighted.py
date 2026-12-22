"""Exact weighted collision lemma diagnostics, no external libs."""
from fractions import Fraction as F
from math import comb
from itertools import product
def need(b,msg):
    if not b:raise RuntimeError(msg)
def choose(n,t):return comb(n,t) if n>=t>=0 else 0
def C(q,d,t):
    a=q*d;k=a.numerator//a.denominator+1
    need(2<=t<=k,'threshold')
    v=t*a/(t-1)
    n=max(k,v.numerator//v.denominator)
    return (n-a)/(q*(1-d)*choose(n,t))
def elem(xs,t):
    v=[F(1)]+[F(0)]*t
    for x in xs:
        for k in range(t,0,-1):v[k]+=x*v[k-1]
    return v[t]
checks=0
for q,d,t in [(5,F(3,5),2),(7,F(3,7),3),(11,F(3,20),2),(29,F(3,20),2),(29,F(3,20),3),(29,F(3,20),5)]:
    c=C(q,d,t)
    for xs in product([F(0),F(1,3),F(2,3),F(1)],repeat=6):
        x=sum(xs);n=x.numerator//x.denominator
        low=choose(n,t)+(x-n)*choose(n,t-1)
        e=elem(xs,t)
        need(e>=low,'packing')
        need(max(F(0),(min(F(1),x/q)-d)/(1-d))<=c*e,'charge')
        checks+=1
    print(q,d,t,c)
print('PASS',checks,'exact fractional vector checks')
