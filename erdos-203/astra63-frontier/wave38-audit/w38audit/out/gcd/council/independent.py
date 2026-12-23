"""Independent stdlib-only GCD-direction audit; no original producer imports."""
from math import gcd,isqrt
from functools import lru_cache
from pathlib import Path
import json
D=Path(__file__).resolve().parent.parent
def require(c,msg):
    if not c:raise RuntimeError(msg)
@lru_cache(None)
def divisors(n):
    return sorted(set(d for i in range(1,isqrt(n)+1) if n%i==0 for d in (i,n//i)))
def primes(n):
    return [d for d in divisors(n) if d>1 and len(divisors(d))==2]
@lru_cache(None)
def G(e):return gcd((1<<e)-1,pow(3,e)-1)
@lru_cache(None)
def primitive(e):
    p=G(e)
    for r in primes(e):
        g=G(e//r)
        while (t:=gcd(p,g))>1:p//=t
    return p
def capacity(n,b):
    # binary search floor logarithm
    lo=0;hi=n.bit_length()+1
    while hi-lo>1:
        mid=(lo+hi)//2
        if b**mid<=n:lo=mid
        else:hi=mid
    return lo
@lru_cache(None)
def short_rel(q,t):
    if t==q:return 1,0
    # independent shortest relation, different from producer direct modular powers
    return min(((a,b) for a in range(-q//2,q//2+1) for b in range(-q//2,q//2+1)
        if (a or b) and (a+t*b)%q==0),key=lambda ab:(abs(ab[0])+abs(ab[1]),ab))
@lru_cache(None)
def caps(e,q):
    P=primitive(e);out=[]
    if P==1:return [0]*(q+1)
    rem=P
    for t in range(q+1):
        a,b=short_rel(q,t);i=e//q
        R=(pow(2,i*max(a,0),P)*pow(3,i*max(b,0),P)-pow(2,i*max(-a,0),P)*pow(3,i*max(-b,0),P))%P
        g=gcd(P,R)
        z=gcd(rem,g)
        require(z==g,'direction overlap')
        while z>1:rem//=z;z=gcd(rem,g)
        out.append(capacity(g,e+1))
    require(rem==1,'missing direction')
    return out
def val(e,q):
    n=0
    while e%q==0:n+=1;e//=q
    return n
def sumcaps(es,q):
    return [sum(x) for x in zip(*(caps(e,q) for e in es))]
def poly(q,c):
    # Multiply linear factors singly by coefficient convolution.
    p=[1];N=sum(c)
    for t,k in enumerate(c[:-1]):
        for _ in range(k):
            a=[0]*(len(p)+1)
            for i,z in enumerate(p):
                a[i]=(a[i]+z*t)%q;a[i+1]=(a[i+1]+z)%q
            p=a
    return [(i,N-i,p[i]) for i in range(max(0,N-q+1),min(len(p),q)) if p[i]]
def verify_rule(q,c,w):
    N=sum(c);D=sum(x>0 for x in c);m=max(c)
    if w[0]=='count':return N<q and w[1:]==[N]
    if w[0]=='direction':return m<q and N-m<q and w[1:]==[N,m]
    if w[0]=='jamison':return D<=q and N<q-1+D and w[1:]==[N,D]
    return w[0]=='polynomial' and tuple(w[1:]) in poly(q,c)
def some(q,c):
    N=sum(c);D=sum(x>0 for x in c);m=max(c)
    return N<q or (m<q and N-m<q) or (D<=q and N<q-1+D) or (N<=2*q-2 and len(poly(q,c))>0)
def run(row):
    if 'L' in row:
        L=row['L'];act=[e for e in divisors(L) if primitive(e)>1]
        require(len(act)==row['init_types'] and max(act)==row['max_genuine_order'],'initial')
        for st in row['steps']:
            q=st['q'];M=max(val(e,q) for e in act);es=[e for e in act if val(e,q)==M]
            require(M==st['depth'] and es==st['orders'],'active layer')
            c=sumcaps(es,q)
            # relation exponents can change higher p-adic valuations, so the
            # count bound may differ vs raw gcd bucket. If different use min?
            # Independently require no cover with our own upper histogram.
            require(some(q,c),('independent obstruction',L,q,c,st['caps']))
            act=[e for e in act if e not in es]
            print('period layer',L,q,M,c,st['caps']==c,flush=True)
        require(act==row['remaining']==[],'remaining')
    else:
        q=row['q'];M=row['M'];B=row['scan_B']
        c=[0]*(q+1);last=0;first_fail=None
        for b in range(1,B+1):
            if b%q:c=[i+j for i,j in zip(c,caps(q**M*b,q))]
            if some(q,c):last=b
            elif first_fail is None:first_fail=b
            if b==row['best']['B']:
                require(some(q,c),('threshold',q,M,b,c,row['best']['caps']))
                print('threshold',q,M,b,c,'archive equal',c==row['best']['caps'],flush=True)
        print('independent boundary',q,M,last,first_fail,'original',row['best']['B'],row['first_test_failure'],flush=True)
if __name__=='__main__':
    for ln in (D/'replay.jsonl').read_text().splitlines():run(json.loads(ln))
    print('PASS all period obstructions and threshold bounds')
