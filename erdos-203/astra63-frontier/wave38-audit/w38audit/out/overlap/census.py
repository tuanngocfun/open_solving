#!/usr/bin/env python3
"""Factorized period pool, with recursively checkable primality certificates.
Discovery imports SymPy only. Other arithmetic and verification use stdlib.
"""
import math,json,sys,time
from pathlib import Path
from functools import lru_cache
S=Path(__file__).resolve().parent
def check(x,m='bad'):
    if not x:raise RuntimeError(m)
def gcd_order(e):
    return math.gcd((1<<e)-1,pow(3,e)-1)
@lru_cache(None)
def G(e):return gcd_order(e)
def divisors(n):
    return sorted(set([1,n]+[z for x in range(2,math.isqrt(n)+1) if n%x==0 for z in [x,n//x]]))
def factor_period(L):
    from sympy import factorint
    pool={}
    for e in divisors(L):
        rem=G(e)
        for p in pool:
            while rem%p==0:rem//=p
        if rem==1:continue
        fac=factorint(rem)
        check(math.prod(int(p)**int(a) for p,a in fac.items())==rem,'factor product')
        for p,a in fac.items():
            p=int(p); check(p not in pool,'new p');pool[p]=e
    full=G(L); rem=full
    for p in pool:
        while rem%p==0:rem//=p
    check(rem==1,'complete')
    return dict(sorted(pool.items()))
def mr64(n):
    check(0<n<2**64,'MR scope')
    if n<2:return False
    for p in [2,3,5,7,11,13,17,19,23,29,31,37]:
        if n%p==0:return n==p
    d=n-1;s=0
    while d%2==0:d//=2;s+=1
    for a in [2,325,9375,28178,450775,9780504,1795265022]:
        if a%n==0:continue
        x=pow(a,d,n)
        if x==1 or x==n-1:continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1:break
        else:return False
    return True
@lru_cache(None)
def primality(p):
    if p<2**64:
        check(mr64(p),f'not prime {p}');return {'p':p,'method':'deterministic-mr64'}
    from sympy import factorint
    f=factorint(p-1)
    check(math.prod(int(q)**int(e) for q,e in f.items())==p-1)
    sub=[]
    for q,e in sorted(f.items()):
        q=int(q); e=int(e)
        a=2
        while a<p:
            if pow(a,p-1,p)==1 and math.gcd(pow(a,(p-1)//q,p)-1,p)==1:break
            a+=1
        check(a<p,'witness')
        sub.append({'prime':q,'exponent':e,'witness':a,'cert':primality(q)})
    return {'p':p,'method':'pocklington-full','factors':sub}
def verify_prime(cert):
    p=cert['p']
    if cert['method']=='deterministic-mr64':
        check(mr64(p),'not prime')
    else:
        check(cert['method']=='pocklington-full')
        seen=set(); prod=1
        for v in cert['factors']:
            q,a=v['prime'],v['witness']
            check(q not in seen and v['exponent']>0 and 1<a<p)
            seen.add(q);verify_prime(v['cert']);check(v['cert']['p']==q)
            prod*=q**v['exponent']
            check(pow(a,p-1,p)==1 and math.gcd(pow(a,(p-1)//q,p)-1,p)==1)
        check(prod==p-1,'Pocklington completeness')
def verify_pool(d):
    L=d['L']; full=G(L); rem=full;seen=set()
    for row in d['rows']:
        p,e=row['p'],row['e']
        check(p>3 and p not in seen and rem%p==0 and L%e==0 and (p-1)%e==0,'row')
        seen.add(p);verify_prime(row['cert']);check(row['cert']['p']==p)
        check(pow(2,e,p)==pow(3,e,p)==1,'order')
        for r in divisors(e):
            if r==e:break
            check(pow(2,r,p)!=1 or pow(3,r,p)!=1,'minimal order')
        while rem%p==0:rem//=p
    check(rem==1,'unaccounted gcd')
    return len(seen)
def main():
    for L in map(int,sys.argv[1:] or [480480,540540,600600,864864,960960,166320,277200,360360,720720,1081080]):
        path=S/f'pool_{L}.json'
        if path.exists():d=json.loads(path.read_text())
        else:
            pool=factor_period(L)
            d={'L':L,'rows':[{'p':p,'e':e,'cert':primality(p)} for p,e in pool.items()]}
            path.write_text(json.dumps(d,indent=2))
        n=verify_pool(d)
        print(L,n,max(r['p'] for r in d['rows']),G(L).bit_length(),flush=True)
if __name__=='__main__':main()
