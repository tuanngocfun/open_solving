"""Independent deterministic verification of T03 residual factors.
Factor discovery uses SymPy, verification uses seven-base MR below 2**64
and full n-1 Pocklington certificates above it.
"""
from pathlib import Path
import json, math, sympy as sp
BASES=(2,325,9375,28178,450775,9780504,1795265022)
def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def mr64(n):
    if n<2 or n>=2**64:return False
    if n%2==0:return n==2
    d=n-1;s=0
    while not d%2:d//=2;s+=1
    for a in BASES:
        a%=n
        if not a:continue
        x=pow(a,d,n)
        if x in (1,n-1):continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1:break
        else:return False
    return True
def verify(c):
    n=c['n']
    if n<2**64:return mr64(n)
    fac=c['factors'];subs=c['subcerts'];wit=c['witnesses']
    if math.prod(int(p)**e for p,e in fac.items())!=n-1:return False
    if set(fac)!=set(subs) or set(fac)!=set(wit):return False
    for p,e in fac.items():
        if e<1 or subs[p]['n']!=int(p) or not verify(subs[p]):return False
        a=wit[p]
        if not (1<a<n and pow(a,n-1,n)==1 and math.gcd(pow(a,(n-1)//int(p),n)-1,n)==1):return False
    return True
def build(n):
    if n<2**64:
        need(mr64(n),f'composite {n}')
        return {'n':n}
    fac={str(p):int(e) for p,e in sp.factorint(n-1).items()}
    need(math.prod(int(p)**e for p,e in fac.items())==n-1,'factor product')
    subs={p:build(int(p)) for p in fac}
    wit={}
    for p in fac:
        a=next((a for a in range(2,10000) if pow(a,n-1,n)==1 and math.gcd(pow(a,(n-1)//int(p),n)-1,n)==1),None)
        need(a is not None,'no witness')
        wit[p]=a
    c={'n':n,'factors':fac,'subcerts':subs,'witnesses':wit}
    need(verify(c),'cert invalid')
    return c
def main():
    root=Path(__file__).parent
    products=json.loads((root/'factor_products.json').read_text())
    primes=set()
    for r,fac in products.items():
        need(math.prod(int(p)**e for p,e in fac.items())==int(r),'residual multiplication failure')
        primes.update(map(int,fac))
    certs={str(p):build(p) for p in sorted(primes)}
    need(all(verify(c) for c in certs.values()),'verification failure')
    payload={'residuals':len(products),'distinct_primes':len(primes),'above64':sum(p>=2**64 for p in primes),'certs':certs}
    (root/'factor_certificates.json').write_text(json.dumps(payload,indent=2,sort_keys=True)+'\n')
    print(json.dumps({k:v for k,v in payload.items() if k!='certs'}))
if __name__=='__main__':main()
