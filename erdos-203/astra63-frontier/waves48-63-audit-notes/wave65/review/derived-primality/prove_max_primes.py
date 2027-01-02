#!/usr/bin/env python3
"""Pocklington proof search for reported maximum bad primes only; not full list."""
import csv, json, math, sys
from pathlib import Path
import sympy as sp

def mr64(n):
    if not 2 <= n < 2**64:
        return False
    if n in (2,3):
        return True
    if n % 2 == 0:
        return False
    d=n-1;s=0
    while d%2==0:
        d//=2;s+=1
    for a in (2,325,9375,28178,450775,9780504,1795265022):
        if a%n==0:
            continue
        x=pow(a,d,n)
        if x in (1,n-1):
            continue
        for _ in range(s-1):
            x=pow(x,2,n)
            if x==n-1:
                break
        else:
            return False
    return True

cert={}
# Portable hints found with GNU factor; the independently checking verifier
# accepts them only via valid recursive Pocklington witnesses and divisibility.
HINTS={
    1976818288312317683197: (44407651517,44515263041),
    70477946675267050769: (6687784031,10538310799),
    3203755833565022641267694186359891: (522064106437781,6136709637874410311),
}
def prove(n):
    if str(n) in cert:return True
    if n<2**64:
        if not mr64(n):return False
        cert[str(n)]={"kind":"mr64"}
        return True
    if not sp.isprime(n):return False
    try:fac=sp.factorint(n-1,limit=20000)
    except Exception:return False
    refined={}
    for q,e in fac.items():
        q=int(q);e=int(e)
        sub=HINTS.get(q,(q,))
        if math.prod(sub)!=q:
            raise ValueError("invalid factoring hint")
        for r in sub:
            refined[r]=refined.get(r,0)+e
    fac=refined
    f=1;w=[]
    for q,e in sorted(fac.items()):
        q=int(q);e=int(e)
        if not prove(q):continue
        for a in range(2,300):
            if pow(a,n-1,n)==1 and math.gcd(pow(a,(n-1)//q,n)-1,n)==1:
                f*=q**e;w.append([q,e,a]);break
    if f*f<=n:return False
    cert[str(n)]={"kind":"pocklington","factors":w}
    return True

def verify(n, cert, seen=None):
    if seen is None:seen=set()
    if n in seen:return True
    c=cert.get(str(n))
    if c is None:return False
    if c["kind"]=="mr64":ok=mr64(n)
    elif c["kind"]=="pocklington":
        F=1;qs=set()
        for q,e,a in c["factors"]:
            if not (1<q<n and e>=1 and 1<a<n and q not in qs and verify(q,cert,seen)):return False
            qs.add(q);F*=q**e
            if pow(a,n-1,n)!=1 or math.gcd(pow(a,(n-1)//q,n)-1,n)!=1:return False
        ok=(n-1)%F==0 and F*F>n
    else:return False
    if ok:seen.add(n)
    return ok

if __name__=="__main__":
    p=Path(sys.argv[1]);r=list(csv.DictReader(p.open(),delimiter="\t"))
    targets=sorted({int(x["max_bad_prime"]) for x in r if int(x["max_bad_prime"])>=2**64})
    good=[];bad=[]
    for n in targets:
        if prove(n) and verify(n,cert):good.append(n);print("PROVED",n,flush=True)
        else:bad.append(n);print("UNPROVED",n,flush=True)
    print("PROVED",len(good),"of",len(targets),flush=True)
    Path(sys.argv[2]).write_text(json.dumps({"scope":"reported distinct maximum bad primes >= 2**64, not all bad primes","proved":good,"unproved":bad,"certificates":cert},indent=2)+"\n")
