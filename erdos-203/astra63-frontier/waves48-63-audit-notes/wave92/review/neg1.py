"""Recheck W90 witness rows only, not completeness of the prime scan."""
import sys
from collections import Counter
from math import isqrt

def require(ok, key):
    if not ok:
        raise ValueError(key)

def check(p,q):
    require(p > 3 and all(p%d for d in range(2,isqrt(p)+1)),p)
    h,r = divmod(p-1,q*q)
    require(not r,p)
    a,b = (pow(x,h,p) for x in (2,3))
    # Both orders divide q^2. The only proper divisors divide q.
    aq,bq = pow(a,q,p), pow(b,q,p)
    return (a*b%p==1 and aq!=1 and bq!=1, aq==bq==1, h)

def main(path):
    seen=set()
    flags=Counter()
    counts=Counter()
    summary={}
    expected={23:244,29:126,31:108,47:33,53:22}
    with open(path,encoding='ascii') as f:
        for line in f:
            tag,*values=line.split()
            if tag=='S':
                q=int(values[0])
                require(q not in summary,q)
                summary[q]=int(values[-1])
                continue
            if tag=='N':
                require(values==['50000000','3001132'],line)
                continue
            q,p,D,m,flag=map(int,values)
            require(tag=='W' and q in expected and p<=50000000 and (q,p) not in seen,line)
            seen.add((q,p))
            counts[q]+=1
            neg,k,h=check(p,q)
            d=q*q
            while h%q==0:
                h//=q
                d*=q
            require(D==d and 0<m<D and m%q and pow(2,h*m,p)==pow(3,h,p),line)
            require(not k and flag==int(neg) and neg==(m%(q*q)==q*q-1),line)
            flags[q]+=flag
            if neg:
                print(q,p,'neg1',neg,'Kummer',k)
    require(dict(counts)==expected and dict(flags)==summary=={23:6,29:3,31:2,47:0,53:0},flags)
    neg,k,h=check(131764573,53)
    require(not neg and k and pow(6,h,131764573)!=1,'control')
    print('PASS: 533 W rows; 11 strict neg1, 0 Kummer; q=53 Kummer-only control')

if __name__=='__main__':
    main(sys.argv[1])
