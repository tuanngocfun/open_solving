"""An exact obstruction on the 60 diagonal line classes."""
from collections import Counter
from math import gcd,lcm
from pool import analyze,order

def data(N):
    primes, residual, _ = analyze(N)
    assert residual == 1 and N%60 == 0
    terms=[]
    for p in primes:
        e=lcm(order(2,p,N),order(3,p,N))
        h=gcd(e//order(6,p,N),60)
        terms.append((h*(N//e),h,p))
    return sorted(terms,reverse=True)

if __name__=='__main__':
    N=12252240
    terms=data(N)
    print([(p,h,round(w/N,4)) for w,h,p in terms if h>1][:35])
    from fractions import Fraction
    lines=[t for t in range(60) if t%4 and t%3 and t%5]
    total=0
    for w,h,p in terms:
        if p in (5,7,31): continue
        total+=w*max(Counter(t%h for t in lines).values())
    result=Fraction(total,len(lines)*N)
    print('three-prime bound',result,float(result))
