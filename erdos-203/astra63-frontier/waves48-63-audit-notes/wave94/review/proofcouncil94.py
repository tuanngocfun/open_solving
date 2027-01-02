"""Independent factor-free order-support oracle, scoped to residual-bin lemma."""
import importlib.util
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

def prime_factors(n):
    out = []
    t = 2
    while t*t <= n:
        if n % t == 0:
            out.append(t)
            while n % t == 0:
                n //= t
        t += 1
    if n > 1:
        out.append(n)
    return out

def brute_order(p):
    if p in (2,3):
        return None
    a = b = 1
    for d in range(1,p):
        a=a*2%p
        b=b*3%p
        if a==b==1:
            return d
    raise RuntimeError("order")

def require(condition, msg):
    if not condition:
        raise RuntimeError(msg)

def main():
    peer_path, direction_path = sys.argv[1:3]
    spec = importlib.util.spec_from_file_location("peer",peer_path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    cache={}
    checks=accepted=compound=0
    for H in range(2,1601):
        primes=prime_factors(H)
        for p in primes:
            if p not in cache:
                cache[p]=brute_order(p)
        for d in range(1,49):
            expected=all(cache[p]==d for p in primes)
            try:
                mod.check_exact_order_support(H,d,2*d)
                got=True
            except ValueError:
                got=False
            require(got==expected, (H,d,primes,expected,got))
            checks+=1
            accepted+=got
            compound+=got and (len(primes)>1 or H!=primes[0])
    print(f"small exact support oracle {checks} checks, {accepted} accepted, {compound} composite/power positives")
    count=0
    for row in json.loads(Path(direction_path).read_text())['rows']:
        hprod=1
        mass=Fraction(0)
        for b in row['bins']:
            H = int(b['bin_hex'],16)
            # All six pinned bins happen to be prime, but independently prove it.
            require(not any(H%i==0 for i in range(2,math.isqrt(H)+1)), ('composite',H))
            d=b['d']
            require(pow(2,d,H)==pow(3,d,H)==1,'not order divisor')
            require(all((pow(2,d//r,H),pow(3,d//r,H))!=(1,1) for r in prime_factors(d)), 'nonminimal')
            step=math.lcm(d,2)
            P=22000000
            first=(P-1)//step*step+1
            if first<=P:
                first+=step
            require(first==b['first'] and step==b['step'],'AP endpoints')
            require(first <= H < first*(first+step),'count bracket')
            require(H>P and H%step==1,'cutoff and progression')
            mod.check_capacity(H,d,row['L'],P,1,first,step)
            hprod*=H
            mass+=Fraction(1,d)*(Fraction(row['q'],row['q']-row['k']) if d%row['q']==0 else 1)
            count+=1
            print("real exact prime/order/cutoff/capacity",row['L'],H,d)
        require(hprod==int(row['residual_hex'],16),'residual identity')
        require(mass==Fraction(row['tail']),'tail')
    require(count==6,'six real bins')
    print("PASS six bins scope only")

if __name__=='__main__':
    main()
