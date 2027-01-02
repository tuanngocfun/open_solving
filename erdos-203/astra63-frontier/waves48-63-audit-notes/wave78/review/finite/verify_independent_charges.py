"""Audit independent global GCD/census results.

Each residual factor is partitioned by its minimal simultaneous order e:
strip the *whole* prime-power support of gcd(H,2^e-1,3^e-1) from H before
moving to the next divisor.  Distinct unknown primes of order e occupy
different terms in the progression 1 mod lcm(2,e), above cutoff.  Their
product is bounded by the whole extracted prime-power product.
"""
import json,math,sys
from pathlib import Path
from fractions import Fraction
CUTOFF=22_000_000

def need(ok,msg):
    if not ok: raise ValueError(msg)

def divisors(L):
    small=[d for d in range(1,math.isqrt(L)+1) if L%d==0]
    return sorted(set(small+[L//d for d in small]))

def charge(L,H):
    remaining=H; residual=[]
    for e in divisors(L):
        if remaining==1: break
        common=math.gcd(remaining,pow(2,e,remaining)-1,pow(3,e,remaining)-1)
        if common==1: continue
        bin_product=1
        while True:
            g=math.gcd(remaining,common)
            if g==1: break
            remaining//=g
            bin_product*=g
        step=math.lcm(e,2)
        p_min=step*((CUTOFF-1)//step+1)+1
        cap=0; prod=1
        while prod*p_min<=bin_product:
            prod*=p_min
            p_min+=step
            cap+=1
        need(cap>0,(L,e,bin_product))
        residual.append({'e':e,'prime_power_product':str(bin_product),'cap':cap})
    need(remaining==1,L)
    need(math.prod(int(x['prime_power_product']) for x in residual)==H,L)
    return residual,sum((Fraction(r['cap'],r['e']) for r in residual),Fraction(0))

def read(path):
    rows=[]
    for line in Path(path).read_text().splitlines():
        L,bits,bins,count,H,known,_,_ = line.split('\t')
        L,bits,bins,count,H=map(int,(L,bits,bins,count,H))
        known=Fraction(known)
        need(bins==len(divisors(L)),L)
        rs,unknown=charge(L,H)
        full=known+unknown
        rows.append({'L':L,'G_bits':bits,'divisor_bins':bins,'known_primes':count,
                     'residual_global':str(H),'unknown_bins':rs,'qS':str(known),
                     'qR':str(unknown),'qTot':str(full),'margin':str(1-full),
                     'closed':full<1})
    return rows

if __name__=='__main__':
    rows=[r for name in sys.argv[1:] for r in read(name)]
    need(len({r['L'] for r in rows})==len(rows),'duplicates')
    print(json.dumps(rows,indent=2))
