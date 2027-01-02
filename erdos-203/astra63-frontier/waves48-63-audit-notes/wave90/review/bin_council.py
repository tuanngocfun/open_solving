#!/usr/bin/env python3
"""Verify independently the residual AP bins of supplied finite-period W90 rows."""
import argparse
import json
import math
from fractions import Fraction
from pathlib import Path

def require(ok, why):
    if not ok:
        raise ValueError(why)

def isprime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    return all(n % j for j in range(3, math.isqrt(n)+1, 2))

def factors(n):
    out=[]
    d=2
    while d*d<=n:
        v=0
        while n%d==0:
            n//=d; v+=1
        if v:
            out.append((d,v))
        d=3 if d==2 else d+2
    if n>1:
        out.append((n,1))
    return out

def joint_order_at_most(p,L):
    e=math.gcd(p-1,L)
    require(pow(2,e,p)==pow(3,e,p)==1,(p,L,'base order not divisible'))
    for q,v in factors(e):
        while e%q==0 and pow(2,e//q,p)==pow(3,e//q,p)==1:
            e//=q
    return e

def bin_factors(n,first,step):
    out=[]
    p=first
    while p*p<=n:
        v=0
        while n%p==0:
            n//=p;v+=1
        if v:
            require(isprime(p),(p,'not prime'))
            out.append((p,v))
        p+=step
    if n>1:
        require(n>=first and (n-1)%step==0 and isprime(n),(n,'not prime or invalid residue'))
        out.append((n,1))
    return out

def fld(rows, cutoff):
    seen=set();out=[];counts={'rows':0,'nontrivial_residual_rows':0,'bins':0,'distinct_prime_incidences':0,'valuation_sum':0}
    max_prime=0
    for r in rows:
        L=r['L']; require(L>0 and L not in seen,(L,'duplicate/bad L'));seen.add(L)
        known={p for p,e,v in r['known']}
        R=int(r['residual_hex'],16); G=int(r['gcd_hex'],16)
        require(math.prod(p**v for p,e,v in r['known'])*R==G,(L,'declared G product'))
        require(len(known)==len(r['known']),(L,'known duplicate'))
        qs=r['moduli'];ks=r['ks']
        require(len(qs)==len(ks) and all(0<k<q and L%q==0 and len(factors(q))==1 for q,k in zip(qs,ks)) and all(math.gcd(q,t)==1 for i,q in enumerate(qs) for t in qs[:i]),(L,'CRT moduli and k'))
        used_d=set();used_p=set();prod_bins=1;tail=Fraction()
        report=[]
        for b in r['bins']:
            d=b['d'];c=b['c'];step=b['step'];first=b['first'];n=int(b['bin_hex'],16)
            require(d>0 and L%d==0 and d not in used_d and n>1 and c>=1,(L,d,'bin domain'))
            used_d.add(d)
            require(step==math.lcm(d,2) and first==1+((cutoff-1)//step+1)*step,(L,d,'first/step mismatch'))
            cap_product=math.prod(first+j*step for j in range(c))
            require(cap_product<=n<cap_product*(first+c*step),(L,d,'maximal capacity mismatch'))
            fs=bin_factors(n,first,step)
            require(len(fs)<=c and math.prod(p**v for p,v in fs)==n,(L,d,'factor product/cap'))
            for p,v in fs:
                require(p>cutoff and p not in known|used_p and v>=1,(L,p,'cutoff or duplicate'))
                used_p.add(p);max_prime=max(max_prime,p)
                require(joint_order_at_most(p,L)==d,(L,p,'wrong exact joint order'))
                require(pow(2,L,p**v)==pow(3,L,p**v)==1 and not(pow(2,L,p**(v+1))==pow(3,L,p**(v+1))==1),(L,p,'valuation'))
            contribution=Fraction(c,d)*math.prod(min(Fraction(math.gcd(q,d)),Fraction(q,q-k)) for q,k in zip(qs,ks))
            tail+=contribution;prod_bins*=n
            counts['bins']+=1;counts['distinct_prime_incidences']+=len(fs);counts['valuation_sum']+=sum(v for p,v in fs)
            report.append({'d':d,'capacity':c,'distinct_primes':len(fs),'factors':fs,'contribution':str(contribution)})
        require(prod_bins==R and (R==1)==(not r['bins']),(L,'incomplete bins'))
        require(tail==Fraction(r['tail']),(L,'tail mismatch'))
        counts['rows']+=1;counts['nontrivial_residual_rows']+=R>1
        out.append({'L':L,'residual':str(R),'tail':str(tail),'bins':report})
    return {'status':'PASS_RESIDUAL_ARITHMETIC_CONDITIONAL_ON_FULL_GCD','counts':counts,'max_prime':max_prime,'rows':out}

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('certificates',type=Path)
    ap.add_argument('--cutoff',type=int,default=22_000_000)
    ap.add_argument('--out',type=Path,required=True)
    a=ap.parse_args()
    raw=json.loads(a.certificates.read_text())
    z=fld(raw['rows'] if isinstance(raw,dict) else raw,a.cutoff)
    a.out.write_text(json.dumps(z,indent=2)+'\n')
    print(json.dumps({k:v for k,v in z.items() if k!='rows'},indent=2))
if __name__=='__main__':
    main()
