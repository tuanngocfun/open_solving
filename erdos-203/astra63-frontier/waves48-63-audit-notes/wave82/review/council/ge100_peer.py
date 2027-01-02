#!/usr/bin/env python3
"""Independent audit: direct finite factorization and rectangular generator enumeration."""
from pathlib import Path
from math import prod,isqrt,gcd
from fractions import Fraction
import json,argparse

def prime(p):
    return p>1 and all(p%d for d in range(2,isqrt(p)+1))
def factors(n):
    out=[]
    for d in range(2,isqrt(n)+1):
        if n%d==0:
            k=0
            while n%d==0:n//=d;k+=1
            out.append((d,k))
        if d*d>n:break
    if n>1:out.append((n,1))
    return out
def e_exact(p,L):
    # Strip each prime power from period using the defining simultaneous constraints.
    e=L
    if pow(2,e,p)!=1 or pow(3,e,p)!=1:raise ValueError('not member')
    for ell,_ in factors(L):
        while e%ell==0 and pow(2,e//ell,p)==pow(3,e//ell,p)==1:e//=ell
    return e
def joint_image(p,q):
    # Enumerate powers of both generators as a rectangular product (not BFS).
    def cycle(base):
        first=(1,1);a=first;vals=[]
        while True:
            vals.append(a);a=(a[0]*base%p,a[1]*base%q)
            if a==first:return vals
    return len({(a*c%p,b*d%q) for a,b in cycle(2) for c,d in cycle(3)})
def need(ok,m):
    if not ok:raise ValueError(m)
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--overlap',type=Path,required=True)
    parser.add_argument('--gcd',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    p=json.loads((args.overlap/'residual_pilot.json').read_text())
    matches=json.loads((args.overlap/'t03_replay.json').read_text())['overlap_pilots']
    gcds={int(n):int(h,16) for n,h in map(str.split,args.gcd.read_text().splitlines())}
    results={}
    for name,a in p.items():
        L=a['L']; G=gcds[L]; need(G==int(a['gcd_hex'],16),'GCD mismatch')
        k=a['known_prime_orders_and_valuations']; total=1; orders={}
        for q,e,v in k:
            need(q<=22000000 and q not in orders and prime(q) and v>0 and e_exact(q,L)==e,'known factors')
            orders[q]=e; total*=q**v
        need(G%total==0,'not divisor')
        residual=G//total;need(residual==int(a['residual_hex'],16),'residual mismatch')
        # Small exact residual factors: no reliance on bin count capacity.
        residual_factors=[]
        for row in a['residual_order_bins']:
            part=int(row['residual_hex'],16); need(prime(part) and part>22000000,'residual not prime')
            e=e_exact(part,L); need(e==row['order'],'residual exact order')
            residual_factors.append((part,e));need(part not in orders,'duplicate')
        need(prod(r for r,_ in residual_factors)==residual,'incomplete residual')
        charge=Fraction(0);used=set()
        for m in matches[name.lower()+'_ge100']['exact_2d_crt_pilot']['matched_pairs']:
            q,r=m['p'],m['q'];need(q!=r and q not in used and r not in used,'non-disjoint')
            e,f=orders[q],orders[r];need(joint_image(q,r)==e*f,'not full product')
            charge+=Fraction(1,e*f);used.update((q,r))
        mass=sum(Fraction(1,e) for e in orders.values());tail=sum((Fraction(1,e) for _,e in residual_factors),Fraction(0))
        net=mass-charge+tail
        need(net==Fraction(a['full_net']) and net<1,'bound mismatch')
        results[name]={'L':L,'gcd_bits':G.bit_length(),'known_primes':len(orders),'residual_factors_and_orders':residual_factors,'mass':str(mass),'charge':str(charge),'tail_exact':str(tail),'net':str(net),'margin':str(1-net)}
    args.out.write_text(json.dumps(results,indent=2)+'\n')
    print(json.dumps(results,indent=2))
if __name__=='__main__':main()
