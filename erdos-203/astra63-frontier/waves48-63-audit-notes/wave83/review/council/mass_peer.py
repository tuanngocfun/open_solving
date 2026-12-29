#!/usr/bin/env python3
"""Independent exact cutoff mass verification; no imports from either reviewed solver."""
import argparse, itertools, math, json
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from collections import Counter

def distinct_prime_factors(n):
    out=[]
    p=2
    while p*p<=n:
        if n%p==0:
            out.append(p)
            while n%p==0:n//=p
        p+=1
    if n>1:out.append(n)
    return out

@lru_cache(None)
def primitive(e):
    g=math.gcd((1<<e)-1,pow(3,e)-1)
    for p in distinct_prime_factors(e):
        if g==1:break
        d=e//p
        while True:
            # remove every common-prime valuation, not just one copy
            s=math.gcd(g,math.gcd(pow(2,d,g)-1,pow(3,d,g)-1))
            if s==1:break
            g//=s
            if g==1:break
    return g

def support(q,k,m):
    g=primitive(q*k)
    if g==1:return g
    a,b=pow(2,k,g),pow(3,k,g)
    return math.gcd(g,{'0':b-1,'inf':a-1,'1':b-a,'-1':a*b-1}[m])

def cap(q,k,m):
    g=support(q,k,m)
    step=math.lcm(2,q*k)
    # If c distinct primes in the progression divide g, their product is at
    # least product_{j=1}^c (1+j*step). Exponents can only increase g.
    prod=1;c=0
    while prod*(1+(c+1)*step)<=g:
        c+=1;prod*=1+c*step
    return c

def forced(q):
    A={i%q for i in range(-4,5) if i};B={i%q for i in range(-5,6)}
    C={i%q for i in (0,1,-1,2,-2,3,-3,4,-4,6,-6,8,-8)};D={i%q for i in (-3,-1,1,3)}
    S={'0':set(range(q))-A,'inf':set(range(q))-B,'1':C,'-1':D}
    ex=Counter()
    for x,y in itertools.product(range(q),repeat=2):
        hits=[(m,v) for m,v in [('0',x),('inf',y),('1',(x+y)%q),('-1',(x-y)%q)] if v in S[m]]
        if not hits:raise ValueError('uncovered')
        if len(hits)==1:ex[hits[0]]+=1
    if any(ex[m,j]<1 for m in S for j in S[m]):raise ValueError('nonexclusive')
    return {m:len(s) for m,s in S.items()},sum(ex.values())

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--reference',type=Path,default=Path(__file__).with_name('bridge_peer.json'))
    p.add_argument('--out',type=Path,default=Path(__file__).with_name('mass_peer.json'))
    a=p.parse_args()
    ref=json.loads(a.reference.read_text())['restricted_mass_cutoff']
    out={'status':'PASS','cutoff':500,'checked_caps':0,'results':{}}
    for qs in sorted(ref,key=int):
        q=int(qs); counts,exclusive=forced(q)
        row={'exclusive_cells':exclusive,'directions':{},'total':0}
        for m,L in counts.items():
            cp=[(k,cap(q,k,m)) for k in range(1,501)]
            cp=[[k,c] for k,c in cp if c]
            offset=sum((c*(F(1,k)-F(1,501)) for k,c in cp),F(0))
            lb=math.ceil((L-offset)*501)
            x=ref[qs]['directions'][m]
            if (cp, str(offset),lb,L)!=(x['cap_nonzero'],x['offset'],x['minimum_prime_count'],x['lines']):
                raise ValueError((q,m,'mismatch'))
            row['directions'][m]={'lines':L,'cap_nonzero':cp,'offset':str(offset),'bound':lb}
            row['total']+=lb;out['checked_caps']+=500
        if row['total']!=ref[qs]['minimum_prime_count']:raise ValueError('total')
        out['results'][qs]=row
    a.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print('PASS',out['checked_caps'],{q:r['total'] for q,r in out['results'].items()})
if __name__=='__main__':main()
