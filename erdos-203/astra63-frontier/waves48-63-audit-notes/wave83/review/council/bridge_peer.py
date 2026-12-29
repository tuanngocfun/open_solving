#!/usr/bin/env python3
"""Independent review of arithmetic direction minima and forced template counts."""
import argparse,json,math,itertools
from pathlib import Path
from collections import Counter
from functools import lru_cache
from fractions import Fraction

def need(ok,label):
    if not ok: raise ValueError(label)

def prime_factors(n):
    out=[]
    d=2
    while d*d<=n:
        if n%d==0:
            out.append(d)
            while n%d==0:n//=d
        d+=1
    if n>1:out.append(n)
    return out

@lru_cache(None)
def common_gcd(e):
    return math.gcd(2**e-1,3**e-1)

def remaining(c,e):
    # Every prime dividing c already has order dividing e. Strip entire
    # prime support of maximal-proper-divisor common gcds in a single gcd
    # using modular exponent of exponent >= any valuation in c.
    for r in prime_factors(e):
        if c==1:break
        c//=math.gcd(c,pow(common_gcd(e//r),c.bit_length(),c))
    return c

def candidate(q,k,m):
    e=q*k
    # The slope relation and one base's e-th power guarantee the other
    # base's e-th power; independent order of gcd operations.
    a,b=2**e-1,3**e-1
    if m=='0': c=math.gcd(a,3**k-1)
    elif m=='inf':c=math.gcd(b,2**k-1)
    elif m=='1':c=math.gcd(a,3**k-2**k)
    elif m=='-1':c=math.gcd(a,6**k-1)
    else:raise ValueError(m)
    return remaining(c,e)

def verify_witness(p,q,k,m):
    need(p>3 and all(p%d for d in range(2,math.isqrt(p)+1)),'prime')
    e=q*k
    need(pow(2,e,p)==pow(3,e,p)==1,'period')
    need(all(pow(2,e//r,p)!=1 or pow(3,e//r,p)!=1 for r in prime_factors(e)),'minimal order')
    a,b=pow(2,k,p),pow(3,k,p)
    need((a,b)!=(1,1),'nonzero direction')
    need({'0':b==1,'inf':a==1,'1':a==b,'-1':a*b%p==1}[m],'direction')

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--input',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    old=json.loads(args.input.read_text())
    minima={}; powers={}; checked=0
    for qs,rows in old['global_direction_minima'].items():
        q=int(qs); minima[qs]={}; powers[qs]={}
        for m,row in rows.items():
            k=row['k_min']
            prior=[candidate(q,i,m) for i in range(1,k)]
            need(all(c==1 for c in prior),(q,m,'smaller candidate found'))
            c=candidate(q,k,m)
            need(c==int(row['support_integer']),(q,m,'witness mismatch'))
            verify_witness(row['prime_witness'],q,k,m)
            checked+=k
            minima[qs][m]={'k_min':k,'prime':row['prime_witness'],'earlier_orders_ruled_out':k-1}
        for r in range(1,4):
            c=remaining(common_gcd(q**r),q**r)
            need(c==int(old['primitive_prime_power_gcd'][qs][str(r)]),(q,r))
            powers[qs][str(r)]=c
    counts={}
    A=set(range(-4,5))-{0}; B=set(range(-5,6)); C={0,1,-1,2,-2,3,-3,4,-4,6,-6,8,-8}; D={-3,-1,1,3}
    for qs,row in old['template_multiplicity_lower_bounds'].items():
        q=int(qs); support=[(m,j) for m,J in [('0',set(range(q))-{x%q for x in A}),('inf',set(range(q))-{x%q for x in B}),('1',{x%q for x in C}),('-1',{x%q for x in D})] for j in sorted(J)]
        # Direct geometry: construct incidence sets for each entire line.
        all_lines={}
        for m,j in support:
            points=set()
            for x,y in itertools.product(range(q),repeat=2):
                v={'0':x,'inf':y,'1':x+y,'-1':x-y}[m]
                if v%q==j:points.add((x,y))
            need(len(points)==q,(q,m,j))
            all_lines[m,j]=points
        multiplicity=Counter(c for points in all_lines.values() for c in points)
        need(len(multiplicity)==q*q,'not cover')
        exclusive={m+':'+str(j):sum(multiplicity[c]==1 for c in points) for (m,j),points in all_lines.items()}
        need(all(exclusive.values()),'nonmandatory')
        need(exclusive==row['exclusive_cells_by_line'],(q,'exclusive'))
        n=sum(minima[qs][m]['k_min'] for m,j in support)
        need(n==row['minimum_prime_count'],(q,'count'))
        counts[qs]={'lines':len(support),'exclusive_cells':sum(exclusive.values()),'minimum_prime_count':n}
    # Further bounded exact finite support: each prime with e=q*k
    # is 1 mod lcm(e,2). Count possible distinct prime divisors by the
    # product of the least distinct integers in this AP. Beyond cutoff
    # all per-fiber charges are <=1/(cutoff+1), not zero.
    from math import ceil
    budget=500; stronger={}
    for qs,row in old['template_multiplicity_lower_bounds'].items():
        q=int(qs); stronger[qs]={'cutoff':budget,'directions':{}}
        floor=budget+1
        for m,L in row['mandatory_line_counts'].items():
            caps=[]
            for k in range(1,budget+1):
                c=candidate(q,k,m); p=math.lcm(q*k,2)+1
                step=p-1; prod=1; n=0
                while prod*p<=c:
                    prod*=p; p+=step; n+=1
                if n:caps.append((k,n))
            delta=sum((n*(Fraction(1,k)-Fraction(1,floor)) for k,n in caps),Fraction(0))
            bound=ceil((L-delta)*floor)
            bound=max(bound,L*minima[qs][m]['k_min'])
            stronger[qs]['directions'][m]={'lines':L,'cap_nonzero':caps,'offset':str(delta),'minimum_prime_count':bound}
        stronger[qs]['minimum_prime_count']=sum(r['minimum_prime_count'] for r in stronger[qs]['directions'].values())
    report={'status':'PASS' ,'direction_minimum_witnesses':sum(len(v) for v in minima.values()),'candidate_orders_checked':checked,'direction_minima':minima,'primitive_power_gcd':powers,'template_bounds':counts,'restricted_mass_cutoff':stronger}
    args.out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')

if __name__=='__main__':main()
