import json, math, sys
from fractions import Fraction as F
from pathlib import Path
from collections import defaultdict
from itertools import product

def require(ok, msg):
    if not ok:
        raise ValueError(msg)
def factor(n):
    q = 2
    out = {}
    while q*q <= n:
        while n % q == 0:
            out[q] = out.get(q,0)+1
            n //= q
        q += 1
    if n > 1: out[n] = 1
    return out
def order(a,p,L):
    require(pow(a,L,p)==1, ('order input',a,p,L))
    d=L
    for q in factor(L):
        while d%q==0 and pow(a,d//q,p)==1: d//=q
    return d
def line(L,ps):
    T=[t for t in range(60) if t%4 and t%3 and t%5]
    U=F()
    for p in ps:
        e=math.lcm(order(2,p,L),order(3,p,L))
        h=math.gcd(60,e//order(6,p,L))
        if p in (5,7,31):
            require(h=={5:4,7:3,31:5}[p], ('anchor h',p,h))
            continue
        peak=max(sum(t%h==c for t in T) for c in range(h))
        U+=F(peak*h,len(T)*e)
    return U
def v2_weight(x): return F({0:0,1:1,2:2,3:1}[x%4],16)
def u2_weight(x): return F(0 if x%16==0 else 2 if x%16==8 else 1,16)
def v3_weight(x): return F(0 if x%3==0 else 1,6)
def u3_weight(x): return F(0) if x%9==0 else F(1,6) if x%3==0 else F(1,9)
MU = {2:{(k,l):v2_weight(k+3*l)*u2_weight(14*k+l) for k,l in product(range(16),repeat=2)},
      3:{(k,l):v3_weight(k+2*l)*u3_weight(k+4*l) for k,l in product(range(9),repeat=2)}}
def labels(p,e,mod):
    base2=pow(2,e//mod,p)
    base3=pow(3,e//mod,p)
    return lambda k,l:(pow(base2,k,p)*pow(base3,l,p))%p
def r_primary(L,ps):
    strat={5:(11,31),7:(71,29),11:(23,67),13:(53,79),17:(409,307),19:(191,457)}
    strat={r:qs for r,qs in strat.items() if L%r==0}
    es={p:math.lcm(order(2,p,L),order(3,p,L)) for p in ps}
    for r,qs in strat.items():
        require(all(q in es and es[q]%r==0 for q in qs),('anchors missing',r,qs))
        a,b=(labels(q,es[q],r) for q in qs)
        require(sum(a(k,l)==b(k,l)==1 for k,l in product(range(r),repeat=2))==1,('parallel',r))
    for r,qset in [(2,(5,17)),(3,(7,19))]:
        require(sum(MU[r].values())==1,('mass',r))
        for q in qset:
            m=r**factor(es[q])[r]
            f=labels(q,es[q],m)
            require(all(w==0 for (k,l),w in MU[r].items() if f(k,l)==1),('anchor not removed',r,q))
    U=F(0)
    for p,e in es.items():
        if p in (5,17,7,19) or any(p in qs for qs in strat.values()):continue
        mass=F(1,e)
        fs=factor(e)
        for r,mu in MU.items():
            mod=r**min(fs.get(r,0),4 if r==2 else 2)
            f=labels(p,e,mod)
            masses=defaultdict(F)
            for (k,l),w in mu.items(): masses[f(k,l)]+=w
            require(len(masses)==mod,('surjectivity',p,r))
            mass*=max(masses.values())*mod
        for r in strat:
            if e%r==0:mass*=F(r,r-1)
        U+=mass
    return U

def main():
    doc=json.load(open(sys.argv[1]))
    receipt_paths=sys.argv[2:]
    by={}
    raw=0
    for path in receipt_paths:
        for l in Path(path).read_text().splitlines():
            row=json.loads(l)
            raw+=1
            require(row['equal'] is True and row['exit_code']==0, row)
            if row['L'] in by:require(row['actual_bits']==by[row['L']]['actual_bits'],row)
            by[row['L']]=row
    periods={r['L'] for r in doc['records']}
    require(set(by)<=periods,'unexpected IDs')
    require(len(periods)==16,'cohort size')
    n17=math.lcm(*range(1,18))
    n19=math.lcm(*range(1,20))
    require(n19==19*n17,'N19 ratio')
    results={}
    for n in [n17,n19]:
        row=next(x for x in doc['records'] if x['L']==n)
        require(n in by,('no exact receipt',n))
        require(row['gcd_bit_length']==by[n]['actual_bits'],'bit mismatch')
        old=line(n,row['primes'])
        new=r_primary(n,row['primes'])
        results[str(n)]={'pool_size':len(row['primes']),'line_bound':str(old),'r_primary_bound':str(new),'exact_gcd_bits':by[n]['actual_bits']}
    require(results[str(n17)]['line_bound']=='69743/70720','N17 original result')
    require(results[str(n17)]['r_primary_bound']=='93511/165888','N17 r-primary result')
    require(results[str(n19)]['r_primary_bound']=='71495179/119439360','N19 r-primary result')
    print(json.dumps({'periods_expected':len(periods),'exact_receipt_distinct':len(by),'raw_receipts':raw,'missing':sorted(periods-set(by)),'fan_executed':sum(r['fan_optimizer_status']!='SKIPPED_MISSING_SOURCE' for r in doc['records']),'divisors_of_n19':sorted(L for L in periods if n19%L==0),'results':results},indent=2))
if __name__=='__main__': main()
