"""Independent exact CRT peeling and quotient-cover upper bound.

Uses smallest removable primary first, direct cyclic subgroup logs (not
power projection), and an exact integer score for the quotient residual.
"""
from pathlib import Path
from fractions import Fraction
from itertools import product
from math import gcd,lcm
import argparse,json
def require(cond,msg):
    if not cond: raise ValueError(msg)
def primary(e,q):
    v=1
    while e%q==0:
        e//=q;v*=q
    return v
def peel(pool):
    r=dict(pool);steps=[]
    q=2
    while r:
        eligible=[]
        for q in range(2,max(r.values())+1):
            aff={p:e for p,e in r.items() if e%q==0}
            if not aff or any(q%d==0 for d in range(2,int(q**0.5)+1)):continue
            mass=sum((Fraction(1,primary(e,q)) for e in aff.values()),Fraction())
            if mass<1:eligible.append((q,mass,aff))
        if not eligible:break
        q,mass,aff=eligible[0]
        steps.append(dict(q=q,mass=str(mass),removed=sorted(aff)))
        for p in aff:del r[p]
    return r,steps
def subgroup_logs(p,e):
    # Construct a generator of exactly e by enumerating subgroup elements
    o2=1
    while pow(2,o2,p)!=1:o2+=1
    o3=1
    while pow(3,o3,p)!=1:o3+=1
    require(lcm(o2,o3)==e,'order')
    for a in range(o2):
        for b in range(o3):
            g=pow(2,a,p)*pow(3,b,p)%p
            vals=[pow(g,i,p) for i in range(e)]
            if len(set(vals))==e:
                return vals.index(2%p),vals.index(3%p)
    raise ValueError("generator")
def masks(a,b,d,m):
    result=[0]*d
    for x in range(m):
        for y in range(m):
            result[(a*x+b*y)%d]|=1<<(x*m+y)
    require(all(result),'missing quotient color')
    return tuple(sorted(result))
def project(rem,m):
    P=lcm(*rem.values())
    require(P%m==0,f'quotient {m} does not divide period {P}')
    centers=[5,7,11,13];cf=[];groups={}
    for p,e in sorted(rem.items()):
        d=gcd(e,m);a,b=subgroup_logs(p,e);ff=masks(a,b,d,m)
        require(sum(f.bit_count() for f in ff)==m*m,'partition')
        if p in centers:
            require(d==e,'center not exact')
            cf.append(ff+(0,))
        else:
            w=d*(P//e);groups[ff]=groups.get(ff,0)+w
    require(len(cf)==4,'centers missing')
    full=(1<<(m*m))-1;best=0;arg=None;states=0
    for fs in product(*cf):
        u=fs[0]|fs[1]|fs[2]|fs[3]
        residual=full^u
        val=u.bit_count()*P+sum(max((residual&f).bit_count() for f in ff)*w for ff,w in groups.items())
        if val>best:best=val;arg=tuple(f.bit_count() for f in fs)
        states+=1
    return dict(m=m,period=P,groups=len(groups),states=states,upper=str(Fraction(best,m*m*P)),margin=str(1-Fraction(best,m*m*P)),strict=best<m*m*P,integer_score=best,integer_scale=m*m*P)
def main():
    a=argparse.ArgumentParser();a.add_argument('--ledger',type=Path,default=Path(__file__).parent.parent/'k_order'/'exact_joint_order.json');a.add_argument('--cap',type=int,default=1100);a.add_argument('--quotients',type=int,nargs='+',default=[60]);a.add_argument('--out',type=Path);args=a.parse_args()
    ledger=json.loads(args.ledger.read_text());require(args.cap<=ledger['cap'],'cap beyond ledger')
    rows=[tuple(x) for x in ledger['support'] if x[1]<=args.cap]
    rem,steps=peel(rows)
    result=dict(cap=args.cap,initial=len(rows),residual=len(rem),residual_prime_orders=sorted(rem.items()),steps=steps,projections=[])
    for m in args.quotients:
        r=project(rem,m);result['projections'].append(r);print(r,flush=True)
    if args.out:args.out.write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
